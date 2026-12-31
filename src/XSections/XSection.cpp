#include "XSections/XSection.hpp"
#include "constants.hpp"

#include "quadrature.hpp"
#include "spdlog/spdlog.h"

#include <algorithm>

#include <cmath>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <vector>

std::vector<double> XSection::luminosity(Tables pdfs, double tau,
                                         Rule rule) const {
   // x = tau^u, u in [0, 1]: dx/x = -ln(tau) du; f(x) has knots at u = ln k/ln
   // tau and f(tau/x) at u = 1 - ln k/ln tau
   const double log_tau = -std::log(tau);
   auto const &grid = pdfs.front();
   std::vector<double> result(pdfs.size(), 0.);
   auto node = [&](double u, double weight) {
      const double x = std::exp(-log_tau * u);
      const auto x1 = grid.locate(x), x2 = grid.locate(tau / x);
      for (std::size_t k = 0; k < pdfs.size(); ++k) {
         const auto f1 = pdfs[k].at(x1), f2 = pdfs[k].at(x2);
         double sum = 0.;
         for (auto const &fl : flav_) {
            sum += fl.at(2) * f1[pdf_index(fl.at(0))] * f2[pdf_index(fl.at(1))];
         }
         result[k] += weight * sum;
      }
   };
   const auto p = luminosity_breakpoints(grid, tau, 0.);
   if (rule == Rule::full) {
      quadrature::for_each_node<15>(p, node);
   } else {
      quadrature::for_each_node<3>(p, node);
   }
   for (double &r : result) {
      r *= log_tau / tau;
   }
   return result;
}

std::vector<double> XSection::luminosity_breakpoints(PDFTable const &pdf,
                                                     double tau, double u_min) {
   const double log_tau = std::log(tau);
   std::vector<double> p{u_min, 1.};
   for (double k : pdf.x_knots()) {
      for (double u : {std::log(k) / log_tau, 1. - std::log(k) / log_tau}) {
         if (u > u_min && u < 1.) {
            p.push_back(u);
         }
      }
   }
   std::sort(p.begin(), p.end());
   return p;
}

double XSection::integrate_T(double s,
                             std::function<double(double)> const &dsigma_dT,
                             double rel_tol) const {
   const auto [Tmin, Tmax] = t_range(s);
   // one 15-point rule is usually enough; refine only if not. Accuracy also
   // relative to the integral of |dsigma/dT|: near a zero of sigmahat(s) the
   // tau integral needs no relative accuracy of sigmahat, and noise of the
   // integrand (LoopTools at large mass ratios) would make it unreachable
   return quadrature::adaptive_gauss_kronrod(dsigma_dT, Tmin, Tmax, rel_tol, 1,
                                             2000, rel_tol)
      .value;
}

std::array<double, 3> XSection::integrate_tau(
   std::function<std::vector<double>(double)> const &dsigma_dtau,
   double rel_tol, bool parallel) {
   // beta = sqrt(1 - tau0/tau): the partonic cross sections rise like beta (or
   // faster) at threshold, and in beta the integrand is smooth there
   const double tau0 = s_threshold() / (sqrtS_ * sqrtS_);
   const double beta_max = std::sqrt(1. - tau0);
   auto integrand = [&](double beta) {
      const double one_minus_b2 = 1. - beta * beta;
      const double tau = tau0 / one_minus_b2;
      const double dtau_dbeta =
         2. * beta * tau0 / (one_minus_b2 * one_minus_b2);
      auto values = dsigma_dtau(tau);
      for (double &v : values) {
         v *= dtau_dbeta;
      }
      return values;
   };
   const int nproc = parallel ? quadrature::number_of_processes() : 0;
   auto batch = [&](std::vector<double> const &betas) {
      return quadrature::map_in_processes(betas, integrand, nproc, n_pdfs());
   };
   const auto result = quadrature::adaptive_gauss_kronrod(
      batch, 0., beta_max, rel_tol, 4, 2000, 0., n_pdfs());
   if (!std::isfinite(result.value) || !std::isfinite(result.error)) {
      throw std::runtime_error(
         "the partonic cross section isn't finite for some energies. If the "
         "masses have special values (equal, or one twice the other), change "
         "one by 0.1 GeV, or use the other loop library");
   }
   if (integration_verbosity_ > 0) {
      spdlog::get("console")->info("integral over tau: {} points",
                                   result.evaluations);
   }
   variations_ = result.others;
   for (double &v : variations_) {
      v *= to_fb;
   }
   return {result.value * to_fb, result.error * to_fb, 0.};
}

std::array<double, 3> XSection::convolve_with_luminosity(
   std::function<double(double)> const &sigmahat, double rel_tol,
   bool parallel) {
   const double S = sqrtS_ * sqrtS_;
   return integrate_tau(
      [&](double tau) {
         const double partonic = sigmahat(tau * S);
         auto values = for_all_pdfs([&](Tables pdfs, Rule rule) {
            return luminosity(pdfs, tau, rule);
         });
         for (double &v : values) {
            v *= partonic;
         }
         return values;
      },
      rel_tol, parallel);
}
