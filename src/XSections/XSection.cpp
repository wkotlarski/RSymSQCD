#include "XSections/XSection.hpp"
#include "constants.hpp"

#include "quadrature.hpp"
#include "spdlog/spdlog.h"
#include <boost/math/quadrature/gauss_kronrod.hpp>

#include <algorithm>

#include <cmath>
#include <functional>
#include <vector>

using boost::math::quadrature::gauss_kronrod;

double XSection::luminosity(double tau) const {
   // x = tau^u, u in [0, 1]: dx/x = -ln(tau) du; f(x) has knots at u = ln k/ln
   // tau and f(tau/x) at u = 1 - ln k/ln tau
   const double log_tau = -std::log(tau);
   auto integrand = [&](double u) {
      const double x = std::exp(-log_tau * u);
      const auto f1 = xfx_all(x), f2 = xfx_all(tau / x);
      double sum = 0.;
      for (auto const &fl : flav_) {
         sum += fl.at(2) * f1[pdf_index(fl.at(0))] * f2[pdf_index(fl.at(1))];
      }
      return sum;
   };
   const auto p = luminosity_breakpoints(tau, 0.);
   return quadrature::integrate_pieces<15>(integrand, p) * log_tau / tau;
}

std::vector<double> XSection::luminosity_breakpoints(double tau,
                                                     double u_min) const {
   const double log_tau = std::log(tau);
   std::vector<double> p{u_min, 1.};
   for (double k : pdf_x_knots()) {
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

std::array<double, 3>
XSection::integrate_tau(std::function<double(double)> const &dsigma_dtau,
                        double rel_tol, bool parallel) const {
   // beta = sqrt(1 - tau0/tau): the partonic cross sections rise like beta (or
   // faster) at threshold, and in beta the integrand is smooth there
   const double tau0 = s_threshold() / (sqrtS_ * sqrtS_);
   const double beta_max = std::sqrt(1. - tau0);
   auto integrand = [&](double beta) {
      const double one_minus_b2 = 1. - beta * beta;
      const double tau = tau0 / one_minus_b2;
      const double dtau_dbeta =
         2. * beta * tau0 / (one_minus_b2 * one_minus_b2);
      return dtau_dbeta * dsigma_dtau(tau);
   };
   const int nproc = parallel ? quadrature::number_of_processes() : 0;
   auto batch = [&](std::vector<double> const &betas) {
      return quadrature::map_in_processes(betas, integrand, nproc);
   };
   const auto result =
      quadrature::adaptive_gauss_kronrod(batch, 0., beta_max, rel_tol);
   if (integration_verbosity_ > 0) {
      spdlog::get("console")->info("integral over tau: {} points",
                                   result.evaluations);
   }
   return {result.value * to_fb, result.error * to_fb, 0.};
}

std::array<double, 3> XSection::convolve_with_luminosity(
   std::function<double(double)> const &sigmahat, double rel_tol,
   bool parallel) const {
   const double S = sqrtS_ * sqrtS_;
   return integrate_tau(
      [&](double tau) { return luminosity(tau) * sigmahat(tau * S); }, rel_tol,
      parallel);
}
