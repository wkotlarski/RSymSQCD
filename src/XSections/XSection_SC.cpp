#include "XSections/XSection_SC.hpp"
#include "Li2.hpp"
#include "constants.hpp"
#include "quadrature.hpp"

#include "LHAPDF/LHAPDF.h"

#include <boost/math/quadrature/gauss_kronrod.hpp>
#include <boost/math/special_functions/pow.hpp>

#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

using boost::math::pow;

namespace {

/// relative accuracy of the integrals over the scattering angle, which are
/// cheap: tight enough that only the tau integral limits the precision (the
/// integrals over momentum fractions use fixed rules between the PDF knots)
constexpr double inner_tol = 1e-10;

bool is_diagonal(SplittingKernel k) {
   return k == SplittingKernel::Pqq || k == SplittingKernel::Pgg;
}

/// C_F or C_A for the diagonal kernels
double casimir(SplittingKernel k) {
   return k == SplittingKernel::Pqq ? CF : CA;
}

} // anonymous namespace

double XSection_SC::sigmahat_soft(double s) const {
   auto integrand = [&](double th) {
      return f_soft_.value()(alphas_, s, th, dS_, muR_) * std::sin(th);
   };
   const double integral = quadrature::adaptive_gauss_kronrod(
                              integrand, 0., pi, inner_tol, 1, 2000, inner_tol)
                              .value;
   return integral * beta(s) / (32. * pi * s);
}

double XSection_SC::sigmahat_born(int leg, double s, int order) const {
   auto const &born = sp_.at(leg).second.value();
   const double integral = integrate_T(
      s, [&](double T) { return born(alphas_, s, T, order); }, inner_tol);
   return integral / (16. * pi * s * s);
}

double XSection_SC::luminosity_endpoint(PDFTable const &pdf, int leg,
                                        double tau, double log_a) const {
   // x = tau^u; the end-point terms depend on the momentum fraction of the leg
   const double log_tau = -std::log(tau);
   auto integrand = [&](double u) {
      const double x1 = std::exp(-log_tau * u), x2 = tau / x1;
      const auto f1 = pdf(x1), f2 = pdf(x2);
      double sum = 0.;
      for (auto const &fl : flav_) {
         sum += fl.at(2) * f1[pdf_index(fl.at(0))] * f2[pdf_index(fl.at(1))];
      }
      const double x = leg == 0 ? x1 : x2;
      const double l1x = std::log1p(-x), lx = std::log(x);
      const double g = l1x * l1x - 2. * lx * l1x + 0.5 * lx * lx -
                       polylogarithm::Li2(1. - x) + log_a * (l1x - lx);
      return sum * g;
   };
   return quadrature::integrate_pieces<15>(
             integrand, luminosity_breakpoints(pdf, tau, 0.)) *
          log_tau / tau;
}

double XSection_SC::collinear_endpoint(PDFTable const &pdf, int leg, double tau,
                                       double lumi,
                                       Partonic const &partonic) const {
   const SplittingKernel kernel = sp_.at(leg).first;
   if (!sp_.at(leg).second || !is_diagonal(kernel)) {
      return 0.;
   }
   static constexpr int Nf = 5;
   const double s = tau * sqrtS_ * sqrtS_;
   const double log_a = std::log(0.5 * dC_ * s / pow<2>(pdf.muF()));
   const double C = casimir(kernel);
   const double A1 = kernel == SplittingKernel::Pqq
                        ? CF * (2. * std::log(dS_) + 1.5)
                        : 2. * CA * std::log(dS_) + (11. * CA - 2. * Nf) / 6.;
   const double ldS = std::log(dS_), l1dS = std::log1p(-dS_);
   const double c_dS = -0.5 * l1dS * l1dS + 2. * l1dS * ldS - ldS * ldS +
                       polylogarithm::Li2(dS_) + log_a * (l1dS - ldS);
   const double born0 = partonic.born.at(leg);
   const double born_eps = partonic.born_eps.at(leg);
   return lumi * (A1 * (std::log(pow<2>(muR_ / pdf.muF())) * born0 -
                        2. * born_eps) +
                  2. * C * c_dS * born0) +
          2. * C * born0 * luminosity_endpoint(pdf, leg, tau, log_a);
}

double XSection_SC::luminosity_collinear(PDFTable const &pdf, int leg,
                                         double tau, double log_a) const {
   // the splitting parton a has momentum fraction x_a = tau^u (from tau to
   // 1 - dS) before and x_a/z after the splitting, z from x_a to 1 - dS.
   // Towards z = 1 the integrand has only the integrable log(1 - z) of the
   // collinear logarithm (for the diagonal kernels after the subtraction of
   // the 1/(1 - z) pole), which 1 - z = dS + (1 - x_a - dS) (1 - v)^3 makes
   // smooth, also for dS = 0 (off-diagonal kernels need no soft cut).
   if (tau >= 1. - dS_) {
      return 0.;
   }
   const double log_tau = -std::log(tau);
   const double u_min = std::log1p(-dS_) / std::log(tau);
   const SplittingKernel kernel = sp_.at(leg).first;
   // the z -> 1 subtraction of the diagonal kernels
   const double c_rem = is_diagonal(kernel) ? 2. * casimir(kernel) : 0.;
   if (dS_ <= 0. && c_rem != 0.) {
      throw std::invalid_argument(
         "XSection_SC: a diagonal splitting kernel needs dS > 0");
   }
   const int ia = leg, ib = 1 - leg;

   auto const &knots = pdf.x_knots();
   auto outer = [&](double u) {
      const double xa = std::exp(-log_tau * u), xb = tau / xa;
      const auto fa = pdf(xa), fb = pdf(xb);
      const double range = 1. - xa - dS_;
      auto inner = [&](double v) {
         const double one_minus_z = dS_ + range * pow<3>(1. - v);
         const double z = 1. - one_minus_z;
         const double dz_dv = 3. * range * pow<2>(1. - v);
         const auto fz = pdf(xa / z);
         const auto P = get_sp(kernel, z);
         const double log_coll =
            log_a + std::log(one_minus_z * one_minus_z / z);
         double sum = 0.;
         for (auto const &fl : flav_) {
            const int pa = pdf_index(fl.at(ia)), pb = pdf_index(fl.at(ib));
            // f(x) = xf/x
            const double f_z = fz[pa] * z / xa;
            const double rem = c_rem / one_minus_z * fa[pa] / xa;
            sum += fl.at(2) * fb[pb] / xb *
                   ((f_z * P.at(0) - rem) * log_coll - f_z * P.at(1));
         }
         return sum * dz_dv / z;
      };
      // knot k = xa/z at 1 - z = 1 - xa/k
      const auto p = quadrature::breakpoints(0., 1., knots, [&](double k) {
         const double ratio = (1. - xa / k - dS_) / range;
         return ratio > 0. ? 1. - std::cbrt(ratio) : -1.;
      });
      return quadrature::integrate_pieces<7>(inner, p);
   };
   // dx_a/x_a = log(1/tau) du
   return quadrature::integrate_pieces<7>(
             outer, luminosity_breakpoints(pdf, tau, u_min)) *
          log_tau;
}

std::vector<double> XSection_SC::dsigma_dtau(double tau) const {
   const double s = tau * sqrtS_ * sqrtS_;
   Partonic partonic;
   if (f_soft_.has_value()) {
      partonic.soft = sigmahat_soft(s);
   }
   for (int leg : {0, 1}) {
      auto const &[kernel, born] = sp_.at(leg);
      if (born) {
         partonic.born.at(leg) = sigmahat_born(leg, s, 0);
         if (is_diagonal(kernel)) {
            partonic.born_eps.at(leg) = sigmahat_born(leg, s, 1);
         }
      }
   }
   std::vector<double> values;
   values.reserve(n_pdfs());
   for (auto const &pdf : pdf_tables_) {
      values.push_back(dsigma_dtau(pdf, tau, partonic));
   }
   return values;
}

double XSection_SC::dsigma_dtau(PDFTable const &pdf, double tau,
                                Partonic const &partonic) const {
   const double s = tau * sqrtS_ * sqrtS_;
   const double lumi = luminosity(pdf, tau);
   const double log_a = std::log(0.5 * dC_ * s / pow<2>(pdf.muF()));
   double collinear = 0.;
   for (int leg : {0, 1}) {
      collinear += collinear_endpoint(pdf, leg, tau, lumi, partonic);
      if (sp_.at(leg).second) {
         collinear +=
            partonic.born.at(leg) * luminosity_collinear(pdf, leg, tau, log_a);
      }
   }
   return lumi * partonic.soft + alphas_ / two_pi * collinear;
}

std::array<double, 3> XSection_SC::integrate() {
   if (kinematically_closed()) {
      variations_.assign(n_pdfs() - 1, 0.);
      return {};
   }
   alphas_ = pdf_->alphasQ(muR_);
   const double rel_tol = std::pow(10., -integration_precision_);
   return integrate_tau([this](double tau) { return dsigma_dtau(tau); },
                        rel_tol, true);
}
