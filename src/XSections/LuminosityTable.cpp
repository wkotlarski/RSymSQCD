#include "XSections/LuminosityTable.hpp"

#include "spdlog/spdlog.h"

#include <algorithm>
#include <cmath>
#include <execution>
#include <numeric>

LuminosityTable::LuminosityTable(
   std::function<double(double)> const &luminosity, double tau_min,
   bool verbose) {
   // to tau = 1 - 1e-8. L can be negative (PDFs beyond LO needn't be
   // positive), also at the threshold.
   constexpr int n = 1000;
   logit_min_ = std::log(tau_min / (1. - tau_min));
   const double logit_max = std::log((1. - 1e-8) / 1e-8);
   logit_step_ = (logit_max - logit_min_) / (n - 1);
   std::vector<int> nodes(n);
   std::iota(nodes.begin(), nodes.end(), 0);
   lumi_.assign(n, 0.);
   std::for_each(std::execution::par, nodes.begin(), nodes.end(), [&](int i) {
      const double tau = 1. / (1. + std::exp(-(logit_min_ + i * logit_step_)));
      lumi_[i] = luminosity(tau);
   });
   // ln L is much smoother than L, but only where L is positive and not close
   // to a zero: there the 4 nodes of a cell differ by less than a factor of ~3
   log_lumi_.assign(n, 0.);
   std::transform(lumi_.begin(), lumi_.end(), log_lumi_.begin(),
                  [](double l) { return l > 0. ? std::log(l) : 0.; });
   interpolate_log_.assign(n, 0);
   for (int i = 1; i <= n - 3; ++i) {
      const auto [lo, hi] =
         std::minmax_element(lumi_.begin() + i - 1, lumi_.begin() + i + 3);
      interpolate_log_[i] = *lo > 0. && *hi < 10. * *lo;
   }
   if (verbose) {
      // accuracy of the interpolation between the nodes, relative to the
      // largest |L| of the cell, where |L| > 1e-6 of its maximum
      auto abs_less = [](double a, double b) {
         return std::abs(a) < std::abs(b);
      };
      const double relevant =
         1e-6 *
         std::abs(*std::max_element(lumi_.begin(), lumi_.end(), abs_less));
      double max_dev = 0.;
      for (int i = 1; i <= n - 3; i += 3) {
         const double scale = std::abs(*std::max_element(
            lumi_.begin() + i - 1, lumi_.begin() + i + 3, abs_less));
         if (scale > relevant) {
            const double tau =
               1. / (1. + std::exp(-(logit_min_ + (i + 0.5) * logit_step_)));
            max_dev = std::max(max_dev,
                               std::abs((*this)(tau)-luminosity(tau)) / scale);
         }
      }
      spdlog::get("console")->info(
         "luminosity table: {} nodes, {} with L < 0, max. relative deviation "
         "{:.1e} between them",
         n,
         std::count_if(lumi_.begin(), lumi_.end(),
                       [](double l) { return l < 0.; }),
         max_dev);
   }
}

double LuminosityTable::operator()(double tau) const {
   // cubic Lagrange interpolation in logit(tau) through the 4 nodes around tau
   // (one-sided at the ends), of ln L where possible and of L elsewhere
   const int n = static_cast<int>(lumi_.size());
   const double t = (std::log(tau / (1. - tau)) - logit_min_) / logit_step_;
   if (t >= n - 1) {
      return 0.;
   }
   const int i = std::clamp(static_cast<int>(std::floor(t)), 1, n - 3);
   const double u = t - i;
   const bool use_log = interpolate_log_[i] != 0;
   auto const &y = use_log ? log_lumi_ : lumi_;
   const double value = -u * (u - 1.) * (u - 2.) / 6. * y[i - 1] +
                        (u + 1.) * (u - 1.) * (u - 2.) / 2. * y[i] -
                        (u + 1.) * u * (u - 2.) / 2. * y[i + 1] +
                        (u + 1.) * u * (u - 1.) / 6. * y[i + 2];
   return use_log ? std::exp(value) : value;
}
