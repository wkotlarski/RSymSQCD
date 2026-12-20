#include "XSections/XSection_Virt.hpp"
#include "constants.hpp"

#include "LHAPDF/LHAPDF.h"
#include "clooptools.h"

#include <array>
#include <cmath>

// finite part of the virtual corrections at (s, T), see CLAUDE.md
double XSection_Virt::dsigma_dT(double s, double T) const {
   // LoopTools integrals are shared only by the 4 calls below (same
   // kinematics): clearing the cache keeps it from growing with the number of
   // phase-space points and keeps the lookups fast
   clearcache();

   const double alphas = alphas_;
   const double part1 = f(alphas, s, T, 1, 0, 0, muR_);
   // contraction with O(eps) from Dminus4
   const double part2 = -2. * f(alphas, s, T, 0, 1, -1, muR_);
   // contraction with O(eps^2) from O(eps^2) mismatch between soft and virt
   // prefactors
   const double part3 = pi_sqr_div_six * f(alphas, s, T, 0, 0, -2, muR_);
   // contraction with O(eps^2) from Dminus4
   const double part4 = 4. * f(alphas, s, T, 0, 2, -2, muR_);
   return part1 + part2 + part3 + part4;
}

std::array<double, 3> XSection_Virt::integrate() {
   if (kinematically_closed()) {
      return {};
   }
   static bool looptools_initialized = false;
   if (!looptools_initialized) {
      ltini();
      setuvdiv(1);
      looptools_initialized = true;
   }
   alphas_ = pdf_->alphasQ(muR_);
   const double rel_tol = std::pow(10., -integration_precision_);

   // The Gauss-Kronrod nodes never lie on the edges of the phase space (T at
   // its limits, s at threshold), where LoopTools is unstable.
   auto sigmahat = [&](double s) {
      const double integral = integrate_T(
         s, [&](double T) { return dsigma_dT(s, T); }, 0.1 * rel_tol);
      return integral / (16. * pi * s * s);
   };
   const auto result = convolve_with_luminosity(sigmahat, rel_tol, true);
   clearcache();
   return result;
}
