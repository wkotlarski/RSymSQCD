#include "XSections/XSection_Virt.hpp"
#include "constants.hpp"

#include "LHAPDF/LHAPDF.h"
#include "loop_functions.hpp"

#include <array>
#include <cmath>
#include <iostream>

// libgfortran's FLUSH; a null unit flushes all units. Weak, so that builds
// against another Fortran runtime (Intel) still link.
extern "C" void _gfortran_flush_i4(int *unit) __attribute__((weak));

namespace {

/// Writes out what LoopTools has buffered on Fortran unit 6. When stdout is
/// not a terminal, gfortran buffers it, and every forked worker would write
/// its inherited copy (the FF banner of ltini() once per worker) when it exits.
void flush_fortran_output() {
   if (_gfortran_flush_i4 != nullptr) {
      _gfortran_flush_i4(nullptr);
   }
}

} // namespace

void initialize_loop_library() {
   static bool initialized = false;
   if (!initialized) {
      std::cout << std::endl;
      loop_functions::initialize();
      flush_fortran_output();
      initialized = true;
   }
}

double virtual_finite_part(std::function<double(double, double, double, double,
                                                int, int, double)> const &f,
                           double alphas, double s, double T, double muR,
                           bool slicing_prefactor) {
   // LoopTools integrals are shared only by the 4 calls below (same
   // kinematics): clearing the cache keeps it from growing with the number of
   // phase-space points and keeps the lookups fast
   loop_functions::clearcache();

   const double part1 = f(alphas, s, T, 1, 0, 0, muR);
   // contraction with O(eps) from Dminus4
   const double part2 = -2. * f(alphas, s, T, 0, 1, -1, muR);
   // contraction with O(eps^2) from O(eps^2) mismatch between soft and virt
   // prefactors
   const double part3 =
      slicing_prefactor ? pi_sqr_div_six * f(alphas, s, T, 0, 0, -2, muR) : 0.;
   // contraction with O(eps^2) from Dminus4
   const double part4 = 4. * f(alphas, s, T, 0, 2, -2, muR);
   return part1 + part2 + part3 + part4;
}

double XSection_Virt::dsigma_dT(double s, double T) const {
   return virtual_finite_part(f, alphas_, s, T, muR_, true);
}

std::array<double, 3> XSection_Virt::integrate() {
   if (kinematically_closed()) {
      variations_.assign(n_pdfs() - 1, 0.);
      return {};
   }
   initialize_loop_library();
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
   loop_functions::clearcache();
   return result;
}
