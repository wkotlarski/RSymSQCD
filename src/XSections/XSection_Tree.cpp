#include "XSections/XSection_Tree.hpp"
#include "constants.hpp"

#include "LHAPDF/LHAPDF.h"

#include <array>
#include <cmath>

std::array<double, 3> XSection_Tree::integrate() {
   if (kinematically_closed()) {
      variations_.assign(n_pdfs() - 1, 0.);
      return {};
   }
   const double alphas = pdf_->alphasQ(muR_);
   const double rel_tol = std::pow(10., -integration_precision_);

   // sigmahat(s) = int dT |M|^2/(16 pi s^2)
   auto sigmahat = [&](double s) {
      const double integral = integrate_T(
         s, [&](double T) { return f(alphas, s, T, 0); }, 0.1 * rel_tol);
      return integral / (16. * pi * s * s);
   };
   return convolve_with_luminosity(sigmahat, rel_tol);
}
