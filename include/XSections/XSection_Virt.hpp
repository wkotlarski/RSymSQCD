#ifndef XSECTION_VIRT_H_
#define XSECTION_VIRT_H_

#include "XSection.hpp"

#include <functional>

/// initialises the loop library, once per process; call it before the forked
/// processes of convolve_with_luminosity
void initialize_loop_library();

/// Finite part of the virtual corrections at (s, T) for a generated matrix
/// element f(alpha_s, s, T, FiniteGs, order in Dminus4, order in eps, mu). With
/// slicing_prefactor the poles have the prefactor of the slicing formulas
/// instead of 1/Gamma(1 - eps), that of the Catani-Seymour dipoles
double virtual_finite_part(std::function<double(double, double, double, double,
                                                int, int, double)> const &f,
                           double alphas, double s, double T, double muR,
                           bool slicing_prefactor);

class XSection_Virt : public virtual XSection {
public:
   XSection_Virt(
      XSectionParameters const& parameters,
      double m1, double m2,
      std::function<double(double, double, double, double, int, int, double)> f_,
      std::vector<std::array<int, 3>> flav,
      int integration_precision, int integration_verbosity
   ) : XSection{parameters, m1, m2, flav, integration_precision, integration_verbosity}, f{f_}
   {};

   std::array<double, 3> integrate();

private:
  double dsigma_dT(double s, double T) const;

  double alphas_{}; ///< alpha_s(muR), set in integrate()
  std::function<double(double, double, double, double, int, int, double)> f;
};

#endif // XSECTION_VIRT_H_
