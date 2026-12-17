#ifndef XSECTION_HNONC_H_
#define XSECTION_HNONC_H_

#include "XSection.hpp"

#include <array>

// hard, non-collinear real emission: 2 -> 3 above the soft (dS) and
// collinear (dC) cuts
class XSection_HnonC : public XSection {
public:
   using Momenta = std::array<std::array<double, 4>, 5>;

   XSection_HnonC(
      XSectionParameters const& parameters,
      double m1, double m2,
      std::function<double(double, Momenta const&)> f_,
      double dS, double dC,
      std::vector<std::array<int, 3>> const& flav,
      int integration_precision, int integration_verbosity
   ) : XSection{parameters, m1, m2, flav, integration_precision, integration_verbosity}, dS_{dS}, dC_{dC}, f{f_}
   {};

   std::array<double, 3> integrate();
   double integrand(std::array<double, 7> const&) const;

private:
   const double dS_;
   const double dC_;
   double alphas_ {}; ///< alpha_s(muR), set in integrate()
   std::function<double(double, Momenta const&)> f;
};

#endif // XSECTION_HNONC_H_
