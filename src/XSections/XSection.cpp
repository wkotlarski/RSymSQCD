#include "XSections/XSection.hpp"

#include "LHAPDF/LHAPDF.h"

#include <vector>

void XSection::xfx_all(double x, std::vector<double> &xf) const {
   pdf_->xfxQ(x, muF_, xf);
}

double XSection::parton_luminosity(double x1, double x2) const {
   // thread_local: XSection_HnonC evaluates the integrand in threads
   thread_local std::vector<double> f1(13), f2(13);
   xfx_all(x1, f1);
   xfx_all(x2, f2);
   double lumi = 0.;
   for (auto const &fl : flav_) {
      lumi += fl.at(2) * f1[pdf_index(fl.at(0))] * f2[pdf_index(fl.at(1))];
   }
   return lumi / (x1 * x2);
}
