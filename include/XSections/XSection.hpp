#ifndef XSECTION_H_
#define XSECTION_H_

#include <array>
#include <cmath>
#include <vector>
#include <functional>

namespace LHAPDF {
   class PDF;
}

struct XSectionParameters {
   double sqrtS;
   double muR;
   double muF;
   LHAPDF::PDF* pdf;
};

class XSection {
public:
   XSection(XSectionParameters const& parameters, double m1, double m2, std::vector<std::array<int, 3>> const& flav, int integration_precision, int integration_verbosity)
      : m1_{m1}, m2_{m2},
        sqrtS_{parameters.sqrtS}, muR_{parameters.muR}, muF_{parameters.muF},
        flav_{flav}, pdf_{parameters.pdf},
        integration_precision_{integration_precision}, integration_verbosity_{integration_verbosity}
   {};

protected:
   // 2 -> 2 kinematics of the final-state particles with masses m1_ and m2_
   // (p[2] and p[3] of the 2 -> 3 momenta)

   // Kaellen function lambda(a, b, c)
   static double kallen(double a, double b, double c) {
      return a*a + b*b + c*c - 2.*(a*b + a*c + b*c);
   }
   // lambda(s, m1^2, m2^2) factorised: accurate near threshold, where the
   // expanded form loses digits
   double kallen_final(double s) const {
      return (s - (m1_ + m2_)*(m1_ + m2_))*(s - (m1_ - m2_)*(m1_ - m2_));
   }
   // threshold of the partonic s
   double s_threshold() const { return (m1_ + m2_)*(m1_ + m2_); }
   // final state heavier than the collider energy: the cross section vanishes
   // (integrating anyway asks the PDFs for x > 1)
   bool kinematically_closed() const { return m1_ + m2_ >= sqrtS_; }
   // range of T = (p1 - p3)^2 at partonic s
   std::array<double, 2> t_range(double s) const {
      const double m1_sqr = m1_*m1_, m2_sqr = m2_*m2_;
      const double mid = 0.5*(m1_sqr + m2_sqr - s);
      const double half = std::sqrt(mid*mid - m1_sqr*m2_sqr);
      return {mid - half, mid + half};
   }
   // lambda^(1/2)(s, m1^2, m2^2)/s: the velocity of the final-state particles
   // in the partonic CMS for m1_ = m2_, and 2|p|/sqrt(s) in general
   double beta(double s) const {
      return std::sqrt(kallen(s, m1_*m1_, m2_*m2_))/s;
   }

   // index of the parton with PDG code pid in the vectors filled by xfx_all
   // (LHAPDF5 convention: pid + 6, the gluon at 6)
   static int pdf_index(int pid) { return pid == 21 ? 6 : pid + 6; }
   // x f(x, muF) of all 13 partons in one LHAPDF call: one knot search and one
   // set of logarithms instead of one per parton (the PDF lookups dominate the
   // soft-collinear and hard integrands)
   void xfx_all(double x, std::vector<double>& xf) const;
   // sum over flav_ of weight f_i(x1) f_j(x2), divided by x1 x2
   double parton_luminosity(double x1, double x2) const;

   const double sqrtS_;
   const double m1_;
   const double m2_;
   const double muR_;
   const double muF_;
   const std::vector<std::array<int, 3>> flav_ {};
   const LHAPDF::PDF* const pdf_;
   const int integration_verbosity_;
   const int integration_precision_;
};

#endif // XSECTION_H_
