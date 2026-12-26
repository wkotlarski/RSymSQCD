// Total cross section of e+ e- -> gamma* -> Q Qbar at O(alpha_s) with massive
// final-final dipoles, against the closed formula

#include "catani_seymour/dipoles.hpp"
#include "catani_seymour/integrated.hpp"

#include <boost/math/quadrature/gauss_kronrod.hpp>
#include <gtest/gtest.h>

#include <array>
#include <cmath>

using namespace catani_seymour;

namespace {

constexpr double pi = 3.141592653589793238462643383279502884;
constexpr double CF = 4. / 3.;

template <class F> double integral(F const &f, double a, double b) {
   return boost::math::quadrature::gauss_kronrod<double, 31>::integrate(
      f, a, b, 8, 1e-9);
}

double Li2(double x) { // 0 < |x| < 1
   return integral([x](double t) { return -std::log1p(-x * t) / t; }, 0., 1.);
}

// All cross sections in units of the one for massless quarks at leading order,
// the corrections also in units of C_F alpha_s/pi
struct HeavyQuarks {
   double s, m2;
   double beta = std::sqrt(1. - 4. * m2 / s);
   double p = 4. * m2 / (s * (1. + beta) * (1. + beta)), L = -std::log(p);

   double born() const { return beta * (3. - beta * beta) / 2.; }

   /// Hoang, Kuehn, Teubner, hep-ph/9505262
   double exact() const {
      const double b2 = beta * beta;
      return (3. - b2) * (1. + b2) / 2. *
                (4. * Li2(p) + 2. * Li2(-p) -
                 L * (2. * std::log1p(-p) + std::log1p(p))) -
             beta * (3. - b2) * (2. * std::log1p(-p) + std::log1p(p)) +
             (1. - beta) * (33. - 39. * beta - 17. * b2 + 7. * b2 * beta) /
                16. * L +
             3. * beta * (5. - 3. * b2) / 8.;
   }

   /// Dirac and Pauli form factors of the photon vertex in QED, continued to
   /// s > 4 m^2, with the photon mass replaced by ln(lambda^2) -> 1/eps +
   /// ln(mu^2)
   Laurent virtual_correction(double mu2) const {
      const double coth = (1. + beta * beta) / (2. * beta);
      const double c = L * coth - 1.;
      const double F1 = (1. + 0.5 * std::log(mu2 / m2)) * c -
                        2. * coth *
                           ((L * L - pi * pi) / 8. + 0.5 * L * std::log1p(-p) -
                            0.5 * Li2(p) - pi * pi / 24.) -
                        0.25 * L / beta;
      const double F2 = -m2 * L / (s * beta);
      return {0., c * born(), 2. * F1 * born() + 3. * beta * F2};
   }

   Laurent insertion_operator(double mu2) const {
      const ColouredParton q{PartonType::MassiveFermion, CF, m2};
      const Laurent I = I_term(q, q, s - 2. * m2, mu2);
      return {born() * I.double_pole, born() * I.single_pole,
              born() * I.finite};
   }

   /// real emission minus dipoles at the energies x sqrt(s)/2 of the quarks
   double subtracted(double x1, double x2) const {
      const double r = m2 / s, d1 = 1. - x1, d2 = 1. - x2;
      const double sum = 1. / d1 + 1. / d2;
      const double real =
         0.5 *
         ((x1 * x1 + x2 * x2) / (d1 * d2) - 4. * r * sum -
          2. * r * (1. / (d1 * d1) + 1. / (d2 * d2)) - 4. * r * r * sum * sum);
      const double e = std::sqrt(s) / 2., x3 = 2. - x1 - x2;
      const double k1 = e * std::sqrt(x1 * x1 - 4. * r);
      const double c = (e * e * x1 * x3 - 0.5 * s * d2) / (k1 * e * x3);
      const double sn = std::sqrt(std::max(0., (1. - c) * (1. + c)));
      const Vec4 q{e * x1, 0., 0., k1};
      const Vec4 g{e * x3, e * x3 * sn, 0., e * x3 * c};
      const Vec4 qbar{e * x2, -g[1], 0., -k1 - g[3]};
      const Parton Q{q, m2}, Qbar{qbar, m2};
      // <T_1.T_2> = -C_F
      const double dipoles =
         -(final_final(1., g, Q, Qbar, FinalEmitter::Fermion).unpolarised +
           final_final(1., g, Qbar, Q, FinalEmitter::Fermion).unpolarised);
      return real - born() * s / (16. * pi * beta) * dipoles;
   }

   double subtracted_real() const {
      return integral(
         [&](double x3) {
            const double w =
               x3 * std::sqrt(1. - 4. * m2 / (s * (1. - x3))); // x1 - x2
            return w * integral(
                          [&](double u) {
                             const double x1 = 1. - 0.5 * x3 + 0.5 * w * u;
                             return 0.5 * subtracted(x1, 2. - x3 - x1);
                          },
                          -1., 1.);
         },
         0., beta * beta);
   }
};

} // namespace

/// alpha_s = 0.12, mu = 91.188 GeV, m_b = 5 GeV, 1/alpha = 137: closed formula
/// and results of the dipole subtraction written in 2017 for RSymSQCD, in fb
TEST(CataniSeymourHeavyQuarks, BottomQuarks) {
   const double mu2 = 91.188 * 91.188, to_fb = 3.8937937e11;
   for (auto [sqrts, total, V_plus_I, real] :
        {std::array{11., 200630.5596, 53018.9, 6669.23},
         {110., 2487.652482, 122.2734157, -28.50232}}) {
      const HeavyQuarks h{sqrts * sqrts, 25.};
      const double massless =
         4. * pi / (3. * sqrts * sqrts * 137. * 137.) / 3. * to_fb;
      const double c = massless * CF * 0.12 / pi;
      EXPECT_NEAR((massless * h.born() + c * h.exact()) / total, 1., 5e-8);
      EXPECT_NEAR(c *
                     (h.virtual_correction(mu2).finite +
                      h.insertion_operator(mu2).finite) /
                     V_plus_I,
                  1., 3e-6);
      EXPECT_NEAR(c * h.subtracted_real() / real, 1., 2e-5);
   }
}

TEST(CataniSeymourHeavyQuarks, TotalCrossSection) {
   for (double sqrts : {10.5, 11., 20., 110., 500.}) {
      const HeavyQuarks h{sqrts * sqrts, 25.};
      for (double mu : {5., 91.188}) {
         const Laurent V = h.virtual_correction(mu * mu);
         const Laurent I = h.insertion_operator(mu * mu);
         EXPECT_NEAR(V.single_pole + I.single_pole, 0., 1e-12) << sqrts;
         EXPECT_NEAR(V.finite + I.finite + h.subtracted_real(), h.exact(), 1e-6)
            << "sqrt(s) = " << sqrts << ", mu = " << mu;
      }
   }
}
