// Integrated Catani-Seymour dipoles against numerical integrals of the
// unintegrated ones, and relations between them

#include "catani_seymour/dipoles.hpp"
#include "catani_seymour/integrated.hpp"

#include <boost/math/quadrature/gauss_kronrod.hpp>
#include <gtest/gtest.h>

#include <cmath>

using namespace catani_seymour;

namespace {

constexpr double pi = 3.141592653589793238462643383279502884;
constexpr double CA = 3., CF = 4. / 3.;

template <class F> double integral(F const &f, double a, double b) {
   return boost::math::quadrature::gauss_kronrod<double, 31>::integrate(
      f, a, b, 10, 1e-11);
}

FinalEmitter emitter_type(ColouredParton const &p) {
   return p.type == PartonType::MassiveFermion ? FinalEmitter::Fermion
                                               : FinalEmitter::Scalar;
}

/// Splitting function of final_final over 8 pi alpha_s, from the dipole itself
/// at explicit momenta with the variables y, z_i of [CDST] eq. (5.12)
double splitting_function(ColouredParton const &j, double mk2, double Q2,
                          double y, double zi) {
   const double sbar = Q2 - j.m2 - mk2;
   const double pipj = 0.5 * y * sbar, rest = 0.5 * (1. - y) * sbar;
   const double pipk = zi * rest, pjpk = (1. - zi) * rest;
   // rest frame of Q: energies from the invariants, momenta in a plane
   const double Q = std::sqrt(Q2);
   const double ei = (pipj + pipk) / Q, ej = (j.m2 + pipj + pjpk) / Q;
   const double pj = std::sqrt(ej * ej - j.m2);
   const double cij = (ei * ej - pipj) / (ei * pj);
   const double sij = std::sqrt(std::max(0., (1. - cij) * (1. + cij)));
   const Vec4 pi_{ei, ei * sij, 0., ei * cij}, pj_{ej, 0., 0., pj};
   const Vec4 pk_{Q - ei - ej, -pi_[1], 0., -pi_[3] - pj};
   const Dipole d =
      final_final(1., pi_, {pj_, j.m2}, {pk_, mk2}, emitter_type(j));
   return d.unpolarised * -2. * pipj / (8. * pi);
}

/// Integral of the dipole (j, k) over the phase space of the gluon in
/// D dimensions, [CDST] eqs. (5.11), (5.16), divided by T_j^2 and in units of
/// alpha_s/(2 pi) (4 pi)^eps/Gamma(1 - eps)
Laurent numerical_dipole(ColouredParton const &j, double mk2, double s,
                         double mu2) {
   const double Q2 = s + j.m2 + mk2, a = j.m2 / Q2, sbar = s / Q2;
   const double muk = std::sqrt(mk2 / Q2);
   const double lambda = std::sqrt(sbar * sbar - 4. * a * mk2 / Q2);
   const double yp = 1. - 2. * muk * (1. - muk) / sbar;
   // int dy y^(-1-2 eps) G(y, eps), G = int dt (integrand for z = z- + t w)
   auto geometry = [&](double y) {
      const double v = std::sqrt(std::pow(2. * muk * muk + sbar * (1. - y), 2) -
                                 4. * muk * muk) /
                       (sbar * (1. - y));
      const double c = sbar / (2. * (a + sbar * y));
      return std::array{c * (1. - v), 2. * c * v}; // z-/y, (z+ - z-)/y
   };
   auto G = [&](double y) {
      const auto [zm, w] = geometry(y);
      return sbar / lambda * (1. - y) * w *
             integral(
                [&, zm = zm, w = w](double t) {
                   return y *
                          splitting_function(j, mk2, Q2, y, y * (zm + t * w));
                },
                0., 1.);
   };
   // soft limit: exact in y -> 0, with the O(eps) terms of the measure
   const auto [zm, w] = geometry(0.);
   auto soft = [&, zm = zm, w = w](double t) {
      return sbar / lambda * w * (2. / (1. + zm + t * w) - 2. * a / sbar);
   };
   const double G0 = integral(soft, 0., 1.);
   const double dG0 = integral(
      [&, w = w](double u) { // t = u^2 (3 - 2 u) for the logarithms at the ends
         const double t = u * u * (3. - 2. * u);
         return 6. * u * (1. - u) * soft(t) *
                (2. * std::log(lambda / (sbar * w)) - std::log(a) -
                 std::log(t * (1. - t)));
      },
      0., 1.);
   const double hard =
      integral([&](double y) { return (G(y) - G0) / y; }, 0., yp);
   const double pole = -0.5 * G0;
   return {0., pole,
           -0.5 * dG0 + G0 * std::log(yp) + hard + pole * std::log(mu2 / Q2)};
}

} // namespace

// the sum of the dipoles (j, k) and (k, j) for massive partons
TEST(CataniSeymourIntegrated, FinalFinal) {
   constexpr auto F = PartonType::MassiveFermion, S = PartonType::MassiveScalar;
   constexpr double mu2 = 1.7;
   for (auto [m1, m2, s] : {std::array{1., 1., 7.},
                            {1., 0.3, 5.},
                            {0.4, 1.5, 40.},
                            {1.2, 0.9, 2.5}}) {
      for (auto [t1, t2] : {std::array{F, F}, {S, S}, {F, S}, {S, F}}) {
         const ColouredParton j{t1, CA, m1 * m1}, k{t2, CF, m2 * m2};
         const Laurent a1 = I_term(j, k, s, mu2), a2 = I_term(k, j, s, mu2);
         const Laurent n1 = numerical_dipole(j, k.m2, s, mu2);
         const Laurent n2 = numerical_dipole(k, j.m2, s, mu2);
         EXPECT_NEAR(a1.single_pole + a2.single_pole,
                     n1.single_pole + n2.single_pole, 1e-9);
         EXPECT_NEAR(a1.finite + a2.finite, n1.finite + n2.finite, 1e-6)
            << m1 << " " << m2 << " " << s << " types " << int(t1) << int(t2);
      }
   }
}

// Emitter in the final state, spectator in the initial state: the difference
// between fermion and scalar comes from 2 - (1 + z_j) = z_i in the splitting
// function, which gives (1-x)/(2 (1-x+r)^2) and nothing else
TEST(CataniSeymourIntegrated, FermionMinusScalarFinalInitial) {
   constexpr double s = 5., m2 = 1.3, mu2 = 2.;
   const ColouredParton f{PartonType::MassiveFermion, CA, m2};
   const ColouredParton o{PartonType::MassiveScalar, CA, m2};
   const ColouredParton a{PartonType::Quark, CF};
   const CollinearRemainder R(InitialSplitting::QuarkToQuark);
   const Laurent If = I_term(f, a, s, mu2), Io = I_term(o, a, s, mu2);
   EXPECT_NEAR(If.double_pole, Io.double_pole, 1e-14);
   EXPECT_NEAR(If.single_pole, Io.single_pole, 1e-14);
   // K, P and I have opposite signs
   auto expected = [&](double x) {
      return -0.5 * (1. - x) / std::pow(1. - x + m2 / s, 2);
   };
   for (double x : {0.1, 0.5, 0.9}) {
      EXPECT_NEAR(R.final_continuum(x, s, f, mu2) -
                     R.final_continuum(x, s, o, mu2),
                  expected(x), 1e-13);
      EXPECT_NEAR(R.final_plus(x, s, f, mu2) - R.final_plus(x, s, o, mu2),
                  expected(x), 1e-13);
   }
   const double delta = R.final_delta(s, f, mu2) - R.final_delta(s, o, mu2) -
                        (If.finite - Io.finite) - integral(expected, 0., 1.);
   EXPECT_NEAR(delta, 0., 1e-10);
}

// ln(mu_F^2) multiplies P^{ab}(x)/T_b^2 in every spectator term, and so
// -P^{ab}(x) in the sum, by colour conservation
TEST(CataniSeymourIntegrated, FactorisationScale) {
   const ColouredParton j{PartonType::MassiveScalar, CA, 1.};
   for (auto splitting :
        {InitialSplitting::QuarkToQuark, InitialSplitting::GluonToQuark,
         InitialSplitting::QuarkToGluon, InitialSplitting::GluonToGluon}) {
      const CollinearRemainder R(splitting);
      const double Tb2 = is_spin_correlated(splitting) ? CA : CF;
      const double x = 0.3, e = std::exp(1.);
      const double dfinal =
         R.final_continuum(x, 3., j, e) - R.final_continuum(x, 3., j, 1.);
      const double dinitial =
         R.initial_continuum(x, 4., e) - R.initial_continuum(x, 4., 1.);
      EXPECT_NEAR(dfinal, dinitial, 1e-13);
      const double y = 1. - x;
      const double P =
         splitting == InitialSplitting::QuarkToQuark   ? CF * (1. + x * x) / y
         : splitting == InitialSplitting::GluonToQuark ? 0.5 * (x * x + y * y)
         : splitting == InitialSplitting::QuarkToGluon
            ? CF * (1. + y * y) / x
            : 2. * CA * (x / y + y / x + x * y);
      EXPECT_NEAR(dfinal * Tb2, P, 1e-13);
      EXPECT_EQ(R.diagonal(), splitting == InitialSplitting::QuarkToQuark ||
                                 splitting == InitialSplitting::GluonToGluon);
   }
}

TEST(CataniSeymourIntegrated, WrongMass) {
   const ColouredParton q{PartonType::Quark, CF, 1.};
   const ColouredParton o{PartonType::MassiveScalar, CA, 0.};
   EXPECT_THROW(I_term(q, q, 1., 1.), std::invalid_argument);
   EXPECT_THROW(I_term(o, o, 1., 1.), std::invalid_argument);
}
