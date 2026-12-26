// Colour and spin correlations of the Borns of sgluon pair production, used
// with Catani-Seymour subtraction

#include "models/sgluon_pair_correlations.hpp"
#include "constants.hpp"

#include "gtest/gtest.h"

#include <cmath>

namespace {

constexpr double m2 = 1000. * 1000.;
constexpr double s = 6.25e6;

/// sum_k T_j.T_k = 0 for every parton j, with T_j^2 = C_j
void expect_colour_conservation(ColourCorrelators const &c, double C_initial) {
   for (int i : {0, 1}) {
      EXPECT_NEAR(c.ab + c.initial_final[i][0] + c.initial_final[i][1],
                  -C_initial, 1e-13);
      EXPECT_NEAR(c.c34 + c.initial_final[0][i] + c.initial_final[1][i], -CA,
                  1e-13);
   }
}

/// momenta with azimuth phi of p[2]
CorrelatedBorn::Momenta momenta(double cos_theta, double phi) {
   const double E = 0.5 * std::sqrt(s), k = std::sqrt(E * E - m2);
   const double sin_theta = std::sqrt(1. - cos_theta * cos_theta);
   const double x = k * sin_theta * std::cos(phi),
                y = k * sin_theta * std::sin(phi), z = k * cos_theta;
   return {{{E, 0., 0., E}, {E, 0., 0., -E}, {E, x, y, z}, {E, -x, -y, -z}}};
}

} // namespace

TEST(SgluonPairCorrelations, ColourConservation) {
   expect_colour_conservation(sgluon_pair::qqbar_correlators(), CF);
   for (double cos_theta : {-0.9, 0., 0.3, 0.99}) {
      const auto p = momenta(cos_theta, 0.);
      const double T = m2 - 2. * (p[0][0] * p[2][0] - p[0][3] * p[2][3]);
      expect_colour_conservation(sgluon_pair::gg_correlators(s, T, m2), CA);
   }
}

TEST(SgluonPairCorrelations, PolarisationAverage) {
   const catani_seymour::Vec4 ex{0., 1., 0., 0.}, ey{0., 0., 1., 0.};
   for (double cos_theta : {-0.9, 0., 0.3, 0.99}) {
      const auto p = momenta(cos_theta, 0.7);
      for (int leg : {0, 1}) {
         EXPECT_NEAR(0.5 * (sgluon_pair::gg_polarisation(p, leg, ex, m2) +
                            sgluon_pair::gg_polarisation(p, leg, ey, m2)),
                     1., 1e-13);
         // gauge invariance: e + c p[leg]
         catani_seymour::Vec4 e = ex;
         for (int mu = 0; mu < 4; ++mu) {
            e[mu] += 0.37 * p[leg][mu] / p[leg][0];
         }
         EXPECT_NEAR(sgluon_pair::gg_polarisation(p, leg, e, m2),
                     sgluon_pair::gg_polarisation(p, leg, ex, m2), 1e-12);
      }
   }
}
