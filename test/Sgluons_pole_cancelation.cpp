#include "models/Sgluons.hpp"
#include "constants.hpp"

#include "loop_functions.hpp"

#include "gtest/gtest.h"
#include <cmath>
#include <random>

#include <boost/math/special_functions/pow.hpp>
using boost::math::pow;

namespace {

// The double pole of the virtual corrections cancels against the one of the
// integrated soft emission. The single pole needs the collinear part as well
// and is checked by the delta_S independence of the integrated cross section.
TEST(SgluonsPoleCancelation, DoublePole) {
   SgluonParameters params;
   params.mO = 1500.;
   params.mt = 173.;

   const Sgluons sgluons {params};

   static constexpr double alphas {0.1184};
   const double alpha_o_2pi = alphas/(2.*pi);
   static constexpr double mu = 1500.;
   const double m2 = pow<2>(params.mO);

   loop_functions::initialize();

   std::mt19937 gen(12345);
   std::uniform_real_distribution<> sqrtSdis(2.*params.mO*1.001, 20'000.);
   std::uniform_real_distribution<> cthdis(-0.99, 0.99);
   for (int i = 0; i < 50; i++) {
      const double S = pow<2>(sqrtSdis(gen));
      const double cth = cthdis(gen);
      const double b = std::sqrt(1. - 4.*m2/S);
      const double T = m2 - 0.5*S*(1. - b*cth);
      const double theta = std::acos(cth);

      const double born_uubar = sgluons.matrixTree_uubar_OO(alphas, S, T, 0);
      EXPECT_NEAR(
         (sgluons.matrixVirt_uubar_OO(alphas, S, T, 0., 0, -2, mu)
          + sgluons.matrixSoft_uubar_OOg_dp(alphas, S, theta))/(alpha_o_2pi*born_uubar),
         0., 1e-9)
         << "uubar -> OO at sqrt(S) = " << std::sqrt(S) << ", cos(theta) = " << cth;

      const double born_gg = sgluons.matrixTree_gg_OO(alphas, S, T, 0);
      EXPECT_NEAR(
         (sgluons.matrixVirt_gg_OO(alphas, S, T, 0., 0, -2, mu)
          + sgluons.matrixSoft_gg_OOg_dp(alphas, S, theta))/(alpha_o_2pi*born_gg),
         0., 1e-9)
         << "gg -> OO at sqrt(S) = " << std::sqrt(S) << ", cos(theta) = " << cth;
   }
}
} // namespace
