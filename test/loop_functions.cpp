#include "loop_functions.hpp"

#include "gtest/gtest.h"

#include <cmath>
#include <complex>

using namespace loop_functions;

// Triangles and boxes with phi_O (M^2 = 2 m^2, i.e. m_O = m_squark = 2
// m_gluino) for which one of the two implementations in Collier returns NaN.
// The values are those of LoopTools
TEST(LoopFunctions, SpecialMasses) {
   setmudim(4e6);
   setlambda(0);
   const double m2 = 4e6;
   for (double M2 : {8e6, 8000000.0000000009}) {
      const auto c0 = C0i(cc0, m2, 16000586.220740469, m2, m2, M2, M2) * m2;
      EXPECT_NEAR(c0.real(), -0.438829553, 1e-8);
      EXPECT_NEAR(c0.imag(), 0., 1e-8);
      const auto c1 = C0i(cc1, m2, 16000586.220740469, m2, m2, M2, M2) * m2;
      EXPECT_NEAR(c1.real(), 0.1427010474, 1e-8);
      const auto c00 = C0i(cc00, m2, 16000586.220740469, m2, m2, M2, M2);
      EXPECT_NEAR(c00.real(), -0.03539542496, 1e-8);
      // the integrals are finite for all s
      for (int i = 0; i < 300; ++i) {
         const double s = 4. * m2 * (1. + std::pow(10., -4. + 0.015 * i));
         const double t =
            m2 - 0.5 * s * (1. - 0.3 * std::sqrt(1. - 4. * m2 / s));
         EXPECT_TRUE(std::isfinite(std::abs(C0i(cc0, m2, s, m2, m2, M2, M2))))
            << s;
         EXPECT_TRUE(std::isfinite(
            std::abs(D0i(dd1, 0., s, m2, t, 0., m2, M2, M2, M2, m2))))
            << s;
         clearcache();
      }
   }
}
