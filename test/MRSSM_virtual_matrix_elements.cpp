#include "models/MRSSM.hpp"
#include "constants.hpp"

#include "loop_functions.hpp"

#include "gtest/gtest.h"
#include <cmath>
#include <iomanip>
#include <limits>

namespace {

// the reference values come from LoopTools; Collier agrees with them to ~1e-14
// relative
double tol(double looptools_tolerance) {
   return loop_functions::get_library() == loop_functions::Library::Collier
             ? 100. * looptools_tolerance
             : looptools_tolerance;
}

// Appendix C of arXiv:1707.04557
TEST(MRSSMVirtualMatrixElementTest, AppendixC) {
   MRSSMParameters params;
   params.MassTop = 172.;
   params.MassGlu = 1000.;
   params.MasssigmaO = 5000.;
   params.MassSq = 1500.;
   params.WidthGlu = -1.;

   MRSSM mrssm {params};

   static constexpr double alphas {0.1184};
   static constexpr double S = 6000.*6000;
   static constexpr double T = -22208172;

   static constexpr double mu = 1500.;

   const double born_uu_suLsuR = mrssm.matrixTree_uu_suLsuR(alphas, S, T, 0);
   const double born_uubar_suLsuLdagger = mrssm.matrixTree_uubar_suLsuLdagger(alphas, S, T, 0);
   const double born_ddbar_suLsuLdagger = mrssm.matrixTree_ddbar_suLsuLdagger(alphas, S, T, 0);
   const double born_gg_suLsuLdagger = mrssm.matrixTree_gg_suLsuLdagger(alphas, S, T, 0);
   const double alpha_o_2pi = alphas/(2.*pi);

   loop_functions::initialize();

   // uu -> suL suR
   EXPECT_NEAR(
      mrssm.matrixVirt_uu_suLsuR(alphas, S, T, 0, 0, -2, mu) /
         (alpha_o_2pi * born_uu_suLsuR),
      -8 / 3.,
      tol(4 * std::numeric_limits<double>::epsilon() * std::abs(-8 / 3.)));
   EXPECT_NEAR((mrssm.matrixVirt_uu_suLsuR(alphas, S, T, 0, 0, -1, mu) -
                2. * mrssm.matrixVirt_uu_suLsuR(alphas, S, T, 0, 1, -2, mu)) /
                  (alpha_o_2pi * born_uu_suLsuR),
               6.3424494456737985, tol(6e-15));
   EXPECT_NEAR((mrssm.matrixVirt_uu_suLsuR(alphas, S, T, 1, 0, 0, mu) -
                2. * mrssm.matrixVirt_uu_suLsuR(alphas, S, T, 0, 1, -1, mu) +
                4. * mrssm.matrixVirt_uu_suLsuR(alphas, S, T, 0, 2, -2, mu)) /
                  (alpha_o_2pi * born_uu_suLsuR),
               36.720472180005572, tol(8e-14));

   // uubar -> suL suL*
   EXPECT_NEAR(
      mrssm.matrixVirt_uubar_suLsuLdagger(alphas, S, T, 0, 0, -2, mu) /
         (alpha_o_2pi * born_uubar_suLsuLdagger),
      -8 / 3.,
      tol(4 * std::numeric_limits<double>::epsilon() * std::abs(-8 / 3.)));
   EXPECT_NEAR(
      (mrssm.matrixVirt_uubar_suLsuLdagger(alphas, S, T, 0, 0, -1, mu) -
       2. * mrssm.matrixVirt_uubar_suLsuLdagger(alphas, S, T, 0, 1, -2, mu)) /
         (alpha_o_2pi * born_uubar_suLsuLdagger),
      4.8560767580444564, tol(2e-14));
   EXPECT_NEAR(
      (mrssm.matrixVirt_uubar_suLsuLdagger(alphas, S, T, 1, 0, 0, mu) -
       2. * mrssm.matrixVirt_uubar_suLsuLdagger(alphas, S, T, 0, 1, -1, mu) +
       4. * mrssm.matrixVirt_uubar_suLsuLdagger(alphas, S, T, 0, 2, -2, mu)) /
         (alpha_o_2pi * born_uubar_suLsuLdagger),
      18.078757030780139, tol(3e-14));

   // ddbar -> suL suL*
   EXPECT_NEAR(
      mrssm.matrixVirt_ddbar_suLsuLdagger(alphas, S, T, 0, 0, -2, mu) /
         (alpha_o_2pi * born_ddbar_suLsuLdagger),
      -8 / 3.,
      tol(4 * std::numeric_limits<double>::epsilon() * std::abs(-8 / 3.)));
   EXPECT_NEAR(
      (mrssm.matrixVirt_ddbar_suLsuLdagger(alphas, S, T, 0, 0, -1, mu) -
       2. * mrssm.matrixVirt_ddbar_suLsuLdagger(alphas, S, T, 0, 1, -2, mu)) /
         (alpha_o_2pi * born_ddbar_suLsuLdagger),
      4.8369561733416342, tol(6e-15));
   EXPECT_NEAR(
      (mrssm.matrixVirt_ddbar_suLsuLdagger(alphas, S, T, 1, 0, 0, mu) -
       2. * mrssm.matrixVirt_ddbar_suLsuLdagger(alphas, S, T, 0, 1, -1, mu) +
       4. * mrssm.matrixVirt_ddbar_suLsuLdagger(alphas, S, T, 0, 2, -2, mu)) /
         (alpha_o_2pi * born_ddbar_suLsuLdagger),
      -4.713602224435669, tol(3e-14));

   // gg -> suL suL*
   EXPECT_NEAR(mrssm.matrixVirt_gg_suLsuLdagger(alphas, S, T, 0, 0, -2, mu) /
                  (alpha_o_2pi * born_gg_suLsuLdagger),
               -6.0, tol(2e-14));
   EXPECT_NEAR(
      (mrssm.matrixVirt_gg_suLsuLdagger(alphas, S, T, 0, 0, -1, mu) -
       2. * mrssm.matrixVirt_gg_suLsuLdagger(alphas, S, T, 0, 1, -2, mu)) /
         (alpha_o_2pi * born_gg_suLsuLdagger),
      8.4161500386713985, tol(5e-14));
   EXPECT_NEAR(
      (mrssm.matrixVirt_gg_suLsuLdagger(alphas, S, T, 1, 0, 0, mu) -
       2. * mrssm.matrixVirt_gg_suLsuLdagger(alphas, S, T, 0, 1, -1, mu) +
       4. * mrssm.matrixVirt_gg_suLsuLdagger(alphas, S, T, 0, 2, -2, mu)) /
         (alpha_o_2pi * born_gg_suLsuLdagger),
      -3.7965233237193581, 1e-12);
}

// Table of matrix elements in the paper on RSymSQCD: gluino pairs, squark +
// gluino and sigma_O pairs at the phase-space point of AppendixC. They agree
// with GoSam to 1e-13; uubar -> glu glubar is in CDR here (Born with an
// O(epsilon) part) and was compared with a 4-dimensional Born.
TEST(MRSSMVirtualMatrixElementTest, NewProcesses) {
   struct Reference {
      const char *name;
      double MasssigmaO;
      double (MRSSM::*tree)(double, double, double, int) const;
      double (MRSSM::*virt)(double, double, double, double, int, int,
                            double) const;
      double born, double_pole, single_pole, finite;
   };
   const Reference references[] = {
      {"uubar_glglbar", 5000., &MRSSM::matrixTree_uubar_glglbar,
       &MRSSM::matrixVirt_uubar_glglbar, 2.704641686073328, -8 / 3.,
       14.73921494745727, 18.9646870832084},
      {"gg_glglbar", 5000., &MRSSM::matrixTree_gg_glglbar,
       &MRSSM::matrixVirt_gg_glglbar, 10.71989471267027, -6., 16.79127378917227,
       12.9434285066039},
      {"ug_suLglbar", 5000., &MRSSM::matrixTree_ug_suLglbar,
       &MRSSM::matrixVirt_ug_suLglbar, 0.7856855108956553, -13 / 3.,
       9.227555198212501, 12.61491280996127},
      {"uubar_sigmaOsigmaO", 1000., &MRSSM::matrixTree_uubar_sigmaOsigmaO,
       &MRSSM::matrixVirt_uubar_sigmaOsigmaO, 0.594140609532759, -8 / 3.,
       14.31777515568847, 24.33120818421011},
      {"gg_sigmaOsigmaO", 1000., &MRSSM::matrixTree_gg_sigmaOsigmaO,
       &MRSSM::matrixVirt_gg_sigmaOsigmaO, 1.510778352046112, -6.,
       16.79127378917224, 25.82065351968517},
   };

   static constexpr double alphas{0.1184};
   static constexpr double S = 6000. * 6000;
   static constexpr double T = -22208172;
   static constexpr double mu = 1500.;
   static constexpr double rel = 1e-12;

   loop_functions::initialize();

   for (const auto &r : references) {
      SCOPED_TRACE(r.name);
      MRSSMParameters params;
      params.MassTop = 172.;
      params.MassGlu = 1000.;
      params.MasssigmaO = r.MasssigmaO;
      params.MassSq = 1500.;
      params.WidthGlu = -1.;
      const MRSSM mrssm{params};

      const double born = (mrssm.*r.tree)(alphas, S, T, 0);
      const auto virt = [&](double finite_gs, int dminus4, int eps) {
         return (mrssm.*r.virt)(alphas, S, T, finite_gs, dminus4, eps, mu) /
                (alphas / (2. * pi) * born);
      };
      EXPECT_NEAR(born, r.born, rel * r.born);
      EXPECT_NEAR(virt(0, 0, -2), r.double_pole, rel * std::abs(r.double_pole));
      EXPECT_NEAR(virt(0, 0, -1) - 2. * virt(0, 1, -2), r.single_pole,
                  rel * std::abs(r.single_pole));
      EXPECT_NEAR(virt(1, 0, 0) - 2. * virt(0, 1, -1) + 4. * virt(0, 2, -2),
                  r.finite, rel * std::abs(r.finite));
   }
}
}
