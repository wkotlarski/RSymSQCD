#include "models/MRSSM.hpp"

#include "gtest/gtest.h"
#include <iomanip>

namespace {

TEST(MRSSMHardMatrixElementTest, BMP1) {
   static std::array<std::array<double, 4>, 5> p {{
      {{3042.4548058144451, 0, 0, 3042.4548058144451}},
         {{3042.4548058144451, 0, 0, -3042.4548058144451}},
         {{3000.4336882842676, -2407.3740392707309, -296.96044906456916, -932.18401859709491}},
         {{2979.7366113194435, 2419.4097890284415, 299.06182291926109, 828.15975008632654}},
         {{104.73931202517923, -12.035749757710732, -2.1013738546919383, 104.02426851076837}}
   }};

   MRSSMParameters params;
   params.MassTop = 172.;
   params.MassGlu = 1000.;
   params.MasssigmaO = 5000.;
   params.MassSq = 1500.;
   params.eta_sign = -1;
   params.delta = 0.;
   params.WidthGlu = -1.;

   MRSSM mrssm {params};
   static constexpr double alphas {8.41234775121963707e-02};

   // relative tolerances: the real MEs lose digits to cancellations
   // (here up to ~4e-11 in double)

   // pp -> suL suR
   EXPECT_NEAR(mrssm.matrixHard_uu_suLsuRg(alphas, p), 2.0376409677647898e-2,
               1e-10 * 2.0376409677647898e-2);
   EXPECT_NEAR(mrssm.matrixHard_gu_suLsuRubar(alphas, p),
               0.00011799531375086045, 1e-10 * 0.00011799531375086045);

   // pp -> suL suL*
   EXPECT_NEAR(mrssm.matrixHard_uubar_suLsuLdaggerg(alphas, p),
               8.6466120257818677e-3, 1e-10 * 8.6466120257818677e-3);
   EXPECT_NEAR(mrssm.matrixHard_ddbar_suLsuLdaggerg(alphas, p),
               3.2223163421746387e-3, 1e-10 * 3.2223163421746387e-3);
   EXPECT_NEAR(mrssm.matrixHard_gg_suLsuLdaggerg(alphas, p),
               4.4382130399335537e-3, 1e-10 * 4.4382130399335537e-3);
   EXPECT_NEAR(mrssm.matrixHard_gu_suLsuLdaggeru(alphas, p),
               1.313116332858502e-4, 1e-10 * 1.313116332858502e-4);
   EXPECT_NEAR(mrssm.matrixHard_gubar_suLsuLdaggerubar(alphas, p),
               5.759140411059864e-05, 1e-10 * 5.759140411059864e-05);
   EXPECT_NEAR(mrssm.matrixHard_gd_suLsuLdaggerd(alphas, p),
               2.1304668849551822e-05, 1e-10 * 2.1304668849551822e-05);
   EXPECT_NEAR(mrssm.matrixHard_gdbar_suLsuLdaggerdbar(alphas, p),
               1.8804695057321246e-05, 1e-10 * 1.8804695057321246e-05);

   // diagram subtraction: with a vanishing width |M|^2 of all diagrams
   params.WidthGlu = 1e-12 * params.MassGlu;
   const MRSSM mrssm_ds {params};
   EXPECT_NEAR(mrssm_ds.matrixHard_gu_suLsuRubar_DS(alphas, p)/mrssm.matrixHard_gu_suLsuRubar(alphas, p), 1., 1e-9);
   EXPECT_NEAR(mrssm_ds.matrixHard_gu_suLsuLdaggeru_DS(alphas, p)/mrssm.matrixHard_gu_suLsuLdaggeru(alphas, p), 1., 1e-9);
   EXPECT_NEAR(mrssm_ds.matrixHard_gubar_suLsuLdaggerubar_DS(alphas, p)/mrssm.matrixHard_gubar_suLsuLdaggerubar(alphas, p), 1., 1e-9);
}

}
