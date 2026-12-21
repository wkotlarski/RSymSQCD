// Checks of the MRSSM pseudoscalar sgluon pair (sigma_O sigma_O) and of
// u dbar -> suL sdL*:
//  - IR poles: V + S = 0 for the double pole, V + S + 2 A1 = 0 for the single
//    one (A1: the Harris-Owens collinear terms of each massless initial parton);
//  - decoupling: for heavy gluino and squarks the sigma_O pair virtual
//    approaches the one of the sgluon simplified model.
#include "models/MRSSM.hpp"
#include "models/Sgluons.hpp"
#include "constants.hpp"

#include "loop_functions.hpp"

#include "gtest/gtest.h"
#include <cmath>

#include <boost/math/special_functions/pow.hpp>
using boost::math::pow;

namespace {

constexpr double alphas {0.1};
const double alpha_o_2pi = alphas/(2.*pi);

double A1g(double dS) { return 2.*CA*std::log(dS) + (11.*CA - 2.*5.)/6.; }
double A1q(double dS) { return CF*(2.*std::log(dS) + 1.5); }

// {S, theta, dS, mu}
constexpr double points[][4] {
   {6.25e6, 1.0, 1e-4, 1000.}, {1.6e7, 2.3, 1e-3, 1500.}, {4.41e6, 0.4, 1e-5, 700.}, {9e6, 1.9, 1e-2, 3000.}
};

MRSSMParameters make_parameters(double mgl, double msq, double msigma) {
   MRSSMParameters p {};
   p.MassTop = 173.;
   p.MassGlu = mgl;
   p.MassSq = msq;
   p.MasssigmaO = msigma;
   p.eta_sign = -1;
   p.WidthGlu = -1.;
   p.WidthSq = -1.;
   return p;
}

double mandelstam_t(double S, double theta, double m2) {
   const double b = std::sqrt(1. - 4.*m2/S);
   return m2 - 0.5*S*(1. - b*std::cos(theta));
}

TEST(MRSSMSgluonPair, PoleCancelation) {
   loop_functions::initialize();
   const MRSSM m {make_parameters(1500., 2000., 1000.)};
   const double m2 = pow<2>(1000.);
   for (auto const& [S, th, dS, mu] : points) {
      const double T = mandelstam_t(S, th, m2);
      const double Bg = alpha_o_2pi*m.matrixTree_gg_sigmaOsigmaO(alphas, S, T, 0);
      const double Bq = alpha_o_2pi*m.matrixTree_uubar_sigmaOsigmaO(alphas, S, T, 0);
      EXPECT_NEAR((m.matrixVirt_gg_sigmaOsigmaO(alphas, S, T, 0., 0, -1, mu)
                   + m.matrixSoft_gg_sigmaOsigmaOg_sp(alphas, S, th, dS, mu))/Bg + 2.*A1g(dS), 0., 1e-9)
         << "gg, S = " << S;
      EXPECT_NEAR((m.matrixVirt_uubar_sigmaOsigmaO(alphas, S, T, 0., 0, -1, mu)
                   + m.matrixSoft_uubar_sigmaOsigmaOg_sp(alphas, S, th, dS, mu))/Bq + 2.*A1q(dS), 0., 1e-9)
         << "uubar, S = " << S;
      EXPECT_NEAR((m.matrixVirt_gg_sigmaOsigmaO(alphas, S, T, 0., 0, -2, mu)
                   + m.matrixSoft_gg_sigmaOsigmaOg_dp(alphas, S, th))/Bg, 0., 1e-9)
         << "gg, S = " << S;
      EXPECT_NEAR((m.matrixVirt_uubar_sigmaOsigmaO(alphas, S, T, 0., 0, -2, mu)
                   + m.matrixSoft_uubar_sigmaOsigmaOg_dp(alphas, S, th))/Bq, 0., 1e-9)
         << "uubar, S = " << S;
   }
}

TEST(MRSSMSgluonPair, Decoupling) {
   loop_functions::initialize();
   SgluonParameters sp;
   sp.mO = 1000.;
   sp.mt = 173.;
   const Sgluons sg {sp};
   const MRSSM m {make_parameters(1e5, 1e5, 1000.)};
   const double S = 9e6, mu = 1000.;
   const double T = mandelstam_t(S, 1.1, pow<2>(1000.));
   const double Bg = m.matrixTree_gg_sigmaOsigmaO(alphas, S, T, 0);
   const double Bq = m.matrixTree_uubar_sigmaOsigmaO(alphas, S, T, 0);
   EXPECT_NEAR(Bg/sg.matrixTree_gg_OO(alphas, S, T, 0), 1., 1e-12);
   EXPECT_NEAR(Bq/sg.matrixTree_uubar_OO(alphas, S, T, 0), 1., 1e-12);
   // the difference falls off like 1/M^2: 1.4e-4 (gg) and 3.6e-4 (uubar) at M = 1e5
   EXPECT_NEAR(m.matrixVirt_gg_sigmaOsigmaO(alphas, S, T, 1., 0, 0, mu)/(alpha_o_2pi*Bg),
               sg.matrixVirt_gg_OO(alphas, S, T, 1., 0, 0, mu)/(alpha_o_2pi*Bg), 1e-3);
   EXPECT_NEAR(m.matrixVirt_uubar_sigmaOsigmaO(alphas, S, T, 1., 0, 0, mu)/(alpha_o_2pi*Bq),
               sg.matrixVirt_uubar_OO(alphas, S, T, 1., 0, 0, mu)/(alpha_o_2pi*Bq), 1e-3);
}

TEST(MRSSMQQprimeSquarkPair, PoleCancelation) {
   loop_functions::initialize();
   const double m2 = pow<2>(1500.);
   for (const double mgl : {1000., 2000.}) {
      const MRSSM m {make_parameters(mgl, 1500., 5000.)};
      for (auto const& [S0, th, dS, mu] : points) {
         const double S = 2.5*S0;
         const double T = mandelstam_t(S, th, m2);
         const double B = alpha_o_2pi*m.matrixTree_udbar_suLsdLdagger(alphas, S, T, 0);
         EXPECT_NEAR((m.matrixVirt_udbar_suLsdLdagger(alphas, S, T, 0., 0, -1, mu)
                      + m.matrixSoft_udbar_suLsdLdaggerg_sp(alphas, S, th, dS, mu))/B + 2.*A1q(dS), 0., 1e-9)
            << "mgl = " << mgl << ", S = " << S;
         EXPECT_NEAR((m.matrixVirt_udbar_suLsdLdagger(alphas, S, T, 0., 0, -2, mu)
                      + m.matrixSoft_udbar_suLsdLdaggerg_dp(alphas, S, th))/B, 0., 1e-9)
            << "mgl = " << mgl << ", S = " << S;
      }
   }
}

} // namespace
