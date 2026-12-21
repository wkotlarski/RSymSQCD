// IR pole cancellation of the MSSM channels with a Born (squark pairs, gluino
// pair), in units of (alpha_s/2pi) Born: V + S = 0 for the double pole and
// V + S + 2 A1 = 0 for the single one (A1: the Harris-Owens collinear terms of
// each massless initial parton), for a gluino lighter and heavier than the squarks.
#include "models/MSSM.hpp"
#include "constants.hpp"

#include "loop_functions.hpp"

#include "gtest/gtest.h"

#include <cmath>
#include <string>
#include <vector>

namespace {

constexpr double alphas {0.1};
const double alpha_o_2pi = alphas/(2.*pi);

double A1g(double dS) { return 2.*CA*std::log(dS) + (11.*CA - 2.*5.)/6.; }
double A1q(double dS) { return CF*(2.*std::log(dS) + 1.5); }

// {S / (2 m)^2, theta, dS, mu}
constexpr double points[][4] {
   {1.6, 1.0, 1e-4, 1000.}, {4.0, 2.3, 1e-3, 1500.}, {1.1, 0.4, 1e-5, 700.}, {9.0, 1.9, 1e-2, 3000.}
};

struct Channel {
   std::string name;
   double (MSSM::*born)(double, double, double, int) const;
   double (MSSM::*virt)(double, double, double, double, int, int, double) const;
   double (MSSM::*dp)(double, double, double) const;
   double (MSSM::*sp)(double, double, double, double, double) const;
   bool gg;      ///< gluons in the initial state, else quarks
   bool gluinos; ///< gluinos in the final state, else squarks
};

const std::vector<Channel> channels {
   {"uubar_suLsuLdagger", &MSSM::matrixTree_uubar_suLsuLdagger, &MSSM::matrixVirt_uubar_suLsuLdagger,
    &MSSM::matrixSoft_uubar_suLsuLdaggerg_dp, &MSSM::matrixSoft_uubar_suLsuLdaggerg_sp, false, false},
   {"uubar_suLsuRdagger", &MSSM::matrixTree_uubar_suLsuRdagger, &MSSM::matrixVirt_uubar_suLsuRdagger,
    &MSSM::matrixSoft_uubar_suLsuRdaggerg_dp, &MSSM::matrixSoft_uubar_suLsuRdaggerg_sp, false, false},
   {"ddbar_suLsuLdagger", &MSSM::matrixTree_ddbar_suLsuLdagger, &MSSM::matrixVirt_ddbar_suLsuLdagger,
    &MSSM::matrixSoft_ddbar_suLsuLdaggerg_dp, &MSSM::matrixSoft_ddbar_suLsuLdaggerg_sp, false, false},
   {"udbar_suLsdLdagger", &MSSM::matrixTree_udbar_suLsdLdagger, &MSSM::matrixVirt_udbar_suLsdLdagger,
    &MSSM::matrixSoft_udbar_suLsdLdaggerg_dp, &MSSM::matrixSoft_udbar_suLsdLdaggerg_sp, false, false},
   {"udbar_suLsdRdagger", &MSSM::matrixTree_udbar_suLsdRdagger, &MSSM::matrixVirt_udbar_suLsdRdagger,
    &MSSM::matrixSoft_udbar_suLsdRdaggerg_dp, &MSSM::matrixSoft_udbar_suLsdRdaggerg_sp, false, false},
   {"gg_suLsuLdagger", &MSSM::matrixTree_gg_suLsuLdagger, &MSSM::matrixVirt_gg_suLsuLdagger,
    &MSSM::matrixSoft_gg_suLsuLdaggerg_dp, &MSSM::matrixSoft_gg_suLsuLdaggerg_sp, true, false},
   {"uu_suLsuL", &MSSM::matrixTree_uu_suLsuL, &MSSM::matrixVirt_uu_suLsuL, &MSSM::matrixSoft_uu_suLsuLg_dp,
    &MSSM::matrixSoft_uu_suLsuLg_sp, false, false},
   {"uu_suLsuR", &MSSM::matrixTree_uu_suLsuR, &MSSM::matrixVirt_uu_suLsuR, &MSSM::matrixSoft_uu_suLsuRg_dp,
    &MSSM::matrixSoft_uu_suLsuRg_sp, false, false},
   {"ud_suLsdL", &MSSM::matrixTree_ud_suLsdL, &MSSM::matrixVirt_ud_suLsdL, &MSSM::matrixSoft_ud_suLsdLg_dp,
    &MSSM::matrixSoft_ud_suLsdLg_sp, false, false},
   {"ud_suLsdR", &MSSM::matrixTree_ud_suLsdR, &MSSM::matrixVirt_ud_suLsdR, &MSSM::matrixSoft_ud_suLsdRg_dp,
    &MSSM::matrixSoft_ud_suLsdRg_sp, false, false},
   {"uubar_glgl", &MSSM::matrixTree_uubar_glgl, &MSSM::matrixVirt_uubar_glgl, &MSSM::matrixSoft_uubar_glglg_dp,
    &MSSM::matrixSoft_uubar_glglg_sp, false, true},
   {"gg_glgl", &MSSM::matrixTree_gg_glgl, &MSSM::matrixVirt_gg_glgl, &MSSM::matrixSoft_gg_glglg_dp,
    &MSSM::matrixSoft_gg_glglg_sp, true, true},
};

MSSMParameters make_parameters(double mgl, double msq) {
   MSSMParameters p {};
   p.MassTop = 173.;
   p.MassGlu = mgl;
   p.MassSq = msq;
   p.eta_sign = -1;
   p.WidthGlu = -1.;
   p.WidthSq = -1.;
   return p;
}

TEST(MSSM, PoleCancelation) {
   loop_functions::initialize();
   for (auto const& [mgl, msq] : {std::pair {1000., 1500.}, std::pair {2000., 1500.}}) {
      const MSSM m {make_parameters(mgl, msq)};
      for (auto const& ch : channels) {
         const double mass = ch.gluinos ? mgl : msq;
         const double m2 = mass*mass;
         for (auto const& [x, th, dS, mu] : points) {
            const double S = 4.*m2*x;
            const double T = m2 - 0.5*S*(1. - std::sqrt(1. - 4.*m2/S)*std::cos(th));
            const double B = alpha_o_2pi*(m.*ch.born)(alphas, S, T, 0);
            const double A1 = ch.gg ? A1g(dS) : A1q(dS);
            // the single pole of the virtual with the O(Dminus4) part of the Born
            const double v1 = (m.*ch.virt)(alphas, S, T, 0., 0, -1, mu) - 2.*(m.*ch.virt)(alphas, S, T, 0., 1, -2, mu);
            EXPECT_NEAR((v1 + (m.*ch.sp)(alphas, S, th, dS, mu))/B + 2.*A1, 0., 1e-8)
               << ch.name << ", mgl = " << mgl << ", S = " << S;
            EXPECT_NEAR(((m.*ch.virt)(alphas, S, T, 0., 0, -2, mu) + (m.*ch.dp)(alphas, S, th))/B, 0., 1e-8)
               << ch.name << ", mgl = " << mgl << ", S = " << S;
         }
      }
   }
}

// u g -> suL gluino: unequal final-state masses, one quark and one gluon in the initial state
TEST(MSSM, PoleCancelationSquarkGluino) {
   loop_functions::initialize();
   for (auto const& [mgl, msq] : {std::pair {1000., 1500.}, std::pair {2000., 1500.}, std::pair {300., 2000.}}) {
      const MSSM m {make_parameters(mgl, msq)};
      for (auto const& [x, th, dS, mu] : points) {
         const double rs = (msq + mgl)*std::sqrt(x), S = rs*rs;
         const double e3 = (S + msq*msq - mgl*mgl)/(2.*rs), q = std::sqrt(e3*e3 - msq*msq);
         const double T = msq*msq - rs*(e3 - q*std::cos(th));
         const double B = alpha_o_2pi*m.matrixTree_ug_suLgl(alphas, S, T, 0);
         const double v1 = m.matrixVirt_ug_suLgl(alphas, S, T, 0., 0, -1, mu) - 2.*m.matrixVirt_ug_suLgl(alphas, S, T, 0., 1, -2, mu);
         EXPECT_NEAR((v1 + m.matrixSoft_ug_suLglg_sp(alphas, S, th, dS, mu))/B + A1q(dS) + A1g(dS), 0., 1e-8)
            << "mgl = " << mgl << ", msq = " << msq << ", S = " << S;
         EXPECT_NEAR((m.matrixVirt_ug_suLgl(alphas, S, T, 0., 0, -2, mu) + m.matrixSoft_ug_suLglg_dp(alphas, S, th))/B, 0., 1e-8)
            << "mgl = " << mgl << ", msq = " << msq << ", S = " << S;
      }
   }
}

} // namespace
