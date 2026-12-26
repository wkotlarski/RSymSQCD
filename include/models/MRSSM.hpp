#ifndef MRSSM_H_
#define MRSSM_H_

#include <array>

struct MRSSMParameters {
   double MassTop;
   double MassGlu;
   double MasssigmaO;
   double MassSq;
   double eta_sign;
   double delta;
   double WidthGlu;
   double WidthSq; ///< squark width, for diagram subtraction in gluino pair production
};

class MRSSM {

public:
   MRSSM() = delete;
   MRSSM(MRSSMParameters const& params);

   // pp -> suL suR
   // ------------------------------------------------------------------------------------

   // Born
   double sigmaTree_uu_suLsuR(double, double, double = 0.) const;
   // matrixCorrelated: {B, B <T1.T2>, B <T1.T3>}; matrixPolarisation: asymmetry
   // of an incoming gluon (correlated_borns.hpp)
   std::array<double, 3> matrixCorrelated_ddbar_suLsuLdagger(double, double,
                                                             double, int) const;
   std::array<double, 3> matrixCorrelated_gg_glglbar(double, double, double,
                                                     int) const;
   double matrixPolarisation_gg_glglbar(double, double, int) const;
   std::array<double, 3> matrixCorrelated_gg_sigmaOsigmaO(double, double,
                                                          double, int) const;
   double matrixPolarisation_gg_sigmaOsigmaO(double, double, int) const;
   std::array<double, 3> matrixCorrelated_gg_suLsuLdagger(double, double,
                                                          double, int) const;
   double matrixPolarisation_gg_suLsuLdagger(double, double, int) const;
   std::array<double, 3> matrixCorrelated_udbar_suLsdLdagger(double, double,
                                                             double, int) const;
   std::array<double, 3> matrixCorrelated_ug_suLglbar(double, double, double,
                                                      int) const;
   double matrixPolarisation_ug_suLglbar(double, double, int) const;
   std::array<double, 3> matrixCorrelated_uu_suLsuR(double, double, double,
                                                    int) const;
   std::array<double, 3> matrixCorrelated_uubar_glglbar(double, double, double,
                                                        int) const;
   std::array<double, 3> matrixCorrelated_uubar_sigmaOsigmaO(double, double,
                                                             double, int) const;
   std::array<double, 3> matrixCorrelated_uubar_suLsuLdagger(double, double,
                                                             double, int) const;

   double matrixTree_uu_suLsuR(double, double, double, int) const;

   // virtual
   double matrixVirt_uu_suLsuR(double, double, double, double, int, int, double) const;

   // soft
   double matrixSoft_uu_suLsuRg_dp(double, double, double) const;
   double matrixSoft_uu_suLsuRg_sp(double, double, double, double, double) const;
   double matrixSoft_uu_suLsuRg_finite(double, double, double, double, double) const;

   // hard
   double matrixHard_uu_suLsuRg(
      double, std::array<std::array<double, 4>, 5> const &) const;
   double matrixHard_gu_suLsuRubar(
      double, std::array<std::array<double, 4>, 5> const &) const;
   double matrixHard_gu_suLsuRubar_DR(
      double, std::array<std::array<double, 4>, 5> const &) const;
   // diagram subtraction: |M|^2 with the gluino width, and the numerators of
   // the subtraction terms of the resonances in s_35 and s_45
   double matrixHard_gu_suLsuRubar_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuRubar_DS_res35(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuRubar_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   // double matrixHard_gu_suLsuRubar_DR_wEtaDep(double, std::array<std::array<double, 4>, 5> const&) const;

   // pp > suL suL*
   // ------------------------------------------------------------------------------------
   double matrixVirt_uubar_suLsuLdagger(double, double, double, double, int, int, double) const;
   double matrixVirt_ddbar_suLsuLdagger(double, double, double, double, int, int, double) const;
   double matrixVirt_gg_suLsuLdagger(double, double, double, double, int, int, double) const;
   double matrixTree_ddbar_suLsuLdagger(double, double, double, int) const;
   double matrixTree_uubar_suLsuLdagger(double, double, double, int) const;
   double matrixTree_udbar_suLsdLdagger(double, double, double, int) const;
   double matrixTree_gg_suLsuLdagger(double, double, double, int) const;

   double sigmaTree_uubar_suLsuLdagger(double, double, double = 0.) const;
   double sigmaTree_ddbar_suLsuLdagger(double, double, double = 0.) const;
   double sigmaTree_gg_suLsuLdagger(double, double, double = 0.) const;
   double matrixSoft_gg_suLsuLdaggerg_dp(double, double, double) const;
   double matrixSoft_gg_suLsuLdaggerg_sp(double, double, double, double, double) const;
   double matrixSoft_gg_suLsuLdaggerg_finite(double, double, double, double, double) const;
   double matrixSoft_ddbar_suLsuLdaggerg_dp(double, double, double) const;
   double matrixSoft_ddbar_suLsuLdaggerg_sp(double, double, double, double, double) const;
   double matrixSoft_ddbar_suLsuLdaggerg_finite(double, double, double, double, double) const;
   double matrixSoft_uubar_suLsuLdaggerg_dp(double, double, double) const;
   double matrixSoft_uubar_suLsuLdaggerg_sp(double, double, double, double, double) const;
   double matrixSoft_uubar_suLsuLdaggerg_finite(double, double, double, double, double) const;
   double matrixHard_gg_suLsuLdaggerg(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uubar_suLsuLdaggerg(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ddbar_suLsuLdaggerg(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gd_suLsuLdaggerd(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuLdaggeru_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   // double matrixHard_gu_suLsuLdaggeru_DR_wEta(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuLdaggeru_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuLdaggeru_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuLdaggeru(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gubar_suLsuLdaggerubar(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gubar_suLsuLdaggerubar_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gubar_suLsuLdaggerubar_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gubar_suLsuLdaggerubar_DS_res35(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gdbar_suLsuLdaggerdbar(double, std::array<std::array<double, 4>, 5> const&) const;

   // pp > sq sq'* (q != q'): u dbar -> suL sdL* (the same for suR sdR*), and
   // g u -> suL sdL* d with an on-shell gluino in s45
   double matrixVirt_udbar_suLsdLdagger(double, double, double, double, int, int, double) const;
   double matrixSoft_udbar_suLsdLdaggerg_dp(double, double, double) const;
   double matrixSoft_udbar_suLsdLdaggerg_sp(double, double, double, double, double) const;
   double matrixSoft_udbar_suLsdLdaggerg_finite(double, double, double, double, double) const;
   double matrixHard_udbar_suLsdLdaggerg(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsdLdaggerd(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsdLdaggerd_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsdLdaggerd_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsdLdaggerd_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;

   // pp -> glglbar
   // ------------------------------------------------------------------------------------
   double matrixTree_uubar_glglbar(double, double, double, int) const;
   double matrixTree_gg_glglbar(double, double, double, int) const;
   double matrixVirt_uubar_glglbar(double, double, double, double, int, int, double) const;
   double matrixVirt_gg_glglbar(double, double, double, double, int, int, double) const;
   double matrixSoft_uubar_glglbarg_dp(double, double, double) const;
   double matrixSoft_uubar_glglbarg_sp(double, double, double, double, double) const;
   double matrixSoft_uubar_glglbarg_finite(double, double, double, double, double) const;
   double matrixSoft_gg_glglbarg_dp(double, double, double) const;
   double matrixSoft_gg_glglbarg_sp(double, double, double, double, double) const;
   double matrixSoft_gg_glglbarg_finite(double, double, double, double, double) const;
   double matrixHard_uubar_glglbarg(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gg_glglbarg(double, std::array<std::array<double, 4>, 5> const&) const;
   // gu -> glglbar u, also used for gubar (the same ME by CP)
   double matrixHard_gu_glglbaru(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_glglbaru_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_glglbaru_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_glglbaru_DS_res35(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_glglbaru_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;

   double matrixTree_ug_suLglbar(double, double, double, int) const;

   // ------------------------------------------------------------------------------------
   //    squark + gluino at NLO: u g -> suL glbar (+X); the processes with suR gl and the
   //    charge-conjugate ones have the same matrix elements. In the hard functions the
   //    squark is p[2], the gluino p[3]; DR/DS for an on-shell squark in s45, DRgl/DSgl
   //    for an on-shell gluino in s35.
   // ------------------------------------------------------------------------------------
   double matrixVirt_ug_suLglbar(double, double, double, double, int, int, double) const;
   double matrixSoft_ug_suLglbarg_dp(double, double, double) const;
   double matrixSoft_ug_suLglbarg_sp(double, double, double, double, double) const;
   double matrixSoft_ug_suLglbarg_finite(double, double, double, double, double) const;
   double matrixHard_ug_suLglbarg(double, std::array<std::array<double, 4>, 5> const&) const;
   // (no DR for gg: FORM fails in its physical polarization sums)
#define MRSSM_SQGL_HARD_DS(proc) \
   double matrixHard_##proc(double, std::array<std::array<double, 4>, 5> const&) const; \
   double matrixHard_##proc##_DS(double, std::array<std::array<double, 4>, 5> const&) const; \
   double matrixHard_##proc##_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
#define MRSSM_SQGL_HARD_DSGL(proc) \
   double matrixHard_##proc##_DSgl(double, std::array<std::array<double, 4>, 5> const&) const; \
   double matrixHard_##proc##_DSgl_res35(double, std::array<std::array<double, 4>, 5> const&) const;
#define MRSSM_SQGL_HARD_DR(proc) \
   double matrixHard_##proc##_DR(double, std::array<std::array<double, 4>, 5> const&) const;
#define MRSSM_SQGL_HARD_DRGL(proc) \
   double matrixHard_##proc##_DRgl(double, std::array<std::array<double, 4>, 5> const&) const;
   MRSSM_SQGL_HARD_DS(gg_suLglbarubar)
   MRSSM_SQGL_HARD_DSGL(gg_suLglbarubar)
   MRSSM_SQGL_HARD_DS(uubar_suLglbarubar)
   MRSSM_SQGL_HARD_DSGL(uubar_suLglbarubar)
   MRSSM_SQGL_HARD_DR(uubar_suLglbarubar)
   MRSSM_SQGL_HARD_DRGL(uubar_suLglbarubar)
   MRSSM_SQGL_HARD_DS(ddbar_suLglbarubar)
   MRSSM_SQGL_HARD_DSGL(ddbar_suLglbarubar)
   MRSSM_SQGL_HARD_DR(ddbar_suLglbarubar)
   MRSSM_SQGL_HARD_DRGL(ddbar_suLglbarubar)
   MRSSM_SQGL_HARD_DS(uu_suLglbaru)
   MRSSM_SQGL_HARD_DR(uu_suLglbaru)
   MRSSM_SQGL_HARD_DS(ud_suLglbard)
   MRSSM_SQGL_HARD_DR(ud_suLglbard)
   MRSSM_SQGL_HARD_DS(udbar_suLglbardbar)
   MRSSM_SQGL_HARD_DR(udbar_suLglbardbar)
#undef MRSSM_SQGL_HARD_DS
#undef MRSSM_SQGL_HARD_DSGL
#undef MRSSM_SQGL_HARD_DR
#undef MRSSM_SQGL_HARD_DRGL

   // pp -> sigmaO sigmaO: the pseudoscalar sgluon (mass m_O); at tree level the
   // same as the simplified model, the virtual has gluino, squark and phi_O loops.
   // The matrix elements contain the factor 1/2 of the identical sgluons.
   // ------------------------------------------------------------------------------------
   double matrixTree_uubar_sigmaOsigmaO(double, double, double, int) const;
   double matrixTree_gg_sigmaOsigmaO(double, double, double, int) const;
   double matrixVirt_uubar_sigmaOsigmaO(double, double, double, double, int, int, double) const;
   double matrixVirt_gg_sigmaOsigmaO(double, double, double, double, int, int, double) const;
   double matrixSoft_uubar_sigmaOsigmaOg_dp(double, double, double) const;
   double matrixSoft_uubar_sigmaOsigmaOg_sp(double, double, double, double, double) const;
   double matrixSoft_uubar_sigmaOsigmaOg_finite(double, double, double, double, double) const;
   double matrixSoft_gg_sigmaOsigmaOg_dp(double, double, double) const;
   double matrixSoft_gg_sigmaOsigmaOg_sp(double, double, double, double, double) const;
   double matrixSoft_gg_sigmaOsigmaOg_finite(double, double, double, double, double) const;
   double matrixHard_uubar_sigmaOsigmaOg(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gg_sigmaOsigmaOg(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_sigmaOsigmaOu(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gubar_sigmaOsigmaOubar(double, std::array<std::array<double, 4>, 5> const&) const;

private:
      // gauge vector for DR ME
      const std::array<double, 4> eta;

      // particle masses
      const double MasssigmaO;
      const double MassphiO;
      const double MassGlu;
      const double MassTop;
      const double MassSq;
      const double WidthGlu;
      const double WidthSq;
};

#endif // MRSSM_H_
