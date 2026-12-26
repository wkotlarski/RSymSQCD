#ifndef MSSM_H_
#define MSSM_H_

#include <array>

struct MSSMParameters {
   double MassTop;
   double MassGlu;
   double MassSq;
   double eta_sign;
   double delta;
   double WidthGlu;
   double WidthSq;
};

class MSSM {

public:
   MSSM() = delete;
   MSSM(MSSMParameters const& params);

   // generated matrix elements (ancillary/generate_MEs/model_declarations.py)
   // matrixCorrelated: {B, B <T1.T2>, B <T1.T3>}; matrixPolarisation: asymmetry
   // of an incoming gluon (correlated_borns.hpp)
   std::array<double, 3> matrixCorrelated_ddbar_suLsuLdagger(double, double,
                                                             double, int) const;
   std::array<double, 3> matrixCorrelated_gg_glgl(double, double, double,
                                                  int) const;
   double matrixPolarisation_gg_glgl(double, double, int) const;
   std::array<double, 3> matrixCorrelated_gg_suLsuLdagger(double, double,
                                                          double, int) const;
   double matrixPolarisation_gg_suLsuLdagger(double, double, int) const;
   std::array<double, 3> matrixCorrelated_ud_suLsdL(double, double, double,
                                                    int) const;
   std::array<double, 3> matrixCorrelated_ud_suLsdR(double, double, double,
                                                    int) const;
   std::array<double, 3> matrixCorrelated_udbar_suLsdLdagger(double, double,
                                                             double, int) const;
   std::array<double, 3> matrixCorrelated_udbar_suLsdRdagger(double, double,
                                                             double, int) const;
   std::array<double, 3> matrixCorrelated_ug_suLgl(double, double, double,
                                                   int) const;
   double matrixPolarisation_ug_suLgl(double, double, int) const;
   std::array<double, 3> matrixCorrelated_uu_suLsuL(double, double, double,
                                                    int) const;
   std::array<double, 3> matrixCorrelated_uu_suLsuR(double, double, double,
                                                    int) const;
   std::array<double, 3> matrixCorrelated_uubar_glgl(double, double, double,
                                                     int) const;
   std::array<double, 3> matrixCorrelated_uubar_suLsuLdagger(double, double,
                                                             double, int) const;
   std::array<double, 3> matrixCorrelated_uubar_suLsuRdagger(double, double,
                                                             double, int) const;

   // matrixTree
   double matrixTree_ddbar_suLsuLdagger(double, double, double, int) const;
   double matrixTree_gg_glgl(double, double, double, int) const;
   double matrixTree_gg_suLsuLdagger(double, double, double, int) const;
   double matrixTree_ud_suLsdL(double, double, double, int) const;
   double matrixTree_ud_suLsdR(double, double, double, int) const;
   double matrixTree_udbar_suLsdLdagger(double, double, double, int) const;
   double matrixTree_udbar_suLsdRdagger(double, double, double, int) const;
   double matrixTree_ug_suLgl(double, double, double, int) const;
   double matrixTree_uu_suLsuL(double, double, double, int) const;
   double matrixTree_uu_suLsuR(double, double, double, int) const;
   double matrixTree_uubar_glgl(double, double, double, int) const;
   double matrixTree_uubar_suLsuLdagger(double, double, double, int) const;
   double matrixTree_uubar_suLsuRdagger(double, double, double, int) const;
   // matrixVirt
   double matrixVirt_ddbar_suLsuLdagger(double, double, double, double, int, int, double) const;
   double matrixVirt_gg_glgl(double, double, double, double, int, int, double) const;
   double matrixVirt_gg_suLsuLdagger(double, double, double, double, int, int, double) const;
   double matrixVirt_ud_suLsdL(double, double, double, double, int, int, double) const;
   double matrixVirt_ud_suLsdR(double, double, double, double, int, int, double) const;
   double matrixVirt_udbar_suLsdLdagger(double, double, double, double, int, int, double) const;
   double matrixVirt_udbar_suLsdRdagger(double, double, double, double, int, int, double) const;
   double matrixVirt_ug_suLgl(double, double, double, double, int, int, double) const;
   double matrixVirt_uu_suLsuL(double, double, double, double, int, int, double) const;
   double matrixVirt_uu_suLsuR(double, double, double, double, int, int, double) const;
   double matrixVirt_uubar_glgl(double, double, double, double, int, int, double) const;
   double matrixVirt_uubar_suLsuLdagger(double, double, double, double, int, int, double) const;
   double matrixVirt_uubar_suLsuRdagger(double, double, double, double, int, int, double) const;
   // matrixSoft
   double matrixSoft_ddbar_suLsuLdaggerg_dp(double, double, double) const;
   double matrixSoft_ddbar_suLsuLdaggerg_finite(double, double, double, double, double) const;
   double matrixSoft_ddbar_suLsuLdaggerg_sp(double, double, double, double, double) const;
   double matrixSoft_gg_glglg_dp(double, double, double) const;
   double matrixSoft_gg_glglg_finite(double, double, double, double, double) const;
   double matrixSoft_gg_glglg_sp(double, double, double, double, double) const;
   double matrixSoft_gg_suLsuLdaggerg_dp(double, double, double) const;
   double matrixSoft_gg_suLsuLdaggerg_finite(double, double, double, double, double) const;
   double matrixSoft_gg_suLsuLdaggerg_sp(double, double, double, double, double) const;
   double matrixSoft_ud_suLsdLg_dp(double, double, double) const;
   double matrixSoft_ud_suLsdLg_finite(double, double, double, double, double) const;
   double matrixSoft_ud_suLsdLg_sp(double, double, double, double, double) const;
   double matrixSoft_ud_suLsdRg_dp(double, double, double) const;
   double matrixSoft_ud_suLsdRg_finite(double, double, double, double, double) const;
   double matrixSoft_ud_suLsdRg_sp(double, double, double, double, double) const;
   double matrixSoft_udbar_suLsdLdaggerg_dp(double, double, double) const;
   double matrixSoft_udbar_suLsdLdaggerg_finite(double, double, double, double, double) const;
   double matrixSoft_udbar_suLsdLdaggerg_sp(double, double, double, double, double) const;
   double matrixSoft_udbar_suLsdRdaggerg_dp(double, double, double) const;
   double matrixSoft_udbar_suLsdRdaggerg_finite(double, double, double, double, double) const;
   double matrixSoft_udbar_suLsdRdaggerg_sp(double, double, double, double, double) const;
   double matrixSoft_ug_suLglg_dp(double, double, double) const;
   double matrixSoft_ug_suLglg_finite(double, double, double, double, double) const;
   double matrixSoft_ug_suLglg_sp(double, double, double, double, double) const;
   double matrixSoft_uu_suLsuLg_dp(double, double, double) const;
   double matrixSoft_uu_suLsuLg_finite(double, double, double, double, double) const;
   double matrixSoft_uu_suLsuLg_sp(double, double, double, double, double) const;
   double matrixSoft_uu_suLsuRg_dp(double, double, double) const;
   double matrixSoft_uu_suLsuRg_finite(double, double, double, double, double) const;
   double matrixSoft_uu_suLsuRg_sp(double, double, double, double, double) const;
   double matrixSoft_uubar_glglg_dp(double, double, double) const;
   double matrixSoft_uubar_glglg_finite(double, double, double, double, double) const;
   double matrixSoft_uubar_glglg_sp(double, double, double, double, double) const;
   double matrixSoft_uubar_suLsuLdaggerg_dp(double, double, double) const;
   double matrixSoft_uubar_suLsuLdaggerg_finite(double, double, double, double, double) const;
   double matrixSoft_uubar_suLsuLdaggerg_sp(double, double, double, double, double) const;
   double matrixSoft_uubar_suLsuRdaggerg_dp(double, double, double) const;
   double matrixSoft_uubar_suLsuRdaggerg_finite(double, double, double, double, double) const;
   double matrixSoft_uubar_suLsuRdaggerg_sp(double, double, double, double, double) const;
   // matrixHard
   double matrixHard_ddbar_suLglubar(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ddbar_suLglubar_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ddbar_suLglubar_DRgl(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ddbar_suLglubar_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ddbar_suLglubar_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ddbar_suLglubar_DSgl(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ddbar_suLglubar_DSgl_res35(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ddbar_suLsuLdaggerg(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gd_suLsuLdaggerd(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gg_glglg(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gg_suLglubar(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gg_suLglubar_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gg_suLglubar_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gg_suLglubar_DSgl(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gg_suLglubar_DSgl_res35(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gg_suLsuLdaggerg(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_glglu(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_glglu_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_glglu_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_glglu_DS_res35(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_glglu_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsdLdaggerd(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsdLdaggerd_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsdLdaggerd_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsdLdaggerd_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsdLdbar(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsdLdbar_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsdLdbar_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsdLdbar_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsdRdaggerd(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsdRdaggerd_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsdRdaggerd_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsdRdaggerd_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsdRdbar(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsdRdbar_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsdRdbar_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsdRdbar_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuLdaggeru(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuLdaggeru_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuLdaggeru_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuLdaggeru_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuLubar(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuLubar_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuLubar_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuLubar_DS_res35(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuLubar_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuRdaggeru(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuRdaggeru_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuRdaggeru_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuRdaggeru_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuRubar(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuRubar_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuRubar_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuRubar_DS_res35(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gu_suLsuRubar_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gubar_glglubar(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gubar_glglubar_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gubar_glglubar_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gubar_glglubar_DS_res35(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gubar_glglubar_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gubar_suLsuLdaggerubar(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gubar_suLsuLdaggerubar_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gubar_suLsuLdaggerubar_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gubar_suLsuLdaggerubar_DS_res35(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ud_suLgld(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ud_suLgld_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ud_suLgld_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ud_suLgld_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ud_suLsdLg(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ud_suLsdRg(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_udbar_suLgldbar(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_udbar_suLgldbar_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_udbar_suLgldbar_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_udbar_suLgldbar_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_udbar_suLsdLdaggerg(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_udbar_suLsdRdaggerg(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ug_suLglg(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uu_suLglu(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uu_suLglu_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uu_suLglu_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uu_suLglu_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uu_suLsuLg(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uu_suLsuRg(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uubar_glglg(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uubar_suLglubar(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uubar_suLglubar_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uubar_suLglubar_DRgl(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uubar_suLglubar_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uubar_suLglubar_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uubar_suLglubar_DSgl(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uubar_suLglubar_DSgl_res35(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uubar_suLsuLdaggerg(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uubar_suLsuRdaggerg(double, std::array<std::array<double, 4>, 5> const&) const;

private:
      // gauge vector for DR ME
      std::array<double, 4> eta;

      // particle masses
      const double MassGlu;
      const double MassTop;
      const double MassSq;
      const double WidthGlu;
      const double WidthSq;
};
#endif // MSSM_H_
