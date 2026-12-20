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

   double matrixTree_uu_suLsuR(double, double, double) const;
   double sigmaTree_uu_suLsuR(double, double, double = 0.) const;
   double matrixVirt_uu_suLsuR(double, double, double, double, double, int, double) const;
   double matrixSoft_uu_suLsuRg(double, double, double, double, double) const;
   double matrixHard_uu_suLsuRg(double, std::array<std::array<double, 4>, 5> const &) const;

   double matrixTree_uubar_suLsuLdagger(double, double, double) const;
   double sigmaTree_uubar_suLsuLdagger(double, double, double = 0.) const;
   double matrixVirt_uubar_suLsuLdagger(double, double, double, double, double, int, double) const;
   double matrixSoft_uubar_suLsuLdaggerg(double, double, double, double, double) const;
   double matrixHard_uubar_suLsuLdaggerg(double, std::array<std::array<double, 4>, 5> const &) const;

   double matrixTree_ddbar_suLsuLdagger(double, double, double) const;
   double sigmaTree_ddbar_suLsuLdagger(double, double, double = 0.) const;
   double matrixVirt_ddbar_suLsuLdagger(double, double, double, double, double, int, double) const;
   double matrixSoft_ddbar_suLsuLdaggerg(double, double, double, double, double) const;
   double matrixHard_ddbar_suLsuLdaggerg(double, std::array<std::array<double, 4>, 5> const &) const;

   double matrixTree_gg_suLsuLdagger(double, double, double) const;
   double sigmaTree_gg_suLsuLdagger(double, double, double = 0.) const;
   double matrixVirt_gg_suLsuLdagger(double, double, double, double, double, int, double) const;
   // ------------------------------------------------------------------------------------
   //    squark + gluino at NLO: u g -> suL gl (+X); the processes with suR and the
   //    charge-conjugate ones have the same matrix elements. In the hard functions the
   //    squark is p[2], the gluino p[3]; DR/DS for an on-shell squark in s45, DRgl/DSgl
   //    for an on-shell gluino in s35 (no DR for g g).
   // ------------------------------------------------------------------------------------
   double matrixTree_ug_suLgl(double, double, double, int) const;
   double matrixVirt_ug_suLgl(double, double, double, double, int, int, double) const;
   double matrixSoft_ug_suLglg_dp(double, double, double) const;
   double matrixSoft_ug_suLglg_sp(double, double, double, double, double) const;
   double matrixSoft_ug_suLglg_finite(double, double, double, double, double) const;
   double matrixHard_ug_suLglg(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gg_suLglubar(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gg_suLglubar_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gg_suLglubar_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gg_suLglubar_DSgl(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_gg_suLglubar_DSgl_res35(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uubar_suLglubar(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uubar_suLglubar_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uubar_suLglubar_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uubar_suLglubar_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uubar_suLglubar_DRgl(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uubar_suLglubar_DSgl(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uubar_suLglubar_DSgl_res35(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ddbar_suLglubar(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ddbar_suLglubar_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ddbar_suLglubar_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ddbar_suLglubar_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ddbar_suLglubar_DRgl(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ddbar_suLglubar_DSgl(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ddbar_suLglubar_DSgl_res35(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uu_suLglu(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uu_suLglu_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uu_suLglu_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_uu_suLglu_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ud_suLgld(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ud_suLgld_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ud_suLgld_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_ud_suLgld_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_udbar_suLgldbar(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_udbar_suLgldbar_DR(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_udbar_suLgldbar_DS(double, std::array<std::array<double, 4>, 5> const&) const;
   double matrixHard_udbar_suLgldbar_DS_res45(double, std::array<std::array<double, 4>, 5> const&) const;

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
