# The generated MRSSM matrix elements, each compiled on its own with
# matrix_element.hpp included in front by CMakeLists.txt. Add new ones here.
set(MRSSM_MATRIX_ELEMENTS
   # Born
   mrssm_uu_suLsuR_born_matrix.cpp
   mrssm_uubar_suLsuLdagger_born_matrix.cpp
   mrssm_ddbar_suLsuLdagger_born_matrix.cpp
   mrssm_gg_suLsuLdagger_born_matrix.cpp
   mrssm_uubar_glglbar_born_matrix.cpp
   mrssm_gg_glglbar_born_matrix.cpp
   mrssm_ug_suLglbar_born_matrix.cpp

   # pp -> suL suR

   mrssm_uu_suLsuR_virt_matrix.cpp
   mrssm_uu_suLsuRg_soft_dp.cpp
   mrssm_uu_suLsuRg_soft_sp.cpp
   mrssm_uu_suLsuRg_soft_finite.cpp
   mrssm_uu_suLsuRg_hard.cpp
   mrssm_gu_suLsuRubar_hard.cpp
   mrssm_gu_suLsuRubar_hard-DR.cpp
   mrssm_gu_suLsuRubar_hard-DS.cpp

   # pp -> suL suL*
   mrssm_uubar_suLsuLdagger_virt_matrix.cpp
   mrssm_uubar_suLsuLdaggerg_soft_dp.cpp
   mrssm_uubar_suLsuLdaggerg_soft_sp.cpp
   mrssm_uubar_suLsuLdaggerg_soft_finite.cpp
   mrssm_uubar_suLsuLdaggerg_hard.cpp

   mrssm_ddbar_suLsuLdagger_virt_matrix.cpp
   mrssm_ddbar_suLsuLdaggerg_soft_dp.cpp
   mrssm_ddbar_suLsuLdaggerg_soft_sp.cpp
   mrssm_ddbar_suLsuLdaggerg_soft_finite.cpp
   mrssm_ddbar_suLsuLdaggerg_hard.cpp

   mrssm_gg_suLsuLdagger_virt_matrix.cpp
   mrssm_gg_suLsuLdaggerg_soft_dp.cpp
   mrssm_gg_suLsuLdaggerg_soft_sp.cpp
   mrssm_gg_suLsuLdaggerg_soft_finite.cpp
   mrssm_gg_suLsuLdaggerg_hard.cpp

   mrssm_gu_suLsuLdaggeru_hard.cpp
   mrssm_gu_suLsuLdaggeru_hard-DS.cpp
   mrssm_gu_suLsuLdaggeru_hard-DR.cpp

   mrssm_gubar_suLsuLdaggerubar_hard.cpp
   mrssm_gubar_suLsuLdaggerubar_hard-DR.cpp
   mrssm_gubar_suLsuLdaggerubar_hard-DS.cpp

   mrssm_gd_suLsuLdaggerd_hard.cpp

   mrssm_gdbar_suLsuLdaggerdbar_hard.cpp

   # pp -> gl glbar (Dirac gluino)
   mrssm_uubar_glglbar_virt_matrix.cpp
   mrssm_uubar_glglbarg_soft_dp.cpp
   mrssm_uubar_glglbarg_soft_sp.cpp
   mrssm_uubar_glglbarg_soft_finite.cpp
   mrssm_uubar_glglbarg_hard.cpp
   mrssm_gg_glglbar_virt_matrix.cpp
   mrssm_gg_glglbarg_soft_dp.cpp
   mrssm_gg_glglbarg_soft_sp.cpp
   mrssm_gg_glglbarg_soft_finite.cpp
   mrssm_gg_glglbarg_hard.cpp
   mrssm_gu_glglbaru_hard.cpp
   mrssm_gu_glglbaru_hard-DR.cpp
   mrssm_gu_glglbaru_hard-DS.cpp

   # squark + gluino at NLO
   mrssm_ug_suLglbar_virt_matrix.cpp
   mrssm_ug_suLglbarg_soft_dp.cpp
   mrssm_ug_suLglbarg_soft_sp.cpp
   mrssm_ug_suLglbarg_soft_finite.cpp
   mrssm_ug_suLglbarg_hard.cpp
   mrssm_ddbar_suLglbarubar_hard.cpp
   mrssm_ddbar_suLglbarubar_hard-DR.cpp
   mrssm_ddbar_suLglbarubar_hard-DRgl.cpp
   mrssm_ddbar_suLglbarubar_hard-DS.cpp
   mrssm_ddbar_suLglbarubar_hard-DSgl.cpp
   mrssm_gg_suLglbarubar_hard.cpp
   mrssm_gg_suLglbarubar_hard-DS.cpp
   mrssm_gg_suLglbarubar_hard-DSgl.cpp
   mrssm_udbar_suLglbardbar_hard.cpp
   mrssm_udbar_suLglbardbar_hard-DR.cpp
   mrssm_udbar_suLglbardbar_hard-DS.cpp
   mrssm_ud_suLglbard_hard.cpp
   mrssm_ud_suLglbard_hard-DR.cpp
   mrssm_ud_suLglbard_hard-DS.cpp
   mrssm_uubar_suLglbarubar_hard.cpp
   mrssm_uubar_suLglbarubar_hard-DR.cpp
   mrssm_uubar_suLglbarubar_hard-DRgl.cpp
   mrssm_uubar_suLglbarubar_hard-DS.cpp
   mrssm_uubar_suLglbarubar_hard-DSgl.cpp
   mrssm_uu_suLglbaru_hard.cpp
   mrssm_uu_suLglbaru_hard-DR.cpp
   mrssm_uu_suLglbaru_hard-DS.cpp

   # pp -> sq sq'* (q != q')
   mrssm_udbar_suLsdLdagger_born_matrix.cpp
   mrssm_udbar_suLsdLdagger_virt_matrix.cpp
   mrssm_udbar_suLsdLdaggerg_soft_dp.cpp
   mrssm_udbar_suLsdLdaggerg_soft_sp.cpp
   mrssm_udbar_suLsdLdaggerg_soft_finite.cpp
   mrssm_udbar_suLsdLdaggerg_hard.cpp
   mrssm_gu_suLsdLdaggerd_hard.cpp
   mrssm_gu_suLsdLdaggerd_hard-DR.cpp
   mrssm_gu_suLsdLdaggerd_hard-DS.cpp

   # pp -> sigmaO sigmaO
   mrssm_uubar_sigmaOsigmaO_born_matrix.cpp
   mrssm_uubar_sigmaOsigmaO_virt_matrix.cpp
   mrssm_uubar_sigmaOsigmaOg_soft_dp.cpp
   mrssm_uubar_sigmaOsigmaOg_soft_sp.cpp
   mrssm_uubar_sigmaOsigmaOg_soft_finite.cpp
   mrssm_uubar_sigmaOsigmaOg_hard.cpp
   mrssm_gg_sigmaOsigmaO_born_matrix.cpp
   mrssm_gg_sigmaOsigmaO_virt_matrix.cpp
   mrssm_gg_sigmaOsigmaOg_soft_dp.cpp
   mrssm_gg_sigmaOsigmaOg_soft_sp.cpp
   mrssm_gg_sigmaOsigmaOg_soft_finite.cpp
   mrssm_gg_sigmaOsigmaOg_hard.cpp
   mrssm_gu_sigmaOsigmaOu_hard.cpp
   mrssm_gubar_sigmaOsigmaOubar_hard.cpp

   # correlated Borns for Catani-Seymour dipoles
   mrssm_ddbar_suLsuLdagger_correlated_born_matrix.cpp
   mrssm_gg_glglbar_correlated_born_matrix.cpp
   mrssm_gg_sigmaOsigmaO_correlated_born_matrix.cpp
   mrssm_gg_suLsuLdagger_correlated_born_matrix.cpp
   mrssm_udbar_suLsdLdagger_correlated_born_matrix.cpp
   mrssm_ug_suLglbar_correlated_born_matrix.cpp
   mrssm_uu_suLsuR_correlated_born_matrix.cpp
   mrssm_uubar_glglbar_correlated_born_matrix.cpp
   mrssm_uubar_sigmaOsigmaO_correlated_born_matrix.cpp
   mrssm_uubar_suLsuLdagger_correlated_born_matrix.cpp
)
