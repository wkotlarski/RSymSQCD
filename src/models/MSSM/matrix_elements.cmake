# The generated MSSM matrix elements, each compiled on its own with
# matrix_element.hpp included in front by CMakeLists.txt. Add new ones here.
set(MSSM_MATRIX_ELEMENTS
   # pp -> squark + gluino
   mssm_ug_suLgl_born_matrix.cpp
   mssm_ddbar_suLglubar_hard-DR.cpp
   mssm_ddbar_suLglubar_hard-DRgl.cpp
   mssm_ddbar_suLglubar_hard-DS.cpp
   mssm_ddbar_suLglubar_hard-DSgl.cpp
   mssm_ddbar_suLglubar_hard.cpp
   mssm_gg_suLglubar_hard-DS.cpp
   mssm_gg_suLglubar_hard-DSgl.cpp
   mssm_gg_suLglubar_hard.cpp
   mssm_ud_suLgld_hard-DR.cpp
   mssm_ud_suLgld_hard-DS.cpp
   mssm_ud_suLgld_hard.cpp
   mssm_udbar_suLgldbar_hard-DR.cpp
   mssm_udbar_suLgldbar_hard-DS.cpp
   mssm_udbar_suLgldbar_hard.cpp
   mssm_ug_suLgl_virt_matrix.cpp
   mssm_ug_suLglg_hard.cpp
   mssm_ug_suLglg_soft_dp.cpp
   mssm_ug_suLglg_soft_finite.cpp
   mssm_ug_suLglg_soft_sp.cpp
   mssm_uu_suLglu_hard-DR.cpp
   mssm_uu_suLglu_hard-DS.cpp
   mssm_uu_suLglu_hard.cpp
   mssm_uubar_suLglubar_hard-DR.cpp
   mssm_uubar_suLglubar_hard-DRgl.cpp
   mssm_uubar_suLglubar_hard-DS.cpp
   mssm_uubar_suLglubar_hard-DSgl.cpp
   mssm_uubar_suLglubar_hard.cpp
)
