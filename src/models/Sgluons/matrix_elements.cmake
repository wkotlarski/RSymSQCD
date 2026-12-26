# The generated matrix elements of the sgluon simplified model, each compiled on
# its own with matrix_element.hpp included in front by CMakeLists.txt. Add new
# ones here.
set(Sgluons_MATRIX_ELEMENTS
   # q qbar -> O O
   sgluons_uubar_OO_born_matrix.cpp
   sgluons_uubar_OO_virt_matrix.cpp
   sgluons_uubar_OOg_soft_dp.cpp
   sgluons_uubar_OOg_soft_sp.cpp
   sgluons_uubar_OOg_soft_finite.cpp
   sgluons_uubar_OOg_hard.cpp

   # g g -> O O
   sgluons_gg_OO_born_matrix.cpp
   sgluons_gg_OO_virt_matrix.cpp
   sgluons_gg_OOg_soft_dp.cpp
   sgluons_gg_OOg_soft_sp.cpp
   sgluons_gg_OOg_soft_finite.cpp
   sgluons_gg_OOg_hard.cpp

   # g q -> O O q
   sgluons_gu_OOu_hard.cpp
   sgluons_gubar_OOubar_hard.cpp

   # correlated Borns for Catani-Seymour dipoles
   sgluons_gg_OO_correlated_born_matrix.cpp
   sgluons_uubar_OO_correlated_born_matrix.cpp
)
