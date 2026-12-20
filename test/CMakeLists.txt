message(STATUS "Enabling tests")

find_package(GTest REQUIRED)

# allow whitespaces in test names
cmake_policy(SET CMP0110 NEW)

find_program(RUBY_EXECUTABLE NAMES ruby REQUIRED)

# run-card overrides (--set)
# ------------------------------------------------------------------------------------------------------

add_executable(card_overrides card_overrides.cpp ${PROJECT_SOURCE_DIR}/src/card.cpp)
target_include_directories(card_overrides PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(card_overrides GTest::gtest GTest::gtest_main Boost::boost)
add_test("run-card overrides" card_overrides)

# test matrix elements
# ------------------------------------------------------------------------------------------------------

add_executable(MRSSM_tree_matrix_elements MRSSM_tree_matrix_elements.cpp)
target_include_directories(MRSSM_tree_matrix_elements PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(MRSSM_tree_matrix_elements GTest::gtest GTest::gtest_main MRSSM)
add_test("MRSSM tree matrix elements" MRSSM_tree_matrix_elements)

add_executable(MRSSM_virtual_matrix_elements MRSSM_virtual_matrix_elements.cpp)
target_include_directories(MRSSM_virtual_matrix_elements PUBLIC ${PROJECT_SOURCE_DIR}/include ${LIBLOOPTOOLS_INCLUDE_DIR})
target_link_libraries(MRSSM_virtual_matrix_elements GTest::gtest GTest::gtest_main MRSSM ${FORTRAN_LIBS} ${LIBLOOPTOOLS_LIBRARY})
add_test("MRSSM virtual matrix elements" MRSSM_virtual_matrix_elements)

add_executable(MRSSM_soft_matrix_elements MRSSM_soft_matrix_elements.cpp)
target_include_directories(MRSSM_soft_matrix_elements PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(MRSSM_soft_matrix_elements GTest::gtest GTest::gtest_main MRSSM)
add_test("MRSSM soft matrix elements" MRSSM_soft_matrix_elements)

add_executable(MRSSM_hard_matrix_elements MRSSM_hard_matrix_elements.cpp)
target_include_directories(MRSSM_hard_matrix_elements PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(MRSSM_hard_matrix_elements GTest::gtest GTest::gtest_main MRSSM)
add_test("MRSSM hard non-colinear matrix elements" MRSSM_hard_matrix_elements)

add_executable(Sgluons_hard_matrix_elements Sgluons_hard_matrix_elements.cpp)
target_include_directories(Sgluons_hard_matrix_elements PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(Sgluons_hard_matrix_elements GTest::gtest GTest::gtest_main Sgluons)
add_test("Sgluons hard and non-colinear matrix elements" Sgluons_hard_matrix_elements)

add_executable(Sgluons_pole_cancelation Sgluons_pole_cancelation.cpp)
target_include_directories(Sgluons_pole_cancelation PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(Sgluons_pole_cancelation GTest::gtest GTest::gtest_main Sgluons)
add_test("Sgluons pole cancelation" Sgluons_pole_cancelation)

add_executable(MRSSM_sgluon_qqprime_poles MRSSM_sgluon_qqprime_poles.cpp)
target_include_directories(MRSSM_sgluon_qqprime_poles PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(MRSSM_sgluon_qqprime_poles GTest::gtest GTest::gtest_main MRSSM Sgluons)
add_test("MRSSM sgluon pair and qq' squark pair poles" MRSSM_sgluon_qqprime_poles)

add_executable(MRSSM_tree_xsections MRSSM_tree_xsections.cpp)
target_include_directories(MRSSM_tree_xsections PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(MRSSM_tree_xsections GTest::gtest GTest::gtest_main MRSSM)
add_test("MRSSM tree xsections" MRSSM_tree_xsections)

# test LO cross sections
# ------------------------------------------------------------------------------------------------------

list(
   APPEND LO_RUN_CARDS
   pp_sqLsqR/pp_sqLsqR_BMP1_LO pp_sqLsqR/pp_sqLsqR_BMP2_LO pp_sqLsqR/pp_sqLsqR_BMP3_LO
   pp_sqLsqR+cc/pp_sqLsqR+cc_BMP1_LO pp_sqLsqR+cc/pp_sqLsqR+cc_BMP2_LO pp_sqLsqR+cc/pp_sqLsqR+cc_BMP3_LO
   pp_sqsqdagger/pp_sqsqdagger_BMP1_LO pp_sqsqdagger/pp_sqsqdagger_BMP2_LO pp_sqsqdagger/pp_sqsqdagger_BMP3_LO
   pp_glglbar/pp_glglbar_BMP1_LO pp_glglbar/pp_glglbar_BMP2_LO pp_glglbar/pp_glglbar_BMP3_LO
   pp_sqgl+cc/pp_sqgl+cc_BMP3_LO
)
# checked against σLO(LO PDF) column from Tab. 3 of 1707.04557 (pp_sqLsqR and pp_sqsqdagger)
# and against Sebastian Liebschner's private code (pp_sqLsqR+cc)
list(
   APPEND LO_RESULTS
   pp_sqLsqR_BMP1_LO pp_sqLsqR_BMP2_LO pp_sqLsqR_BMP3_LO
   pp_sqLsqR+cc_BMP1_LO pp_sqLsqR+cc_BMP2_LO pp_sqLsqR+cc_BMP3_LO
   pp_sqsqdagger_BMP1_LO pp_sqsqdagger_BMP2_LO pp_sqsqdagger_BMP3_LO
   pp_glglbar_BMP1_LO pp_glglbar_BMP2_LO pp_glglbar_BMP3_LO
   pp_sqgl+cc_BMP3_LO
)
foreach(el IN ZIP_LISTS LO_RUN_CARDS LO_RESULTS)
add_test(
   NAME
      "LO cross-section for ${el_0}"
   COMMAND
      ${RUBY_EXECUTABLE} ${CMAKE_SOURCE_DIR}/test/compare_json_outputs.rb
         $<TARGET_FILE:RSymSQCD> ${CMAKE_SOURCE_DIR}/run_cards/MRSSM/${el_0}.ini ${CMAKE_SOURCE_DIR}/test/ref_outputs/LO/${el_1}.json
)
endforeach()

# test NLO cross sections
# ------------------------------------------------------------------------------------------------------

# we test 16 cross-sections
# 3 BMPs x 5 processes ([suLsuR, suLsuLdagger, sqLsqR, sqLsqR+cc, sqsqdagger])
#    + suLsuR for BMP1 with alternative scale choice (muR != muF)
list(
   APPEND NLO_RUN_CARDS
   # pp -> suL suR
   pp_suLsuR/pp_suLsuR_BMP1 pp_suLsuR/pp_suLsuR_BMP2_DR pp_suLsuR/pp_suLsuR_BMP3_DR
   # pp -> suL suR with mu_r != mu_F
   pp_suLsuR/pp_suLsuR_BMP1-scale_variation
   # pp -> suL suL*
   pp_suLsuLdagger/pp_suLsuLdagger_BMP1 pp_suLsuLdagger/pp_suLsuLdagger_BMP2_DR pp_suLsuLdagger/pp_suLsuLdagger_BMP3_DR
   # pp -> sqL sqR
   pp_sqLsqR/pp_sqLsqR_BMP1 pp_sqLsqR/pp_sqLsqR_BMP2_DR pp_sqLsqR/pp_sqLsqR_BMP3_DR
   # pp -> sqL sqR + sqL* sqR*
   pp_sqLsqR+cc/pp_sqLsqR+cc_BMP1 pp_sqLsqR+cc/pp_sqLsqR+cc_BMP2_DR pp_sqLsqR+cc/pp_sqLsqR+cc_BMP3_DR
   # pp -> sqL sq'L* + sqR sq'R*
   pp_sqsqdagger/pp_sqsqdagger_BMP1 pp_sqsqdagger/pp_sqsqdagger_BMP2_DR pp_sqsqdagger/pp_sqsqdagger_BMP3_DR
)
list(
   APPEND NLO_RESULTS
   # pp -> suL suR
   pp_suLsuR_BMP1 pp_suLsuR_BMP2_DR pp_suLsuR_BMP3_DR
   # pp -> suL suR with mu_r != mu_F
   pp_suLsuR_BMP1-scale_variation
   # pp -> suL suL*
   pp_suLsuLdagger_BMP1 pp_suLsuLdagger_BMP2_DR pp_suLsuLdagger_BMP3_DR
   # pp -> sqL sqR
   pp_sqLsqR_BMP1 pp_sqLsqR_BMP2_DR pp_sqLsqR_BMP3_DR
   # pp -> sqL sqR + sqL* sqR*
   pp_sqLsqR+cc_BMP1 pp_sqLsqR+cc_BMP2_DR pp_sqLsqR+cc_BMP3_DR
   # pp -> sqL sq'L* + sqR sq'R*
   pp_sqsqdagger_BMP1 pp_sqsqdagger_BMP2_DR pp_sqsqdagger_BMP3_DR
)
foreach(el IN ZIP_LISTS NLO_RUN_CARDS NLO_RESULTS)
add_test(
   NAME
      "NLO cross-section for ${el_0}"
      COMMAND
         ${RUBY_EXECUTABLE} ${CMAKE_SOURCE_DIR}/test/compare_json_outputs.rb
            $<TARGET_FILE:RSymSQCD> ${CMAKE_SOURCE_DIR}/run_cards/MRSSM/${el_0}.ini ${CMAKE_SOURCE_DIR}/test/ref_outputs/NLO/${el_1}.json
)
endforeach()

# sgluon pair production in the simplified model against arXiv:1611.06622
# (13 TeV, MMHT2014, mu_R = mu_F = m_O): LO from Tab. 7.1 (MadGraph5_aMC@NLO). The NLO
# of Tab. 7.2 is about 3 permille too low: MadGraph5_aMC@NLO (2.9.27, fks_Sij.f) applies the
# g -> gg energy damping h_damp also when j_fks is a massive colour octet, which removes part
# of the hard real emission. The NLO references are MadGraph5_aMC@NLO 2.9.27 with that fixed
# (h_damp only for massless j_fks), +-0.3 permille.
# ------------------------------------------------------------------------------------------------------

foreach(el IN ITEMS "1000_LO;36.2" "1500_LO;1.208" "2000_LO;0.05868"
                    "1000_NLO;51.00" "1500_NLO;1.732" "2000_NLO;0.08845")
   list(GET el 0 card)
   list(GET el 1 ref)
   add_test(
      NAME
         "sgluon pair cross-section for m_O, order = ${card}"
      COMMAND
         ${RUBY_EXECUTABLE} ${CMAKE_SOURCE_DIR}/test/compare_total_xsection.rb
            $<TARGET_FILE:RSymSQCD> ${CMAKE_SOURCE_DIR}/run_cards/Sgluons/pp_OO/pp_OO_${card}.ini ${ref} 2e-3
   )
endforeach()
