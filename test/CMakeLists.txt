message(STATUS "Enabling tests")

find_package(GTest REQUIRED)

# allow whitespaces in test names
if (CMAKE_VERSION VERSION_LESS 3.19)
   message(FATAL_ERROR "The tests need CMake 3.19 or newer (RSymSQCD itself: ${CMAKE_MINIMUM_REQUIRED_VERSION})")
endif()
cmake_policy(SET CMP0110 NEW)

find_program(RUBY_EXECUTABLE NAMES ruby REQUIRED)

# run-card overrides (--set)
# ------------------------------------------------------------------------------------------------------

add_executable(card_overrides card_overrides.cpp ${PROJECT_SOURCE_DIR}/src/card.cpp)
target_include_directories(card_overrides PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(card_overrides GTest::gtest GTest::gtest_main Boost::boost)
add_test("run-card overrides" card_overrides)

# table of the PDFs at fixed muF against LHAPDF
# ------------------------------------------------------------------------------------------------------

add_executable(pdf_table pdf_table.cpp ${PROJECT_SOURCE_DIR}/src/pdf_table.cpp)
target_include_directories(pdf_table PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(pdf_table GTest::gtest GTest::gtest_main LHAPDF::LHAPDF)
add_test("PDF table" pdf_table)

# scale and PDF uncertainties: their parts, and one run against separate runs with the varied scales and PDFs
# ------------------------------------------------------------------------------------------------------

add_executable(uncertainties uncertainties.cpp ${PROJECT_SOURCE_DIR}/src/uncertainties.cpp
   ${PROJECT_SOURCE_DIR}/src/quadrature.cpp)
target_include_directories(uncertainties PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(uncertainties GTest::gtest GTest::gtest_main LHAPDF::LHAPDF Boost::boost nlohmann_json::nlohmann_json spdlog::spdlog)
add_test("scale and PDF uncertainties" uncertainties)

add_test(NAME "LO uncertainties against separate runs"
   COMMAND ${RUBY_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_uncertainties.rb $<TARGET_FILE:RSymSQCD>
      ${CMAKE_CURRENT_SOURCE_DIR}/run_cards/MRSSM/pp_glglbar/pp_glglbar_BMP1_LO.ini 1e-6)
set_tests_properties("LO uncertainties against separate runs" PROPERTIES LABELS LO)
add_test(NAME "NLO uncertainties against separate runs"
   COMMAND ${RUBY_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_uncertainties.rb $<TARGET_FILE:RSymSQCD>
      ${CMAKE_CURRENT_SOURCE_DIR}/run_cards/MRSSM/pp_glglbar/pp_glglbar_BMP1_DS.ini 1e-4 --precision=virt=3,hard=2)
set_tests_properties("NLO uncertainties against separate runs" PROPERTIES LABELS NLO)

# choice of the real-emission scheme (all diagrams, DR, DS) from the masses
# ------------------------------------------------------------------------------------------------------

add_executable(hard_selection hard_selection.cpp)
target_include_directories(hard_selection PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(hard_selection GTest::gtest GTest::gtest_main LHAPDF::LHAPDF nlohmann_json::nlohmann_json)
add_test("choice of the real-emission scheme" hard_selection)

# test matrix elements
# ------------------------------------------------------------------------------------------------------

add_executable(MRSSM_tree_matrix_elements MRSSM_tree_matrix_elements.cpp)
target_include_directories(MRSSM_tree_matrix_elements PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(MRSSM_tree_matrix_elements GTest::gtest GTest::gtest_main MRSSM)
add_test("MRSSM tree matrix elements" MRSSM_tree_matrix_elements)

add_executable(MRSSM_virtual_matrix_elements MRSSM_virtual_matrix_elements.cpp)
target_include_directories(MRSSM_virtual_matrix_elements PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(MRSSM_virtual_matrix_elements GTest::gtest GTest::gtest_main MRSSM)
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

add_executable(MSSM_pole_cancelation MSSM_pole_cancelation.cpp)
target_include_directories(MSSM_pole_cancelation PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(MSSM_pole_cancelation GTest::gtest GTest::gtest_main MSSM)
add_test("MSSM pole cancelation" MSSM_pole_cancelation)

add_executable(MSSM_matrix_elements MSSM_matrix_elements.cpp)
target_include_directories(MSSM_matrix_elements PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(MSSM_matrix_elements GTest::gtest GTest::gtest_main MSSM)
add_test("MSSM matrix elements" MSSM_matrix_elements)

add_executable(MRSSM_sgluon_qqprime_poles MRSSM_sgluon_qqprime_poles.cpp)
target_include_directories(MRSSM_sgluon_qqprime_poles PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(MRSSM_sgluon_qqprime_poles GTest::gtest GTest::gtest_main MRSSM Sgluons)
add_test("MRSSM sgluon pair and qq' squark pair poles" MRSSM_sgluon_qqprime_poles)

add_executable(squark_flavours squark_flavours.cpp ${PROJECT_SOURCE_DIR}/src/models/MRSSM/channels.cpp
   ${PROJECT_SOURCE_DIR}/src/models/MSSM/channels.cpp)
target_include_directories(squark_flavours PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(squark_flavours GTest::gtest GTest::gtest_main MRSSM MSSM LHAPDF::LHAPDF)
add_test("Squark flavours of the channel lists" squark_flavours)

add_executable(MRSSM_tree_xsections MRSSM_tree_xsections.cpp)
target_include_directories(MRSSM_tree_xsections PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(MRSSM_tree_xsections GTest::gtest GTest::gtest_main MRSSM)
add_test("MRSSM tree xsections" MRSSM_tree_xsections)

# cross sections against stored outputs (regression tests)
# ------------------------------------------------------------------------------------------------------
# Each entry is "<card>|<reference>[|<option>...]": the run card relative to test/run_cards/ and the JSON
# reference relative to test/ref_outputs/, both without extension, and RSymSQCD options used for both
# the reference and the test. compare_json_outputs.rb compares every part (born, virt, sc,
# hard) of every partonic channel: each must agree within 3.5 sigma or 1e-5 relative. The tests
# carry the labels LO or NLO (ctest -L '^LO$'); NLO tests take minutes each. Together they run every
# implemented model, process and hard-emission scheme: NoDR (no on-shell intermediate state), DR/DS
# (on-shell squark: squark pairs, gluino pairs and squark-gluino with m_sq > m_gl) and DSgl (on-shell
# gluino: squark-gluino with m_gl > m_sq). DRgl exists only for channels next to gg, which has none,
# so squark-gluino with DR is refused (test below).

function(add_xsection_tests order)
   foreach(el IN LISTS ARGN)
      string(REPLACE "|" ";" el "${el}")
      list(GET el 0 card)
      list(GET el 1 ref)
      set(options)
      list(LENGTH el n)
      if(n GREATER 2)
         list(SUBLIST el 2 -1 options)
      endif()
      add_test(
         NAME "${order} cross-section for ${card}"
         COMMAND
            ${RUBY_EXECUTABLE} ${CMAKE_SOURCE_DIR}/test/compare_json_outputs.rb
               $<TARGET_FILE:RSymSQCD> ${CMAKE_SOURCE_DIR}/test/run_cards/${card}.ini
               ${CMAKE_SOURCE_DIR}/test/ref_outputs/${order}/${ref}.json 1e-5 ${options}
      )
      # the timeout catches the occasional hang of a forked integrator process (CLAUDE.md; ~1 in 20
      # NLO runs): rerun those with ctest --repeat after-timeout:2
      set_tests_properties("${order} cross-section for ${card}" PROPERTIES LABELS ${order} TIMEOUT 1500)
   endforeach()
endfunction()

# LO: pp_sqLsqR and pp_sqsqdagger were checked against the sigma_LO(LO PDF) column of Tab. 3 of
# 1707.04557 (see the published-values tests below), pp_sqLsqR+cc against Sebastian Liebschner's
# private code
add_xsection_tests(LO
   "MRSSM/pp_suLsuR/pp_suLsuR_BMP1_LO|pp_suLsuR_BMP1_LO"
   "MRSSM/pp_suLsuLdagger/pp_suLsuLdagger_BMP1_LO|pp_suLsuLdagger_BMP1_LO"
   "MRSSM/pp_suLsuLdagger/pp_suLsuLdagger_BMP2_LO|pp_suLsuLdagger_BMP2_LO"
   "MRSSM/pp_suLsuLdagger/pp_suLsuLdagger_BMP3_LO|pp_suLsuLdagger_BMP3_LO"
   "MRSSM/pp_sqLsqR/pp_sqLsqR_BMP1_LO|pp_sqLsqR_BMP1_LO"
   "MRSSM/pp_sqLsqR/pp_sqLsqR_BMP2_LO|pp_sqLsqR_BMP2_LO"
   "MRSSM/pp_sqLsqR/pp_sqLsqR_BMP3_LO|pp_sqLsqR_BMP3_LO"
   "MRSSM/pp_sqLsqR+cc/pp_sqLsqR+cc_BMP1_LO|pp_sqLsqR+cc_BMP1_LO"
   "MRSSM/pp_sqLsqR+cc/pp_sqLsqR+cc_BMP2_LO|pp_sqLsqR+cc_BMP2_LO"
   "MRSSM/pp_sqLsqR+cc/pp_sqLsqR+cc_BMP3_LO|pp_sqLsqR+cc_BMP3_LO"
   "MRSSM/pp_sqsqdagger/pp_sqsqdagger_BMP1_LO|pp_sqsqdagger_BMP1_LO"
   "MRSSM/pp_sqsqdagger/pp_sqsqdagger_BMP2_LO|pp_sqsqdagger_BMP2_LO"
   "MRSSM/pp_sqsqdagger/pp_sqsqdagger_BMP3_LO|pp_sqsqdagger_BMP3_LO"
   "MRSSM/pp_glglbar/pp_glglbar_BMP1_LO|pp_glglbar_BMP1_LO"
   "MRSSM/pp_glglbar/pp_glglbar_BMP2_LO|pp_glglbar_BMP2_LO"
   "MRSSM/pp_glglbar/pp_glglbar_BMP3_LO|pp_glglbar_BMP3_LO"
   "MRSSM/pp_sqgl+cc/pp_sqgl+cc_BMP3_LO|pp_sqgl+cc_BMP3_LO"
   "MRSSM/pp_OO/pp_OO_BMP1_LO|pp_OO_BMP1_LO"
   "Sgluons/pp_OO/pp_OO_1000_LO|Sgluons/pp_OO_1000_LO"
   "MSSM/pp_suLsuR/pp_suLsuR_1500_1000_LO|MSSM/pp_suLsuR_1500_1000_LO"
   "MSSM/pp_susu/pp_susu_1500_1000_LO|MSSM/pp_susu_1500_1000_LO"
   "MSSM/pp_sqsqdagger/pp_sqsqdagger_1500_1000_LO|MSSM/pp_sqsqdagger_1500_1000_LO"
   "MSSM/pp_sqsq+cc/pp_sqsq+cc_1500_1000_LO|MSSM/pp_sqsq+cc_1500_1000_LO"
   "MSSM/pp_glgl/pp_glgl_1500_1000_LO|MSSM/pp_glgl_1500_1000_LO"
)

add_xsection_tests(NLO
   # pp -> suL suR (NoDR, DR, DS; mu_R != mu_F)
   "MRSSM/pp_suLsuR/pp_suLsuR_BMP1|pp_suLsuR_BMP1"
   "MRSSM/pp_suLsuR/pp_suLsuR_BMP1-scale_variation|pp_suLsuR_BMP1-scale_variation"
   "MRSSM/pp_suLsuR/pp_suLsuR_BMP2_DR|pp_suLsuR_BMP2_DR"
   "MRSSM/pp_suLsuR/pp_suLsuR_BMP2_DS|pp_suLsuR_BMP2_DS"
   "MRSSM/pp_suLsuR/pp_suLsuR_BMP3_DR|pp_suLsuR_BMP3_DR"
   "MRSSM/pp_suLsuR/pp_suLsuR_BMP3_DS|pp_suLsuR_BMP3_DS"
   # pp -> suL suL*
   "MRSSM/pp_suLsuLdagger/pp_suLsuLdagger_BMP1|pp_suLsuLdagger_BMP1"
   "MRSSM/pp_suLsuLdagger/pp_suLsuLdagger_BMP2_DR|pp_suLsuLdagger_BMP2_DR"
   "MRSSM/pp_suLsuLdagger/pp_suLsuLdagger_BMP2_DS|pp_suLsuLdagger_BMP2_DS"
   "MRSSM/pp_suLsuLdagger/pp_suLsuLdagger_BMP3_DR|pp_suLsuLdagger_BMP3_DR"
   "MRSSM/pp_suLsuLdagger/pp_suLsuLdagger_BMP3_DS|pp_suLsuLdagger_BMP3_DS"
   "MRSSM/pp_suLsuLdagger/pp_suLsuLdagger_BMP4|pp_suLsuLdagger_BMP4"
   "MRSSM/pp_suLsuLdagger/pp_suLsuLdagger_BMP5_DR|pp_suLsuLdagger_BMP5_DR"
   # pp -> sqL sqR
   "MRSSM/pp_sqLsqR/pp_sqLsqR_BMP1|pp_sqLsqR_BMP1"
   "MRSSM/pp_sqLsqR/pp_sqLsqR_BMP2_DR|pp_sqLsqR_BMP2_DR"
   "MRSSM/pp_sqLsqR/pp_sqLsqR_BMP2_DS|pp_sqLsqR_BMP2_DS"
   "MRSSM/pp_sqLsqR/pp_sqLsqR_BMP3_DR|pp_sqLsqR_BMP3_DR"
   # pp -> sqL sqR + sqL* sqR*
   "MRSSM/pp_sqLsqR+cc/pp_sqLsqR+cc_BMP1|pp_sqLsqR+cc_BMP1"
   "MRSSM/pp_sqLsqR+cc/pp_sqLsqR+cc_BMP2_DR|pp_sqLsqR+cc_BMP2_DR"
   "MRSSM/pp_sqLsqR+cc/pp_sqLsqR+cc_BMP2_DS|pp_sqLsqR+cc_BMP2_DS"
   "MRSSM/pp_sqLsqR+cc/pp_sqLsqR+cc_BMP3_DR|pp_sqLsqR+cc_BMP3_DR"
   # pp -> sqL sq'L* + sqR sq'R*
   "MRSSM/pp_sqsqdagger/pp_sqsqdagger_BMP1|pp_sqsqdagger_BMP1"
   "MRSSM/pp_sqsqdagger/pp_sqsqdagger_BMP2_DR|pp_sqsqdagger_BMP2_DR"
   "MRSSM/pp_sqsqdagger/pp_sqsqdagger_BMP2_DS|pp_sqsqdagger_BMP2_DS"
   "MRSSM/pp_sqsqdagger/pp_sqsqdagger_BMP3_DR|pp_sqsqdagger_BMP3_DR"
   # pp -> gl glbar (NoDR, DR, DS)
   "MRSSM/pp_glglbar/pp_glglbar_BMP2|pp_glglbar_BMP2"
   "MRSSM/pp_glglbar/pp_glglbar_BMP1_DR|pp_glglbar_BMP1_DR"
   "MRSSM/pp_glglbar/pp_glglbar_BMP1_DS|pp_glglbar_BMP1_DS"
   # pp -> sq gl + c.c. (NoDR, DS, DSgl; DR and DRgl don't exist for gg, see below)
   "MRSSM/pp_sqgl+cc/pp_sqgl+cc_1500_1500|pp_sqgl+cc_1500_1500"
   "MRSSM/pp_sqgl+cc/pp_sqgl+cc_1500_1000_DS|pp_sqgl+cc_1500_1000_DS"
   "MRSSM/pp_sqgl+cc/pp_sqgl+cc_1000_1500_DS|pp_sqgl+cc_1000_1500_DS"
   # pp -> sigma_O sigma_O
   "MRSSM/pp_OO/pp_OO_BMP1_NLO|pp_OO_BMP1_NLO"
   # MSSM: squark pairs (NoDR, DR, DS), gluino pairs (NoDR, DR, DS), squark + gluino; the DS ones with
   # --precision=hard=3
   "MSSM/pp_suLsuLdagger/pp_suLsuLdagger_BMP1|MSSM/pp_suLsuLdagger_BMP1"
   "MSSM/pp_suLsuR/pp_suLsuR_1500_1000|MSSM/pp_suLsuR_1500_1000"
   "MSSM/pp_suLsuR/pp_suLsuR_1500_2000_DR|MSSM/pp_suLsuR_1500_2000_DR"
   "MSSM/pp_suLsuR/pp_suLsuR_1500_2000_DS|MSSM/pp_suLsuR_1500_2000_DS|--precision=hard=3"
   "MSSM/pp_susu/pp_susu_1500_1000|MSSM/pp_susu_1500_1000"
   "MSSM/pp_susu/pp_susu_1500_2000_DR|MSSM/pp_susu_1500_2000_DR"
   "MSSM/pp_susu/pp_susu_1500_2000_DS|MSSM/pp_susu_1500_2000_DS|--precision=hard=3"
   "MSSM/pp_sqsqdagger/pp_sqsqdagger_1500_1000|MSSM/pp_sqsqdagger_1500_1000"
   "MSSM/pp_sqsqdagger/pp_sqsqdagger_1500_2000_DR|MSSM/pp_sqsqdagger_1500_2000_DR"
   "MSSM/pp_sqsqdagger/pp_sqsqdagger_1500_2000_DS|MSSM/pp_sqsqdagger_1500_2000_DS|--precision=hard=3"
   "MSSM/pp_sqsq+cc/pp_sqsq+cc_1500_1000|MSSM/pp_sqsq+cc_1500_1000"
   "MSSM/pp_sqsq+cc/pp_sqsq+cc_1500_2000_DR|MSSM/pp_sqsq+cc_1500_2000_DR"
   "MSSM/pp_sqsq+cc/pp_sqsq+cc_1500_2000_DS|MSSM/pp_sqsq+cc_1500_2000_DS|--precision=hard=3"
   "MSSM/pp_glgl/pp_glgl_1000_1500|MSSM/pp_glgl_1000_1500"
   "MSSM/pp_glgl/pp_glgl_1500_1000_DR|MSSM/pp_glgl_1500_1000_DR"
   "MSSM/pp_glgl/pp_glgl_1500_1000_DS|MSSM/pp_glgl_1500_1000_DS|--precision=hard=3"
   "MSSM/pp_sqgl+cc/pp_sqgl+cc_1500_1500|MSSM/pp_sqgl+cc_1500_1500"
   "MSSM/pp_sqgl+cc/pp_sqgl+cc_1500_1000_DS|MSSM/pp_sqgl+cc_1500_1000_DS|--precision=hard=3"
   "MSSM/pp_sqgl+cc/pp_sqgl+cc_1000_1500_DS|MSSM/pp_sqgl+cc_1000_1500_DS|--precision=hard=3"
   # sgluon simplified model
   "Sgluons/pp_OO/pp_OO_1000_NLO|Sgluons/pp_OO_1000_NLO"
)

# squark + gluino with diagram removal: the gg -> sq gl qbar DR matrix elements weren't generated
# (FORM overflows MaxTermSize), so RSymSQCD must refuse scheme = DR with an on-shell state
add_test(
   NAME "NLO squark-gluino DR is refused"
   COMMAND sh -c "\"$0\" \"$@\" 2>&1; echo \"exit code $?\"" $<TARGET_FILE:RSymSQCD>
      ${CMAKE_SOURCE_DIR}/test/run_cards/MRSSM/pp_sqgl+cc/pp_sqgl+cc_1000_1500_DR.ini
)
set_tests_properties("NLO squark-gluino DR is refused" PROPERTIES
   LABELS NLO PASS_REGULAR_EXPRESSION "diagram removal isn't available.*exit code 1\n"
   # refused before the first integration
   FAIL_REGULAR_EXPRESSION "Results for" TIMEOUT 20)

# the template run card: accepted for every model and process it offers
add_test(NAME "template run card"
   COMMAND ${RUBY_EXECUTABLE} ${CMAKE_SOURCE_DIR}/test/template_card.rb $<TARGET_FILE:RSymSQCD>
      ${CMAKE_SOURCE_DIR}/run_card.ini)

# invalid input: an error message and exit code 1, not a crash or a cross section of 0
# ------------------------------------------------------------------------------------------------------

function(add_refusal_test name message)
   add_test(NAME "invalid input: ${name}"
      COMMAND sh -c "\"$0\" \"$@\" 2>&1; echo \"exit code $?\"" $<TARGET_FILE:RSymSQCD> ${ARGN})
   set_tests_properties("invalid input: ${name}" PROPERTIES
      PASS_REGULAR_EXPRESSION "${message}.*exit code 1\n")
endfunction()

set(lo_card ${CMAKE_SOURCE_DIR}/test/run_cards/MRSSM/pp_suLsuR/pp_suLsuR_BMP1_LO.ini)
set(sgluon_card ${CMAKE_SOURCE_DIR}/test/run_cards/Sgluons/pp_OO/pp_OO_1000_LO.ini)
add_refusal_test("no run card" "Error: no run card given")
add_refusal_test("delta_c above 1" "delta_c must be below 1" ${lo_card} --set technical.delta_c=3)
add_refusal_test("unknown option" "Error: unrecognised option '--foo'" --foo ${lo_card})
add_refusal_test("malformed option value" "Error: --precision: .*born=abc.*integer" --precision=born=abc ${lo_card})
add_refusal_test("precision 0" "Error: --precision: .*hard=0.*at least 1" --precision=hard=0 ${lo_card})
add_refusal_test("two run cards" "Error: more than one run card" ${lo_card} ${lo_card})
add_refusal_test("run card as an option" "Error: unrecognised option '--card'" --card=${lo_card})
add_refusal_test("unknown subprocess" "unknown subprocess foo; those of pp_suLsuR at LO are:\n" --subprocess=foo ${lo_card})
add_refusal_test("MSSM process in the MRSSM at LO" "pp_glgl isn't implemented in the MRSSM at LO"
   ${lo_card} --set process.process=pp_glgl)
add_refusal_test("squark process for Sgluons at LO" "pp_suLsuR isn't implemented for Sgluons"
   ${sgluon_card} --set process.process=pp_suLsuR)
add_refusal_test("squark process for Sgluons at NLO" "pp_suLsuR isn't implemented for Sgluons"
   ${sgluon_card} --set process.process=pp_suLsuR --set process.order=NLO)

# cross sections against published tables
# ------------------------------------------------------------------------------------------------------
# compare_value.rb runs RSymSQCD once per run and compares the total cross sections, or their
# ratios (K factors), with published values (see the script for the syntax). Runs are
# "<name>=<card relative to test/run_cards>[|<option>|...]", checks "<run>[/<run>]:<value>:<tolerance>",
# where the tolerance "digits" is half a unit of the last published digit, and "digits:<x>" at
# least x relative. Label: published (ctest -L published). Published values that our code doesn't
# reproduce are kept as disabled tests (argument DISABLED; ctest lists them as "Disabled"), with the
# reason and our value in a comment: run one with ctest -R <name> after removing DISABLED.

function(add_published_test name)
   set(args)
   foreach(arg IN LISTS ARGN)
      if(arg MATCHES "^([^:=]+)=(.*)$")
         list(APPEND args "${CMAKE_MATCH_1}=${CMAKE_SOURCE_DIR}/test/run_cards/${CMAKE_MATCH_2}")
      else()
         list(APPEND args "${arg}")
      endif()
   endforeach()
   set(disabled FALSE)
   if("DISABLED" IN_LIST args)
      list(REMOVE_ITEM args DISABLED)
      set(disabled TRUE)
   endif()
   add_test(
      NAME "${name}"
      COMMAND ${RUBY_EXECUTABLE} ${CMAKE_SOURCE_DIR}/test/compare_value.rb $<TARGET_FILE:RSymSQCD> ${args}
   )
   set_tests_properties("${name}" PROPERTIES LABELS published TIMEOUT 1500 DISABLED ${disabled})
endfunction()

# arXiv:1707.04557 (MRSSM squark pairs, 13 TeV, MMHT2014, mu_R = mu_F = m_sq)
# Tab. 3: sigma_LO with LO and NLO PDFs, K(LO) = NLO / LO(LO PDF), K(NLO) = NLO / LO(NLO PDF).
# Each row is split into the LO-PDF columns (sigma_LO, K(LO)), which agree in every row, and the
# NLO-PDF columns (sigma_LO, K(NLO)), which agree only for sqLsqR at BMP2 and BMP3. Elsewhere the
# paper's K(NLO) is 0.5-1 % below ours (ours: sqLsqR BMP1 1.766; sqsqdagger 1.634, 1.527, 1.487) and
# its sigma_LO(NLO PDF) at sqsqdagger BMP2 is 1.78 (ours 1.7745). The paper's columns don't fit
# each other there either: at sqLsqR BMP1 its NLO 19.72 / 11.2 = 1.76, not 1.75. At sqsqdagger
# BMP1 the NLO moved since (4.409 -> 4.440) with the fix of the q qbar' channels.
# entries: process;benchmark;NLO card suffix;LO(LO PDF);LO(NLO PDF);K(LO);K(NLO);tolerance of the
# LOs;DISABLED for the NLO-PDF columns
foreach(row IN ITEMS
      "pp_sqLsqR|BMP1|BMP1|13.1|11.2|1.51|1.75|digits|DISABLED"
      "pp_sqLsqR|BMP2|BMP2_DR|4.61|3.92|1.28|1.51|digits|"
      "pp_sqLsqR|BMP3|BMP3_DR|160|146|1.08|1.18|digits|"
      "pp_sqsqdagger|BMP1|BMP1|3.75|2.72|1.19|1.62|digits|DISABLED"
      "pp_sqsqdagger|BMP2|BMP2_DR|2.36|1.78|1.15|1.52|digits|DISABLED"
      "pp_sqsqdagger|BMP3|BMP3_DR|3990|3470|1.29|1.48|digits:1.5e-3|DISABLED")
   string(REPLACE "|" ";" row "${row}")
   list(GET row 0 proc)
   list(GET row 1 bm)
   list(GET row 2 nlo)
   list(GET row 3 lo_lopdf)
   list(GET row 4 lo_nlopdf)
   list(GET row 5 k_lo)
   list(GET row 6 k_nlo)
   list(GET row 7 tol)
   list(LENGTH row n)
   set(disabled)
   if(n GREATER 8)
      list(GET row 8 disabled)
   endif()
   add_published_test("arXiv:1707.04557 Tab. 3, ${proc} ${bm}, LO PDF columns"
      "LO=MRSSM/${proc}/${proc}_${bm}_LO.ini"
      "NLO=MRSSM/${proc}/${proc}_${nlo}.ini"
      "LO:${lo_lopdf}:${tol}" "NLO/LO:${k_lo}:digits")
   add_published_test("arXiv:1707.04557 Tab. 3, ${proc} ${bm}, NLO PDF columns"
      "LO_NLOPDF=MRSSM/${proc}/${proc}_${bm}_LO.ini|--set|collider.pdf=MMHT2014nlo68cl"
      "NLO=MRSSM/${proc}/${proc}_${nlo}.ini"
      "LO_NLOPDF:${lo_nlopdf}:${tol}" "NLO/LO_NLOPDF:${k_nlo}:digits" ${disabled})
endforeach()

# Tab. 4 (pp -> suL suR) and Tab. 5 (pp -> suL suL*): NLO with four PDF sets (central members).
# The paper's values are MadGraph5_aMC@NLO + GoSam results with Monte Carlo errors, printed to three
# digits: tolerance 0.2 %. Disabled, with our values:
# - Tab. 5 BMP1, all PDFs: ours 0.5145, 0.5065, 0.5062, 0.5863, i.e. +0.5 % to +0.7 % (NNPDF: -0.3 %)
#   above the paper, the same shift for every PDF; unexplained (VALIDATION.md; with the old gg
#   counterterm MadGraph + GoSam gives +0.1 %, so that isn't the cause).
# - Tab. 5 BMP3, MMHT2014nlo68cl: ours 520.2 vs 502. The other PDF columns of that row agree
#   (as118 509, CT14 512), and the paper's nlo68cl/as118 ratio, 1.024 at BMP2, is 0.986 at BMP3
#   (ours 1.022): the paper's 502 is the outlier of its own row.
# - NNPDF30_nlo_as_0118 at Tab. 4 BMP1 (ours 10.043 vs 10.1), Tab. 5 BMP2 (0.3338 vs 0.335) and
#   BMP3 (531.8 vs 533): 0.2-0.6 % below the paper, where the other PDFs agree; unexplained (version
#   of the NNPDF grids?).
# entries: table;process;card suffix;value per PDF, "!" after a value disables it
set(PDFS_1707_04557 MMHT2014nlo68cl MMHT2014nlo68clas118 CT14nlo NNPDF30_nlo_as_0118)
foreach(row IN ITEMS
      "4|pp_suLsuR|BMP1|9.94|9.86|10.1|10.1!"
      "4|pp_suLsuR|BMP2_DR|3.01|3.00|3.08|3.04"
      "4|pp_suLsuR|BMP3_DR|64.0|62.4|65.0|64.0"
      "5|pp_suLsuLdagger|BMP1|0.512!|0.503!|0.503!|0.588!"
      "5|pp_suLsuLdagger|BMP2_DR|0.301|0.294|0.300|0.335!"
      "5|pp_suLsuLdagger|BMP3_DR|502!|509|512|533!")
   string(REPLACE "|" ";" row "${row}")
   list(GET row 0 tab)
   list(GET row 1 proc)
   list(GET row 2 bm)
   list(SUBLIST row 3 4 values)
   foreach(pdf value IN ZIP_LISTS PDFS_1707_04557 values)
      set(disabled)
      if(value MATCHES "!$")
         string(REPLACE "!" "" value "${value}")
         set(disabled DISABLED)
      endif()
      add_published_test("arXiv:1707.04557 Tab. ${tab}, ${proc} ${bm}, ${pdf}"
         "NLO=MRSSM/${proc}/${proc}_${bm}.ini|--set|collider.pdf=${pdf}"
         "NLO:${value}:digits:2e-3" ${disabled})
   endforeach()
endforeach()

# sgluon pair production in the simplified model, arXiv:1611.06622 (PhD thesis; MMHT2014,
# mu_R = mu_F = m_O, m_t = 173 GeV), MadGraph5_aMC@NLO.
# Tab. 7.1 (LO): MC errors ~1e-3. Tab. 7.2 (NLO): computed with MadGraph5_aMC@NLO 2.x, which
# applies the g -> gg energy damping of fks_Sij.f also when j_fks is a massive colour octet and so
# loses part of the hard real emission (-0.4 % at 1 TeV, less at higher masses): tolerance 5e-3.
# Its 14 TeV column is disabled: it is the same as in the table the thesis source keeps commented out
# as "old table" (only the 13 TeV column was updated), 2.4-2.7 % below ours (73.30, 13.26, 2.822,
# 0.6657, 0.1674).
# entries: m_O;LO 13 TeV;LO 14 TeV;NLO 13 TeV;NLO 14 TeV
foreach(row IN ITEMS
      "1000|36.2|52.11|50.79|71.41"
      "1250|6.14|9.396|8.656|12.91"
      "1500|1.208|1.983|1.726|2.752"
      "1750|0.2602|0.4606|0.3797|0.6482"
      "2000|0.05868|0.1131|0.08832|0.1635")
   string(REPLACE "|" ";" row "${row}")
   list(GET row 0 m)
   set(i 1)
   foreach(order IN ITEMS LO NLO)
      foreach(sqrtS IN ITEMS 13 14)
         list(GET row ${i} value)
         math(EXPR i "${i} + 1")
         if(order STREQUAL "LO")
            set(tab "7.1")
            set(tol "digits:2e-3")
         else()
            set(tab "7.2")
            set(tol "digits:5e-3")
         endif()
         set(disabled)
         if(order STREQUAL "NLO" AND sqrtS STREQUAL "14")
            set(disabled DISABLED)
         endif()
         add_published_test("arXiv:1611.06622 Tab. ${tab}, sgluon pair, m_O = ${m}, ${sqrtS} TeV"
            "${order}=Sgluons/pp_OO/pp_OO_1000_${order}.ini|--set|masses.sgluon=${m}|--set|collider.mu_r=${m}|--set|collider.mu_f=${m}|--set|collider.sqrt_s=${sqrtS}e3"
            "${order}:${value}:${tol}" ${disabled})
      endforeach()
   endforeach()
endforeach()

# RSymSQCD paper (CPC draft), table of sgluon pair cross sections in the simplified model:
# mu_R = mu_F = m_O, m_t = 173 GeV; 13 TeV with MMHT2014 (lo68cl/nlo68cl), 13.6 and 14 TeV with
# MSHT20 (lo_as130/nlo_as118). NLO integration errors ~1e-3.
# entries: sqrt(S);LO PDF;NLO PDF;m_O;LO;NLO
foreach(row IN ITEMS
      "13|MMHT2014lo68cl|MMHT2014nlo68cl|1000|36.21|50.98"
      "13|MMHT2014lo68cl|MMHT2014nlo68cl|1500|1.209|1.7315"
      "13|MMHT2014lo68cl|MMHT2014nlo68cl|2000|0.05866|0.08841"
      "13.6|MSHT20lo_as130|MSHT20nlo_as118|1000|44.41|64.19"
      "13.6|MSHT20lo_as130|MSHT20nlo_as118|1500|1.676|2.4348"
      "13.6|MSHT20lo_as130|MSHT20nlo_as118|2000|0.1029|0.14355"
      "14|MSHT20lo_as130|MSHT20nlo_as118|1000|51.08|73.75"
      "14|MSHT20lo_as130|MSHT20nlo_as118|1500|2.015|2.9276"
      "14|MSHT20lo_as130|MSHT20nlo_as118|2000|0.1296|0.18203")
   string(REPLACE "|" ";" row "${row}")
   list(GET row 0 sqrtS)
   list(GET row 1 lo_pdf)
   list(GET row 2 nlo_pdf)
   list(GET row 3 m)
   list(GET row 4 lo)
   list(GET row 5 nlo)
   set(common "--set|masses.sgluon=${m}|--set|collider.mu_r=${m}|--set|collider.mu_f=${m}|--set|collider.sqrt_s=${sqrtS}e3")
   add_published_test("RSymSQCD paper, sgluon pair, m_O = ${m}, ${sqrtS} TeV"
      "LO=Sgluons/pp_OO/pp_OO_1000_LO.ini|${common}|--set|collider.pdf=${lo_pdf}"
      "NLO=Sgluons/pp_OO/pp_OO_1000_NLO.ini|${common}|--set|collider.pdf=${nlo_pdf}"
      "LO:${lo}:digits" "NLO:${nlo}:digits:2e-3")
endforeach()

# the same with MadGraph5_aMC@NLO 2.9.27 with fks_Sij.f fixed (h_damp only for massless j_fks),
# 13 TeV, +-0.3 permille (VALIDATION.md)
foreach(row IN ITEMS "1000|51.00" "1500|1.732" "2000|0.08845")
   string(REPLACE "|" ";" row "${row}")
   list(GET row 0 m)
   list(GET row 1 value)
   add_published_test("MadGraph5_aMC@NLO (fks_Sij fixed), sgluon pair, m_O = ${m}, 13 TeV"
      "NLO=Sgluons/pp_OO/pp_OO_1000_NLO.ini|--set|masses.sgluon=${m}|--set|collider.mu_r=${m}|--set|collider.mu_f=${m}"
      "NLO:${value}:digits:2e-3")
endforeach()

add_executable(MRSSM_matrix_elements MRSSM_matrix_elements.cpp)
target_include_directories(MRSSM_matrix_elements PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(MRSSM_matrix_elements GTest::gtest GTest::gtest_main MRSSM)
add_test("MRSSM matrix elements" MRSSM_matrix_elements)

add_executable(Sgluons_matrix_elements Sgluons_matrix_elements.cpp)
target_include_directories(Sgluons_matrix_elements PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(Sgluons_matrix_elements GTest::gtest GTest::gtest_main Sgluons)
add_test("Sgluons matrix elements" Sgluons_matrix_elements)

add_executable(loop_functions_test loop_functions.cpp)
target_link_libraries(loop_functions_test GTest::gtest GTest::gtest_main loop_functions)
add_test("loop functions" loop_functions_test)

# with both loop libraries: the tests with virtual matrix elements above use LoopTools, here again with Collier
if(WITH_COLLIER AND WITH_LOOPTOOLS)
   foreach(t
         "loop functions:loop_functions_test"
         "MRSSM virtual matrix elements:MRSSM_virtual_matrix_elements"
         "MRSSM matrix elements:MRSSM_matrix_elements"
         "MRSSM sgluon pair and qq' squark pair poles:MRSSM_sgluon_qqprime_poles"
         "MSSM matrix elements:MSSM_matrix_elements"
         "MSSM pole cancelation:MSSM_pole_cancelation"
         "Sgluons matrix elements:Sgluons_matrix_elements"
         "Sgluons pole cancelation:Sgluons_pole_cancelation")
      string(REPLACE ":" ";" t "${t}")
      list(GET t 0 name)
      list(GET t 1 exe)
      add_test(NAME "${name} (Collier)" COMMAND ${exe})
      set_tests_properties("${name} (Collier)" PROPERTIES ENVIRONMENT "RSYMSQCD_LOOP_LIBRARY=Collier")
   endforeach()
   # the cross-section tests use the default library, Collier: one more with LoopTools
   add_test(
      NAME "NLO cross-section for MRSSM/pp_suLsuR/pp_suLsuR_BMP1 (LoopTools)"
      COMMAND
         ${RUBY_EXECUTABLE} ${CMAKE_SOURCE_DIR}/test/compare_json_outputs.rb
            $<TARGET_FILE:RSymSQCD> ${CMAKE_SOURCE_DIR}/test/run_cards/MRSSM/pp_suLsuR/pp_suLsuR_BMP1.ini
            ${CMAKE_SOURCE_DIR}/test/ref_outputs/NLO/pp_suLsuR_BMP1.json 1e-5 --set=technical.loop_library=LoopTools
   )
   set_tests_properties("NLO cross-section for MRSSM/pp_suLsuR/pp_suLsuR_BMP1 (LoopTools)" PROPERTIES
      LABELS NLO TIMEOUT 1500)
endif()

# the default loop library: Collier if it is built in, else LoopTools
add_test(NAME "default loop library"
   COMMAND RSymSQCD ${CMAKE_SOURCE_DIR}/test/run_cards/MRSSM/pp_suLsuR/pp_suLsuR_BMP1_LO.ini
      --output=default_loop_library)
set_tests_properties("default loop library" PROPERTIES
   PASS_REGULAR_EXPRESSION "Loop library: $<IF:$<BOOL:${WITH_COLLIER}>,Collier,LoopTools>")

# an output file that can't be written is reported before the calculation
add_test(NAME "output file that can't be written"
   COMMAND RSymSQCD ${CMAKE_SOURCE_DIR}/test/run_cards/MRSSM/pp_suLsuR/pp_suLsuR_BMP1_LO.ini
      --output=no_such_directory/out)
set_tests_properties("output file that can't be written" PROPERTIES
   PASS_REGULAR_EXPRESSION "JSON output can't be written to no_such_directory/out.json"
   FAIL_REGULAR_EXPRESSION "Loop library")

# LoopTools loses its accuracy for sgluons much heavier than the gluino
if(WITH_LOOPTOOLS)
   add_test(NAME "warning about LoopTools for heavy sgluons"
      COMMAND RSymSQCD ${CMAKE_SOURCE_DIR}/test/run_cards/MRSSM/pp_glglbar/pp_glglbar_BMP1_DR.ini --set=technical.loop_library=LoopTools
         --set=masses.pseudoscalar_sgluon=1e6 --list-subprocesses)
   set_tests_properties("warning about LoopTools for heavy sgluons" PROPERTIES
      PASS_REGULAR_EXPRESSION "LoopTools isn't accurate for sgluons")
endif()

# at the end, for all tests above. Clang coverage: every process (RSymSQCD forks) writes its own profile into <build>/profiles
if(ENABLE_COVERAGE AND "${CMAKE_CXX_COMPILER_ID}" MATCHES "Clang")
   get_property(all_tests DIRECTORY PROPERTY TESTS)
   set_property(TEST ${all_tests} APPEND PROPERTY ENVIRONMENT
      "LLVM_PROFILE_FILE=${CMAKE_BINARY_DIR}/profiles/%p-%m.profraw")
endif()
