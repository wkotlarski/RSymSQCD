cmake_minimum_required (VERSION 3.13)

project (RSymSQCD VERSION 1.0.0 LANGUAGES CXX)
configure_file(include/version.hpp.in include/version.hpp)

message(STATUS "Build RSymSQCD: v${RSymSQCD_VERSION}")

set (CMAKE_CXX_STANDARD 20)
set (CMAKE_CXX_STANDARD_REQUIRED True)
# use -std=c++ instead of -std=gnu
set (CMAKE_CXX_EXTENSIONS OFF)

set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${PROJECT_SOURCE_DIR}/cmake)

# user should build from his own directory, e.g. ./build
if("${PROJECT_SOURCE_DIR}" STREQUAL "${PROJECT_BINARY_DIR}")
   message(SEND_ERROR "In-source builds are not allowed.")
endif()

# build type
set (default_build_type "Release")
if (NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  message (STATUS "Setting build type to '${default_build_type}' as none was specified")
  set (CMAKE_BUILD_TYPE "${default_build_type}")
endif()

string(REGEX REPLACE "-g" "" CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG}" )
string(APPEND CMAKE_CXX_FLAGS_DEBUG " -O1")

# processor specific optimizations
option(OPTIMIZE_FOR_NATIVE "Optimize for native" FALSE)
if ("${CMAKE_BUILD_TYPE}" STREQUAL "Release")
   if (${OPTIMIZE_FOR_NATIVE})
      include(CheckCXXCompilerFlag)
      if("${CMAKE_CXX_COMPILER_ID}" STREQUAL "GNU" OR "${CMAKE_CXX_COMPILER_ID}" STREQUAL "Clang")
         set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -ffast-math -fno-finite-math-only")
         CHECK_CXX_COMPILER_FLAG("-march=native" COMPILER_SUPPORTS_MARCH_NATIVE)
         if(${COMPILER_SUPPORTS_MARCH_NATIVE})
            message (STATUS "Optimizing for native (adding '-march=native' to CMAKE_CXX_FLAGS)")
            set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -march=native")
         endif()
      elseif("${CMAKE_CXX_COMPILER_ID}" STREQUAL "Intel")
         set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fp-model fast")
         CHECK_CXX_COMPILER_FLAG("-xHost" COMPILER_SUPPORTS_xHost)
         if(${COMPILER_SUPPORTS_xHost})
            message (STATUS "Optimizing for native (adding -xHost)")
            set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -xHost")
         endif()
      endif()
   endif()
endif()

# interprocedural optimizations
if ("${ENABLE_IPO}" STREQUAL "")
   set(ENABLE_IPO TRUE)
endif()
# IPO crashes icpc
if ("${CMAKE_BUILD_TYPE}" STREQUAL "Release" AND "${ENABLE_IPO}" AND NOT "${CMAKE_CXX_COMPILER_ID}" STREQUAL "Intel")
   include(CheckIPOSupported)
   check_ipo_supported(RESULT ipoWorks)
   if(${ipoWorks})
      message(STATUS "Enabling interprocedural optimization (IPO/LTO)")
      set(CMAKE_INTERPROCEDURAL_OPTIMIZATION TRUE)
   endif()
else()
   set(CMAKE_INTERPROCEDURAL_OPTIMIZATION FALSE)
endif()

# warnings as errors (CI): off by default, as a newer compiler may warn about code
# that is fine
option(ENABLE_WERROR "Compile with -Wall -Wextra -pedantic -Werror" OFF)
if (ENABLE_WERROR)
   add_compile_options(-Wall -Wextra -pedantic -Werror)
elseif ("${CMAKE_BUILD_TYPE}" STREQUAL "Debug")
   add_compile_options(-Wall -Wextra -pedantic)
endif()

# test coverage: run the tests, then utils/coverage.sh <build directory>. With Clang the
# source-based coverage (-fprofile-instr-generate -fcoverage-mapping; the tests write their profiles
# to <build>/profiles, read by llvm-profdata and llvm-cov), with GCC gcov (--coverage). The
# separately compiled generated matrix elements aren't instrumented, see below.
option(ENABLE_COVERAGE "Instrument the code for test coverage (Clang: llvm-cov, GCC: gcov)" OFF)
if(ENABLE_COVERAGE)
   if("${CMAKE_CXX_COMPILER_ID}" MATCHES "Clang")
      message(STATUS "Enabling test coverage (Clang source-based coverage)")
      set(COVERAGE_FLAGS -fprofile-instr-generate -fcoverage-mapping)
      set(NO_COVERAGE_FLAGS -fno-profile-instr-generate -fno-coverage-mapping)
   elseif("${CMAKE_CXX_COMPILER_ID}" STREQUAL "GNU")
      message(STATUS "Enabling test coverage (gcov)")
      set(COVERAGE_FLAGS --coverage)
      set(NO_COVERAGE_FLAGS -fno-profile-arcs -fno-test-coverage)
   else()
      message(FATAL_ERROR "ENABLE_COVERAGE needs Clang or GCC")
   endif()
   add_compile_options(${COVERAGE_FLAGS})
   add_link_options(${COVERAGE_FLAGS})
   set(CMAKE_INTERPROCEDURAL_OPTIMIZATION FALSE)
endif()

find_package(nlohmann_json 3.0.0 CONFIG)
if (NOT nlohmann_json_FOUND)
   include(FetchContent)
   if(${CMAKE_VERSION} VERSION_GREATER_EQUAL "3.24.0")
      cmake_policy(SET CMP0135 NEW)
   endif()
   set(JSON_MultipleHeaders ON)
   FetchContent_Declare(json URL https://github.com/nlohmann/json/releases/download/v3.11.2/json.tar.xz)
   FetchContent_MakeAvailable(json)
endif()

find_package(Boost REQUIRED COMPONENTS program_options)

find_path(LIBCUBA_INCLUDE_DIR NAMES cuba.h PATHS ${CUBA_PREFIX}/include)
find_library(LIBCUBA_LIBRARY NAMES libcuba.a PATHS ${CUBA_PREFIX}/lib)

find_path(LIBLOOPTOOLS_INCLUDE_DIR NAMES clooptools.h PATHS ${LT_PREFIX}/include)
find_library(LIBLOOPTOOLS_LIBRARY NAMES ooptools PATHS ${LT_PREFIX}/lib ${LT_PREFIX}/lib64)

find_package(LHAPDF6 REQUIRED)

# Collier (optional): alternative to LoopTools for the one-loop integrals, chosen in the run card
option(ENABLE_COLLIER "Build with Collier as an alternative loop library (needs a Fortran compiler)" OFF)
if(ENABLE_COLLIER)
   enable_language(Fortran)
   find_library(COLLIER_LIBRARY NAMES collier PATHS ${COLLIER_PREFIX}/lib ${COLLIER_PREFIX}/lib64)
   find_path(COLLIER_MODULE_DIR NAMES collier.mod PATHS ${COLLIER_PREFIX}/include ${COLLIER_PREFIX}/modules)
   if(NOT COLLIER_LIBRARY OR NOT COLLIER_MODULE_DIR)
      message(FATAL_ERROR "Collier not found: set COLLIER_PREFIX (needs lib/libcollier and include/collier.mod)")
   endif()
   message(STATUS "Collier: ${COLLIER_LIBRARY}")
endif()

# find_path(LIBCOLORFULL_INCLUDE_DIRS NAMES ColorFull/Core/Tree_level_gluon_basis.h)
# if(APPLE)
#    find_library(LIBCOLORFULL_LIBRARY NAMES ColorFull/libColorFull.dylib)
# elseif(UNIX)
#    find_library(LIBCOLORFULL_LIBRARY NAMES ColorFull/libColorFull.so)
# endif()

find_program(CCACHE_PROGRAM ccache)
if(CCACHE_PROGRAM)
    set(CMAKE_CXX_COMPILER_LAUNCHER "${CCACHE_PROGRAM}")
endif()

# we link against LoopTools which requires a fortran library
if("${CMAKE_CXX_COMPILER_ID}" STREQUAL "GNU" OR "${CMAKE_CXX_COMPILER_ID}" STREQUAL "Clang")
   # assume that if we're using GCC or Clang then LoopTools was compiled with GCC
   if(APPLE)
      find_library(FORTRAN_LIBS NAMES "libgfortran.dylib")
   elseif(UNIX)
      find_library(FORTRAN_LIBS NAMES "libgfortran.so.5")
   endif()
elseif("${CMAKE_CXX_COMPILER_ID}" STREQUAL "Intel")
   set(FORTRAN_LIBS "ifcore;ifport")
endif()

find_package(TBB REQUIRED)
find_package(spdlog NO_CMAKE_PACKAGE_REGISTRY QUIET)
if (NOT spdlog_FOUND)
   message(STATUS "spdlog not found. Using internal spdlog")
   include(FetchContent)
   FetchContent_Declare(
      spdlog
      GIT_REPOSITORY https://github.com/gabime/spdlog
      GIT_TAG        v1.15.3
   )
   FetchContent_MakeAvailable(spdlog)
   target_compile_options(spdlog PRIVATE -fPIC)
   include_directories("${spdlog_SOURCE_DIR}/include")
else()
   message(STATUS "spdlog found. Using system spdlog.")
   # some versions of fmt (10.1) and clang (21) don't compile spdlog's headers as C++20: "call to
   # consteval function ... is not a constant expression". Then without the compile-time check of
   # the format strings
   include(CheckCXXSourceCompiles)
   set(CMAKE_REQUIRED_LIBRARIES spdlog::spdlog)
   check_cxx_source_compiles("
      #include <spdlog/spdlog.h>
      int main() { spdlog::warn(\"{}\", 1.); }" SPDLOG_COMPILES)
   if (NOT SPDLOG_COMPILES)
      set(CMAKE_REQUIRED_DEFINITIONS -DFMT_CONSTEVAL=)
      check_cxx_source_compiles("
         #include <spdlog/spdlog.h>
         int main() { spdlog::warn(\"{}\", 1.); }" SPDLOG_COMPILES_WITHOUT_CONSTEVAL)
      unset(CMAKE_REQUIRED_DEFINITIONS)
      if (NOT SPDLOG_COMPILES_WITHOUT_CONSTEVAL)
         message(FATAL_ERROR "The installed spdlog doesn't compile as C++20")
      endif()
      add_compile_definitions(FMT_CONSTEVAL=)
   endif()
   unset(CMAKE_REQUIRED_LIBRARIES)
endif()

# one-loop integrals for the virtual matrix elements (LoopTools, optionally Collier)
add_library(loop_functions SHARED src/loop_functions/loop_functions.cpp src/loop_functions/looptools_backend.cpp)
target_include_directories(loop_functions PUBLIC include PRIVATE src/loop_functions)
target_include_directories(loop_functions SYSTEM PRIVATE ${LIBLOOPTOOLS_INCLUDE_DIR})
target_link_libraries(loop_functions PRIVATE ${LIBLOOPTOOLS_LIBRARY} ${FORTRAN_LIBS})
if(ENABLE_COLLIER)
   target_sources(loop_functions PRIVATE src/loop_functions/collier_wrapper.f90)
   # a gfortran LTO object can't be linked when C++ is compiled by clang
   set_source_files_properties(src/loop_functions/collier_wrapper.f90 PROPERTIES COMPILE_OPTIONS "-fno-lto")
   target_include_directories(loop_functions PRIVATE ${COLLIER_MODULE_DIR})
   target_compile_definitions(loop_functions PRIVATE RSYMSQCD_WITH_COLLIER)
   target_link_libraries(loop_functions PRIVATE ${COLLIER_LIBRARY})
   set_target_properties(loop_functions PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/modules)
endif()

# the matrix elements listed in src/models/<model>/matrix_elements.cmake are
# compiled one by one (in parallel), with matrix_element.hpp included in front;
# the others are included in <model>.cpp
foreach (MODEL MSSM MRSSM Sgluons)
   include(src/models/${MODEL}/matrix_elements.cmake)
   list(TRANSFORM ${MODEL}_MATRIX_ELEMENTS PREPEND "src/models/${MODEL}/")
   set(me_options "-include;${CMAKE_CURRENT_SOURCE_DIR}/src/models/${MODEL}/matrix_element.hpp")
   if(ENABLE_COVERAGE)
      # line coverage of the generated matrix elements says nothing, and instrumenting them
      # costs memory (g++ can't compile the largest even uninstrumented with 22 GB)
      list(APPEND me_options ${NO_COVERAGE_FLAGS})
   endif()
   set_source_files_properties(${${MODEL}_MATRIX_ELEMENTS} PROPERTIES COMPILE_OPTIONS "${me_options}")
   add_library(${MODEL} SHARED "src/models/${MODEL}/${MODEL}.cpp" "src/Li2.cpp" ${${MODEL}_MATRIX_ELEMENTS})
   target_include_directories (
      ${MODEL}
      PUBLIC
         include
         include/Li2
   )
   # external headers as system headers: no warnings from them (g++ -Wodr on
   # LoopTools' anonymous common-block struct in clooptools.h at the LTO link)
   target_include_directories(
      ${MODEL}
      SYSTEM PUBLIC
         ${EIGEN3_INCLUDE_DIR}
         ${Boost_INCLUDE_DIRS}
   )
   target_link_libraries(
      ${MODEL}
         PUBLIC
         loop_functions
         spdlog::spdlog
   )
endforeach()

# git revision for the JSON output, refreshed at every build
add_custom_target(git_revision
   COMMAND ${CMAKE_COMMAND} -DSRC=${CMAKE_CURRENT_SOURCE_DIR}
      -DOUT=${CMAKE_CURRENT_BINARY_DIR}/include/git_revision.hpp -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/git_revision.cmake
   BYPRODUCTS ${CMAKE_CURRENT_BINARY_DIR}/include/git_revision.hpp)
add_subdirectory(libs/catani_seymour)

# everything but main.cpp, shared by the program and the tests
add_library(xsections STATIC
   src/XSections/LuminosityTable.cpp
   src/XSections/XSection.cpp
   src/XSections/XSection_Dipoles.cpp
   src/XSections/XSection_HnonC.cpp
   src/XSections/XSection_SC.cpp
   src/XSections/XSection_Tree.cpp
   src/XSections/XSection_Virt.cpp
   src/card.cpp
   src/models/MRSSM/channels.cpp
   src/models/MRSSM/correlated_borns.cpp
   src/models/MSSM/channels.cpp
   src/models/MSSM/correlated_borns.cpp
   src/models/Sgluons/correlated_borns.cpp
   src/quadrature.cpp
   src/splitting_kernels.cpp
   src/utils.cpp
)
target_include_directories(xsections PUBLIC include)
target_include_directories(
      xsections
   SYSTEM PUBLIC
      ${LIBCUBA_INCLUDE_DIR}
      ${LHAPDF6_INCLUDE_DIR}
      ${Boost_INCLUDE_DIRS}
)
target_link_libraries(
      xsections
   PUBLIC
      MSSM MRSSM Sgluons
      catani_seymour
      ${LIBCUBA_LIBRARY}
      ${LHAPDF6_LIBRARY}
      loop_functions
      nlohmann_json::nlohmann_json
      TBB::tbb
      spdlog::spdlog
)

add_executable(RSymSQCD src/main.cpp)
target_include_directories(RSymSQCD PRIVATE ${CMAKE_CURRENT_BINARY_DIR}/include) # version.hpp
add_dependencies(RSymSQCD git_revision)
target_link_libraries(RSymSQCD PRIVATE xsections Boost::program_options)

# the tests are in the git repository only, not in the release tarballs
if(ENABLE_TESTS)
   if(EXISTS ${CMAKE_SOURCE_DIR}/test/CMakeLists.txt)
      enable_testing()
      add_subdirectory(test)
   else()
      message(WARNING "ENABLE_TESTS is on, but the release tarballs don't contain the tests: "
                      "use the git repository to run them")
   endif()
endif()
