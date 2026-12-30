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
option(OPTIMIZE_FOR_NATIVE "Optimize for the CPU of the build machine (-march=native)" FALSE)
if ("${CMAKE_BUILD_TYPE}" STREQUAL "Release")
   if (${OPTIMIZE_FOR_NATIVE})
      include(CheckCXXCompilerFlag)
      if("${CMAKE_CXX_COMPILER_ID}" STREQUAL "GNU" OR "${CMAKE_CXX_COMPILER_ID}" STREQUAL "Clang")
         CHECK_CXX_COMPILER_FLAG("-march=native" COMPILER_SUPPORTS_MARCH_NATIVE)
         if(${COMPILER_SUPPORTS_MARCH_NATIVE})
            message (STATUS "Optimizing for native (adding '-march=native' to CMAKE_CXX_FLAGS)")
            set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -march=native")
         endif()
      endif()
   endif()
endif()

# warnings as errors (CI): off by default, as a newer compiler may warn about code
# that is fine
option(ENABLE_WERROR "Compile with -Wall -Wextra -pedantic -Werror" OFF)
# (only for C++: gfortran warns about Collier's interface, src/loop_functions/collier_wrapper.f90)
if (ENABLE_WERROR)
   add_compile_options("$<$<COMPILE_LANGUAGE:CXX>:-Wall;-Wextra;-pedantic;-Werror>")
elseif ("${CMAKE_BUILD_TYPE}" STREQUAL "Debug")
   add_compile_options("$<$<COMPILE_LANGUAGE:CXX>:-Wall;-Wextra;-pedantic>")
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

# CMake >= 3.30: use the configuration file of Boost (>= 1.70), as CMake's FindBoost module is removed
if (POLICY CMP0167)
   cmake_policy(SET CMP0167 NEW)
endif()
find_package(Boost REQUIRED COMPONENTS program_options)

# Installation directories of the libraries without a CMake configuration file: CMake or environment
# variables <NAME>_ROOT, as find_package uses for the others (Boost_ROOT, TBB_ROOT, ...)
foreach(names "CUBA_PREFIX;CUBA_ROOT" "LHAPDF6_ROOT_DIR;LHAPDF_ROOT" "COLLIER_PREFIX;COLLIER_ROOT" "LT_PREFIX;LOOPTOOLS_ROOT")
   list(GET names 0 old_name)
   list(GET names 1 new_name)
   if(DEFINED ${old_name})
      message(FATAL_ERROR "${old_name} is now called ${new_name} (in an existing build directory add -U ${old_name})")
   endif()
endforeach()

find_path(LIBCUBA_INCLUDE_DIR NAMES cuba.h HINTS ${CUBA_ROOT} ENV CUBA_ROOT PATH_SUFFIXES include)
find_library(LIBCUBA_LIBRARY NAMES libcuba.a HINTS ${CUBA_ROOT} ENV CUBA_ROOT PATH_SUFFIXES lib lib64)
if(NOT LIBCUBA_LIBRARY OR NOT LIBCUBA_INCLUDE_DIR)
   message(FATAL_ERROR "Cuba not found: set CUBA_ROOT to its installation directory (needs lib/libcuba.a and include/cuba.h)")
endif()
message(STATUS "Cuba: ${LIBCUBA_LIBRARY}")

find_package(LHAPDF 6 REQUIRED)

# one-loop integrals: Collier (recommended), LoopTools or both, then chosen in the run card
set(loop_library_help "for the one-loop integrals: AUTO (if found; required if its _ROOT is set), ON (required) or OFF")
set(ENABLE_COLLIER AUTO CACHE STRING "Collier (recommended; needs a Fortran compiler) ${loop_library_help}")
set(ENABLE_LOOPTOOLS AUTO CACHE STRING "LoopTools ${loop_library_help}")
set_property(CACHE ENABLE_COLLIER ENABLE_LOOPTOOLS PROPERTY STRINGS AUTO ON OFF)

# Looks for a loop library according to ENABLE_<NAME>, only in <NAME>_ROOT if that is given. Sets WITH_<NAME>, whether to
# build with it, and <NAME>_REQUIRED, whether the user asked for it.
function(find_loop_library name label library include_file)
   string(TOUPPER "${ENABLE_${name}}" mode)
   set(WITH_${name} OFF PARENT_SCOPE)
   if(NOT mode STREQUAL "AUTO" AND NOT mode)
      message(STATUS "${label}: switched off (ENABLE_${name}=${ENABLE_${name}})")
      return()
   endif()
   set(root ${${name}_ROOT} $ENV{${name}_ROOT})
   set(where "")
   if(root)
      set(where HINTS ${root} NO_DEFAULT_PATH)
   endif()
   find_library(${name}_LIBRARY NAMES ${library} ${where} PATH_SUFFIXES lib lib64)
   find_path(${name}_INCLUDE_DIR NAMES ${include_file} ${where} PATH_SUFFIXES include modules)
   set(required OFF)
   if(root OR NOT mode STREQUAL "AUTO")
      set(required ON)
   endif()
   set(${name}_REQUIRED ${required} PARENT_SCOPE)
   if(${name}_LIBRARY AND ${name}_INCLUDE_DIR)
      set(WITH_${name} ON PARENT_SCOPE)
      message(STATUS "${label}: ${${name}_LIBRARY}")
   elseif(required)
      message(FATAL_ERROR "${label} not found: set ${name}_ROOT to its installation directory (needs lib/lib${library} and "
         "include/${include_file}), or ENABLE_${name}=Off to build without it")
   else()
      message(STATUS "${label}: not found, building without it (to use it, set ${name}_ROOT)")
   endif()
endfunction()

find_loop_library(COLLIER Collier collier collier.mod)
find_loop_library(LOOPTOOLS LoopTools ooptools clooptools.h)
if(WITH_COLLIER)
   include(CheckLanguage)
   check_language(Fortran)
   if(CMAKE_Fortran_COMPILER)
      enable_language(Fortran)
   elseif(COLLIER_REQUIRED)
      message(FATAL_ERROR "Collier needs a Fortran compiler: install one, or set ENABLE_COLLIER=Off to build without Collier")
   else()
      message(STATUS "Collier: no Fortran compiler, building without it")
      set(WITH_COLLIER OFF)
   endif()
endif()
if(NOT WITH_COLLIER AND NOT WITH_LOOPTOOLS)
   message(FATAL_ERROR "A library for the one-loop integrals is needed: set COLLIER_ROOT (recommended) or LOOPTOOLS_ROOT")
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
if(WITH_LOOPTOOLS AND ("${CMAKE_CXX_COMPILER_ID}" STREQUAL "GNU" OR "${CMAKE_CXX_COMPILER_ID}" STREQUAL "Clang"))
   # assume that if we're using GCC or Clang then LoopTools was compiled with GCC
   if(APPLE)
      find_library(FORTRAN_LIBS NAMES "libgfortran.dylib")
   elseif(UNIX)
      find_library(FORTRAN_LIBS NAMES "libgfortran.so.5")
   endif()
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

# one-loop integrals for the virtual matrix elements (Collier, LoopTools or both)
add_library(loop_functions SHARED src/loop_functions/loop_functions.cpp)
target_include_directories(loop_functions PUBLIC include PRIVATE src/loop_functions)
if(WITH_LOOPTOOLS)
   target_sources(loop_functions PRIVATE src/loop_functions/looptools_backend.cpp)
   target_include_directories(loop_functions SYSTEM PRIVATE ${LOOPTOOLS_INCLUDE_DIR})
   target_compile_definitions(loop_functions PRIVATE RSYMSQCD_WITH_LOOPTOOLS)
   target_link_libraries(loop_functions PRIVATE ${LOOPTOOLS_LIBRARY} ${FORTRAN_LIBS})
endif()
if(WITH_COLLIER)
   target_sources(loop_functions PRIVATE src/loop_functions/collier_wrapper.f90)
   # for -DCMAKE_INTERPROCEDURAL_OPTIMIZATION=ON: a gfortran LTO object can't be linked when C++ is compiled by clang
   set_source_files_properties(src/loop_functions/collier_wrapper.f90 PROPERTIES COMPILE_OPTIONS "-fno-lto")
   target_include_directories(loop_functions PRIVATE ${COLLIER_INCLUDE_DIR})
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
   # LoopTools' anonymous common-block struct in clooptools.h at an LTO link)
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
add_executable(RSymSQCD "src/main.cpp" "src/XSections/XSection.cpp" "src/XSections/XSection_Tree.cpp" "src/XSections/XSection_Virt.cpp" "src/XSections/XSection_SC.cpp" "src/XSections/XSection_HnonC.cpp" "src/utils.cpp" "src/uncertainties.cpp" "src/card.cpp" "src/quadrature.cpp" "src/pdf_table.cpp" "src/splitting_kernels.cpp" "src/models/MSSM/channels.cpp" "src/models/MRSSM/channels.cpp")
target_include_directories(
      RSymSQCD
   PUBLIC
      include
      ${CMAKE_CURRENT_BINARY_DIR}/include # location of version.hpp
)
target_include_directories(
      RSymSQCD
   SYSTEM PUBLIC
      ${LIBCUBA_INCLUDE_DIR}
      ${Boost_INCLUDE_DIRS}
)
add_dependencies(RSymSQCD git_revision)
target_link_libraries(
      RSymSQCD
   PUBLIC
      MSSM MRSSM Sgluons
      ${LIBCUBA_LIBRARY}
      LHAPDF::LHAPDF
      loop_functions
      Boost::program_options
      nlohmann_json::nlohmann_json
      TBB::tbb
      spdlog::spdlog
)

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
