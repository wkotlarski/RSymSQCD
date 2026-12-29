# Find LHAPDF, which has no CMake configuration file.
#
# Set LHAPDF6_ROOT_DIR (CMake or environment variable) to the installation directory if LHAPDF
# isn't in a standard location.
#
# Defines the imported target LHAPDF::LHAPDF and the variables
#  LHAPDF6_FOUND
#  LHAPDF6_VERSION
#  LHAPDF6_INCLUDE_DIR (cached)
#  LHAPDF6_LIBRARY (cached)

# no ${LHAPDF6_ROOT_DIR}/lib here: without the variable that is /lib, searched before the other hints
find_path(LHAPDF6_INCLUDE_DIR NAMES LHAPDF/LHAPDF.h
          HINTS ${LHAPDF6_ROOT_DIR} ENV LHAPDF6_ROOT_DIR
          PATH_SUFFIXES include)

find_library(LHAPDF6_LIBRARY NAMES LHAPDF
             HINTS ${LHAPDF6_ROOT_DIR} ENV LHAPDF6_ROOT_DIR
             PATH_SUFFIXES lib lib64)

if(LHAPDF6_INCLUDE_DIR AND EXISTS "${LHAPDF6_INCLUDE_DIR}/LHAPDF/Version.h")
   file(STRINGS "${LHAPDF6_INCLUDE_DIR}/LHAPDF/Version.h" LHAPDF6_VERSION
        REGEX "^#define LHAPDF_VERSION \"[^\"]*\"")
   string(REGEX REPLACE ".*\"([^\"]*)\".*" "\\1" LHAPDF6_VERSION "${LHAPDF6_VERSION}")
endif()

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(LHAPDF6
   REQUIRED_VARS LHAPDF6_LIBRARY LHAPDF6_INCLUDE_DIR
   VERSION_VAR LHAPDF6_VERSION
   FAIL_MESSAGE "LHAPDF 6 not found: set LHAPDF6_ROOT_DIR to its installation directory")

if(LHAPDF6_FOUND AND NOT TARGET LHAPDF::LHAPDF)
   add_library(LHAPDF::LHAPDF UNKNOWN IMPORTED)
   set_target_properties(LHAPDF::LHAPDF PROPERTIES
      IMPORTED_LOCATION "${LHAPDF6_LIBRARY}"
      INTERFACE_INCLUDE_DIRECTORIES "${LHAPDF6_INCLUDE_DIR}")
endif()

mark_as_advanced(LHAPDF6_LIBRARY LHAPDF6_INCLUDE_DIR)
