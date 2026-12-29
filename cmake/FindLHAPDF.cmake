# Find LHAPDF, which has no CMake configuration file.
#
# Set LHAPDF_ROOT (CMake or environment variable) to the installation directory if LHAPDF
# isn't in a standard location; find_package lets find_path and find_library search there first.
#
# Defines the imported target LHAPDF::LHAPDF and the variables
#  LHAPDF_FOUND
#  LHAPDF_VERSION
#  LHAPDF_INCLUDE_DIR (cached)
#  LHAPDF_LIBRARY (cached)

find_path(LHAPDF_INCLUDE_DIR NAMES LHAPDF/LHAPDF.h)
find_library(LHAPDF_LIBRARY NAMES LHAPDF)

if(LHAPDF_INCLUDE_DIR AND EXISTS "${LHAPDF_INCLUDE_DIR}/LHAPDF/Version.h")
   file(STRINGS "${LHAPDF_INCLUDE_DIR}/LHAPDF/Version.h" LHAPDF_VERSION
        REGEX "^#define LHAPDF_VERSION \"[^\"]*\"")
   string(REGEX REPLACE ".*\"([^\"]*)\".*" "\\1" LHAPDF_VERSION "${LHAPDF_VERSION}")
endif()

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(LHAPDF
   REQUIRED_VARS LHAPDF_LIBRARY LHAPDF_INCLUDE_DIR
   VERSION_VAR LHAPDF_VERSION
   FAIL_MESSAGE "LHAPDF 6 not found: set LHAPDF_ROOT to its installation directory")

if(LHAPDF_FOUND AND NOT TARGET LHAPDF::LHAPDF)
   add_library(LHAPDF::LHAPDF UNKNOWN IMPORTED)
   set_target_properties(LHAPDF::LHAPDF PROPERTIES
      IMPORTED_LOCATION "${LHAPDF_LIBRARY}"
      INTERFACE_INCLUDE_DIRECTORIES "${LHAPDF_INCLUDE_DIR}")
endif()

mark_as_advanced(LHAPDF_LIBRARY LHAPDF_INCLUDE_DIR)
