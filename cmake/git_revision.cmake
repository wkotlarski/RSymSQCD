# Writes OUT with the git revision of SRC (git describe; "unknown" outside a git checkout, e.g. in a
# release tarball), only when it changed. Run at every build: cmake -DSRC=... -DOUT=... -P git_revision.cmake
execute_process(COMMAND git -C "${SRC}" describe --always --dirty --abbrev=12
                OUTPUT_VARIABLE rev ERROR_QUIET OUTPUT_STRIP_TRAILING_WHITESPACE RESULT_VARIABLE res)
if(NOT res EQUAL 0 OR rev STREQUAL "")
   set(rev "unknown")
endif()
set(content "#define RSymSQCD_GIT_REVISION \"${rev}\"\n")
set(old "")
if(EXISTS "${OUT}")
   file(READ "${OUT}" old)
endif()
if(NOT old STREQUAL content)
   file(WRITE "${OUT}" "${content}")
endif()
