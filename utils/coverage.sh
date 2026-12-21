#!/usr/bin/env bash
# Line coverage of the sources by the tests, for a build configured with -DENABLE_COVERAGE=On.
# Run the tests first (ctest --test-dir <build>), then
#
#   utils/coverage.sh <build directory> [<output directory>]
#
# prints the line coverage per source file of src/ and include/ (generated matrix elements
# summarised per model directory). Output directory (default <build>/coverage):
# - Clang build: the merged profile and an HTML report (index.html). The tools are llvm-profdata and
#   llvm-cov (llvm-*-<clang major version> if it exists, else llvm-*); override with LLVM_PROFDATA and LLVM_COV.
# - GCC build: the annotated *.gcov files (gcov, override with GCOV). Run ctest with few jobs: the
#   forked integrator processes all merge into the same .gcda files.

set -euo pipefail

build=$(realpath "${1:?usage: $0 <build directory> [<output directory>]}")
out=$(realpath -m "${2:-$build/coverage}")
src=$(realpath "$(dirname "$0")/..")
python3=${PYTHON:-python3}

mkdir -p "$out"
cd "$out"

summarise() { # reads "<executed> <executable> <path relative to the source dir>" lines
   "$python3" -c '
import collections, sys
rows = collections.OrderedDict()
for line in sys.stdin:
    e, n, name = line.split(maxsplit=2)
    name = name.strip()
    if not (name.startswith("src/") or name.startswith("include/")):
        continue
    parts = name.split("/")
    # generated matrix elements: one row per model
    if len(parts) > 3 and parts[1] == "models" and parts[3].startswith(parts[2].lower() + "_"):
        name = "/".join(parts[:3]) + "/<generated matrix elements>"
    r = rows.setdefault(name, [0, 0])
    r[0] += int(e); r[1] += int(n)
rows = {k: v for k, v in rows.items() if v[1] > 0}
te = sum(r[0] for r in rows.values()); tn = sum(r[1] for r in rows.values())
w = max(map(len, rows)) if rows else 10
for name, (e, n) in sorted(rows.items()):
    print(f"{name:<{w}} {e:>7} / {n:<7} {100*e/n:6.1f} %")
total = "total"
print(f"{total:<{w}} {te:>7} / {tn:<7} {100*te/tn if tn else 0:6.1f} %")
'
}

if [ -d "$build/profiles" ]; then
   # Clang source-based coverage
   version=$(sed -n 's/^CMAKE_CXX_COMPILER_VERSION:[A-Z]*=\([0-9]*\).*/\1/p' "$build/CMakeCache.txt" 2>/dev/null || true)
   [ -z "$version" ] && version=$("$(sed -n 's/^CMAKE_CXX_COMPILER:[A-Z]*=//p' "$build/CMakeCache.txt")" -dumpversion | cut -d. -f1)
   tool() { # name, override
      # the version of the compiler first: the profile format changes between versions
      if [ -n "$2" ]; then echo "$2"; elif command -v "$1-$version" > /dev/null; then echo "$1-$version"; else echo "$1"; fi
   }
   profdata=$(tool llvm-profdata "${LLVM_PROFDATA:-}")
   cov=$(tool llvm-cov "${LLVM_COV:-}")

   find "$build/profiles" -name '*.profraw' > profiles.txt
   if [ ! -s profiles.txt ]; then
      echo "no profiles in $build/profiles: run the tests first" >&2
      exit 1
   fi
   "$profdata" merge -sparse -f profiles.txt -o merged.profdata

   # the executables and libraries with coverage data
   objects=()
   while IFS= read -r f; do
      objects+=(-object "$f")
   done < <(find "$build" -maxdepth 2 -type f \( -name 'RSymSQCD' -o -name 'lib*.so' -o -perm -u+x -path '*/test/*' \) \
               -not -path '*/CMakeFiles/*' -not -path '*/_deps/*')
   objects=("${objects[@]:1}") # the first object is given without -object

   ignore='(/usr/|/_deps/|/test/|'"$build"')'
   "$cov" export -format=text -summary-only -instr-profile=merged.profdata "${objects[@]}" \
      -ignore-filename-regex="$ignore" > summary.json
   "$cov" show -format=html -output-dir=html -instr-profile=merged.profdata "${objects[@]}" \
      -ignore-filename-regex="$ignore" > /dev/null
   "$python3" -c '
import json, os, sys
src = sys.argv[1]
for f in json.load(open("summary.json"))["data"][0]["files"]:
    lines = f["summary"]["lines"]
    print(lines["covered"], lines["count"], os.path.relpath(f["filename"], src))
' "$src" | summarise
   echo "HTML report: $out/html/index.html"
else
   # gcov
   gcov=${GCOV:-gcov}
   rm -f -- *.gcov
   mapfile -t gcdas < <(find "$build" -name '*.gcda' -not -path '*/test/*' -not -path '*/_deps/*')
   if [ ${#gcdas[@]} -eq 0 ]; then
      echo "no coverage data in $build: configure with -DENABLE_COVERAGE=On and run the tests" >&2
      exit 1
   fi
   # -p keeps the paths in the names of the .gcov files, so files of the same name don't clash
   "$gcov" -p -r -s "$src" "${gcdas[@]}" > gcov.log 2>&1 || true
   # executed/executable lines per file ("-:" lines aren't executable, "#####" and "=====" are
   # executable lines never run)
   for f in *.gcov; do
      awk -v name="${f%.gcov}" -F: '
         $1 ~ /^ *-$/ { next }
         $1 ~ /#####|=====/ { n++; next }
         $1 ~ /^ *[0-9]+\*?$/ { n++; e++ }
         END { gsub("#", "/", name); if (n > 0) printf "%d %d %s\n", e, n, name }' "$f"
   done | summarise
   echo "annotated sources: $out/*.gcov"
fi
