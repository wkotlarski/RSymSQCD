#!/usr/bin/env bash
# Line coverage of the sources by the tests, from the gcov data of a build configured with
# -DENABLE_COVERAGE=On (GCC). Run the tests first (ctest --test-dir <build>), then
#
#   utils/coverage.sh <build directory> [<output directory>]
#
# prints the line coverage per source file of src/ and include/ (generated matrix elements
# summarised per model directory) and leaves the annotated *.gcov files in the output directory
# (default <build directory>/coverage). Run ctest with -j1 or a few jobs: the forked integrator
# processes all merge into the same .gcda files.

set -euo pipefail

build=$(realpath "${1:?usage: $0 <build directory> [<output directory>]}")
out=$(realpath -m "${2:-$build/coverage}")
src=$(realpath "$(dirname "$0")/..")
gcov=${GCOV:-gcov}

mkdir -p "$out"
cd "$out"
rm -f -- *.gcov

mapfile -t gcdas < <(find "$build" -name '*.gcda' -not -path '*/test/*' -not -path '*/_deps/*')
if [ ${#gcdas[@]} -eq 0 ]; then
   echo "no .gcda files in $build: configure with -DENABLE_COVERAGE=On (GCC) and run the tests" >&2
   exit 1
fi

# -p keeps the paths in the names of the .gcov files, so files of the same name don't clash
"$gcov" -p -r -s "$src" "${gcdas[@]}" > gcov.log 2>&1 || true

# sum executed/executable lines per file from the .gcov files ("-:" lines aren't executable,
# "#####" and "=====" are executable lines never run)
for f in *.gcov; do
   awk -v f="$f" -F: '
      $1 ~ /^ *-$/ { next }
      $1 ~ /#####|=====/ { n++; next }
      $1 ~ /^ *[0-9]+\*?$/ { n++; e++ }
      END { if (n > 0) printf "%d %d %s\n", e, n, f }' "$f"
done | sort -k3 > lines.txt

python3=${PYTHON:-python3}
"$python3" - "$src" <<'PY'
import collections, sys
src = sys.argv[1]
rows = collections.OrderedDict()
for line in open('lines.txt'):
    e, n, f = line.split(maxsplit=2)
    name = f.strip()[:-len('.gcov')].replace('#', '/')
    if not (name.startswith('src/') or name.startswith('include/')):
        continue
    parts = name.split('/')
    # generated matrix elements: one row per model
    if len(parts) > 3 and parts[1] == 'models' and parts[3].startswith(parts[2].lower() + '_'):
        name = '/'.join(parts[:3]) + '/<generated matrix elements>'
    r = rows.setdefault(name, [0, 0])
    r[0] += int(e); r[1] += int(n)
te = sum(r[0] for r in rows.values()); tn = sum(r[1] for r in rows.values())
w = max(map(len, rows)) if rows else 10
for name, (e, n) in sorted(rows.items()):
    print(f'{name:<{w}} {e:>7} / {n:<7} {100*e/n:6.1f} %')
print(f'{"total":<{w}} {te:>7} / {tn:<7} {100*te/tn if tn else 0:6.1f} %')
PY
echo "annotated sources: $out/*.gcov"
