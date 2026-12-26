#!/usr/bin/env python3
"""Declarations of the generated matrix elements of a model.

Usage: model_declarations.py <model> <dir> [--cmake]

Reads the generated files <dir>/<model lower case>_*.cpp, which define member
functions `double <Model>::matrix...(...) const {` (matrixCorrelated_* return
std::array<double, 3>), and prints their
declarations for the class in include/models/<Model>.hpp, grouped by kind
(Born, correlated Born, virtual, soft, hard), or with --cmake the file list for
src/models/<Model>/matrix_elements.cmake.
"""

import pathlib
import re
import sys


def split_params(params):
    """Splits a parameter list at the commas outside of angle brackets."""
    out, depth, cur = [], 0, ""
    for c in params:
        if c == "<":
            depth += 1
        elif c == ">":
            depth -= 1
        if c == "," and depth == 0:
            out.append(cur)
            cur = ""
        else:
            cur += c
    if cur.strip():
        out.append(cur)
    return out


def param_type(param):
    """The type of a parameter declaration: without the name and top-level const."""
    p = " ".join(param.split())
    p = re.sub(r"\s*&?\s*\w+$", lambda m: "&" if "&" in m.group(0) else "", p)
    p = re.sub(r"^const\s+(double|int)$", r"\1", p)
    p = p.replace(" const&", " const&").replace("const &", "const&")
    return p.strip()


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    model, directory = sys.argv[1], pathlib.Path(sys.argv[2])
    files = sorted(directory.glob(model.lower() + "_*.cpp"))
    if "--cmake" in sys.argv[3:]:
        for f in files:
            print("   " + f.name)
        return
    pattern = re.compile(r"(double|std::array<double, 3>)\s+" + model + r"::(\w+)\s*\((.*?)\)\s*const\s*\{", re.S)
    decls = {}
    for f in files:
        for result, name, params in pattern.findall(f.read_text()):
            types = ", ".join(param_type(p) for p in split_params(params))
            decls[name] = f"{result} {name}({types}) const;"
    for kind in ("matrixTree_", "matrixCorrelated_", "matrixPolarisation_", "matrixVirt_", "matrixSoft_", "matrixHard_"):
        names = sorted(n for n in decls if n.startswith(kind))
        if names:
            print(f"   // {kind[:-1]}")
            for n in names:
                print("   " + decls[n])


if __name__ == "__main__":
    main()
