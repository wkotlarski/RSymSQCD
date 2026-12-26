# Catani-Seymour dipoles

Dipole subtraction for NLO QCD with massless incoming partons and massive final-state emitters, after Catani, Seymour (hep-ph/9605323) and
Catani, Dittmaier, Seymour, Trocsanyi (hep-ph/0201036). C++17, no dependencies but the standard library. It knows nothing about processes: the
caller supplies the colour- and spin-correlated Borns.

- `dipoles.hpp`: unintegrated dipoles in 4 dimensions and their momentum mappings;
- `integrated.hpp`: the operators I, K and P (MS-bar scheme, conventional dimensional regularisation).

Not implemented: massless final-state emitters (g → g g, g → q q̄, q → q g), decays of coloured particles, dimensional reduction, colour groups other than SU(3).

The directory is self-contained (`include`, `src`, `test`), so that it can be shared with other programs. The tests need GoogleTest and, for the
numerical integrals, Boost.Math:

    c++ -std=c++20 -O2 -Iinclude src/*.cpp test/*.cpp -lgtest -lgtest_main -o tests && ./tests

Example with a complete hadronic cross section: `ancillary/catani_seymour/pp_OO.cpp` in RSymSQCD.
