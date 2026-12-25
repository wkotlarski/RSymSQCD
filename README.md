![tests](https://github.com/wkotlarski/RSymSQCD/actions/workflows/test.yml/badge.svg)
![coverage](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/wkotlarski/RSymSQCD/badges/coverage-development.json)

# RSymSQCD

A C++ code for calculation of NLO (S)QCD corrections in (not only) the Minimal R-symmetric Supersymmetric Standard Model (**MRSSM**).

This code was developed as part of the ongoing research into an R-symmetric SUSY.
If you use it, please cite:

* P. Die&szlig;ner, W. Kotlarski, S. Liebschner and D. St&ouml;ckinger, **Squark production in R-symmetric SUSY with Dirac gluinos: NLO corrections**, *J. High Energ. Phys. (2017) 2017: 142* ([inspirehep](https://inspirehep.net/literature/1610032))
* C. Borschensky, F. Frisenna, W. Kotlarski, A. Kulesza and D. St&ouml;ckinger, **Squark production with R-symmetry beyond NLO at the LHC**, ([inspirehep](https://inspirehep.net/literature/2758682))

## Getting started

### Prerequisites

* [boost](http://www.boost.org)
* [cmake](https://cmake.org)
* [Cuba](http://www.feynarts.de/cuba)
* [LoopTools](http://www.feynarts.de/looptools)
* optionally [Collier](https://collier.hepforge.org) and a Fortran compiler, as an alternative to LoopTools for the one-loop integrals
* [LHAPDF](https://lhapdf.hepforge.org)
* Threading Building Blocks
* [nlohmann_json](https://github.com/nlohmann/json), [spdlog](https://github.com/gabime/spdlog) and [fmt](https://fmt.dev)
* [GoogleTest](https://github.com/google/googletest) and Ruby, only for the tests

Some of those dependencies are usually available in the repository of your Linux distribution.
On Ubuntu, they can be installed as
```console
sudo apt install -y nlohmann-json3-dev libspdlog-dev libboost-program-options-dev libtbb-dev
```
LoopTools has to be compiled in position independent mode
```console
FFLAGS="-O3 -fPIC" ./configure
```

### Building RSymSQCD

To compile RSymSQCD you need a C++20 compiler: g++ >= 9 or clang >= 10.
With g++ or libstdc++ 9 and 10 use Threading Building Blocks 2020, newer versions don't work with their parallel algorithms.

Location of `LoopTools`, `Cuba` and `LHAPDF` can be passed to cmake via `LT_PREFIX`, `CUBA_PREFIX` and `LHAPDF6_ROOT_DIR` variables

Example:
```console
cmake -Bbuild -DCUBA_PREFIX=YOUR_CUBA_LOCATION/Cuba-4.2.2 -DLT_PREFIX=YOUR_LT_LOCATION/LoopTools-2.16 -DLHAPDF6_ROOT_DIR=YOUR_LHAPDF_LOCATION/LHAPDF
cmake --build build
```

There is one project specific CMake variable: `OPTIMIZE_FOR_NATIVE` which enables (default is `OFF`) CPU specific optimizations (`-march=native` on GCC or Clang and `-xHost` on Intel).
Use it if you plan to run the code on the same (or reasonably similar) machine as the one you are compiling it on.

`-DENABLE_COLLIER=On -DCOLLIER_PREFIX=YOUR_COLLIER_LOCATION/COLLIER-1.2.10` builds in Collier (compiled with `-fPIC`, as by its own CMake build) as an alternative to LoopTools: it is then the default; `loop_library = LoopTools` or `Collier` in the `[technical]` section of the run card selects one of them. Collier is faster and stable for very heavy sgluons (gluino pairs at m_O of 100 gluino masses and more), where LoopTools fails.
Both give the same results.

The tests (`-DENABLE_TESTS=On`, then `ctest --test-dir build`) and the programs that generated the matrix elements (`ancillary`) are in the git repository only, not in the release tarballs.

### Running RSymSQCD

The input is a run card. Examples for every process are in `run_cards`:
```console
build/RSymSQCD run_cards/MRSSM/pp_suLsuR/pp_suLsuR_BMP1.ini
```
This prints the cross section of each partonic channel and the total in fb, and writes them to `pp_suLsuR_BMP1.json` in the current directory (an existing file is overwritten; `--json-outputfile-name=NAME` changes the name to `NAME.json`).
The PDF set of the card (here `MMHT2014nlo68cl`) has to be installed, e.g. with `lhapdf install MMHT2014nlo68cl`. The calculation uses 5 light flavours.

A run card looks like this:
```ini
# masses and scales in GeV

[collider]
sqrt_s = 13e+3
# LHAPDF name
pdf = MMHT2014nlo68cl
mu_r = 1.5e+3
mu_f = 1.5e+3

[process]
# MRSSM, MSSM or Sgluons
model = MRSSM
process = pp_suLsuR
# LO or NLO
order = NLO

# MSSM: without pseudoscalar_sgluon; Sgluons: only sgluon and top
[masses]
squarks = 1.5e+3
gluino = 2e+3
top = 172
pseudoscalar_sgluon = 5e+3

# this section is optional
[technical]
# soft and collinear cuts, delta_c << delta_s
delta_s = 1e-5
delta_c = 1e-6
# on-shell squark or gluino in the real emission: diagram removal (DR, the
# default) or diagram subtraction (DS) with the regulator width_over_mass
scheme = DS
width_over_mass = 1e-2
```
Comments need lines of their own.

| `process` | Final state | Models |
| --- | --- | --- |
| `pp_suLsuR` | ũL ũR | MRSSM, MSSM |
| `pp_susu` | ũL ũL, ũR ũR, ũL ũR | MSSM |
| `pp_sqLsqR`, `pp_sqLsqR+cc` | q̃L q̃R, without and with the charge conjugate | MRSSM |
| `pp_sqsq+cc` | q̃ q̃ and the charge conjugate | MSSM |
| `pp_suLsuLdagger` | ũL ũL* | MRSSM, MSSM |
| `pp_sqsqdagger` | q̃ q̃* | MRSSM, MSSM |
| `pp_sqgl+cc` | q̃ g̃ and the charge conjugate (no DR at NLO unless the masses are equal) | MRSSM, MSSM |
| `pp_glglbar` | Dirac gluino pair | MRSSM |
| `pp_glgl` | Majorana gluino pair | MSSM |
| `pp_OO` | sgluon pair (MRSSM: pseudoscalar sgluons) | MRSSM, Sgluons |

`build/RSymSQCD --help` lists all options. The most useful ones:

* `--set section.key=value` overrides an entry of the card, e.g. `--set masses.gluino=2500` (can be repeated)
* `--precision-hard=5` increases the accuracy of the hard real emission, which has the largest error (default 4)
* `--subprocess=NAME` calculates one partonic channel; `--list-subprocesses` prints their names

The program uses all cores. The environment variable `CUBACORES` limits the number of processes for the Born, virtual and soft + collinear parts, but not the threads of the hard real emission.


## Models

* MRSSM
* MSSM
* SM + colour octet scalar

## Authors
Wojciech Kotlarski and Sebastian Liebschner


## Licence
This code is distributed under the terms of GPL3 licence.

## Acknowledgments

The code includes the $Li_2$ function from [polylogarithm](https://github.com/Expander/polylogarithm) package by Alexander Voigt.
