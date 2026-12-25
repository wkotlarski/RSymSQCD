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

Some of those dependencies are usually avaliable in the repository of your linux distribution.
On Ubuntu, they can be installed as
```console
sudo apt install -y nlohmann-json3-dev libspdlog-dev libboost-program-options-dev libtbb-dev
```
LoopTools has to be compiled in position independent mode
```console
FFLAGS="-O3 -fPIC" ./configure
```

### Bulding RSymSQCD

To compile RSymSQCD you need a C++17 compiler (icpc, g++ >= 7.1 or clang >= 5.0).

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
