![tests](https://github.com/wkotlarski/RSymSQCD/actions/workflows/test.yml/badge.svg)
![coverage](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/wkotlarski/RSymSQCD/badges/coverage-development.json)

# RSymSQCD

A C++ code for calculation of NLO (S)QCD corrections in (not only) the Minimal R-symmetric Supersymmetric Standard Model (**MRSSM**).

This code was developed as part of the ongoing research into an R-symmetric SUSY.
If you use it, please cite:

* P. Die&szlig;ner, W. Kotlarski, S. Liebschner and D. St&ouml;ckinger, **Squark production in R-symmetric SUSY with Dirac gluinos: NLO corrections**, *J. High Energ. Phys. (2017) 2017: 142* ([inspirehep](https://inspirehep.net/literature/1610032))
* C. Borschensky, F. Frisenna, W. Kotlarski, A. Kulesza and D. St&ouml;ckinger, **Squark production with R-symmetry beyond NLO at the LHC**, *J. High Energ. Phys. (2024) 2024: 151* ([inspirehep](https://inspirehep.net/literature/2758682))

## Getting started

### Prerequisites

* [boost](http://www.boost.org)
* [cmake](https://cmake.org)
* [Cuba](http://www.feynarts.de/cuba)
* for the one-loop integrals, at least one of
  * [Collier](https://collier.hepforge.org) and a Fortran compiler (**recommended**, see [below](#collier-or-looptools))
  * [LoopTools](http://www.feynarts.de/looptools)
* [LHAPDF](https://lhapdf.hepforge.org)
* Threading Building Blocks
* [nlohmann_json](https://github.com/nlohmann/json), [spdlog](https://github.com/gabime/spdlog) and [fmt](https://fmt.dev)
* [GoogleTest](https://github.com/google/googletest), Ruby and CMake >= 3.19, only for the tests

Some of those dependencies are usually available in the repository of your Linux distribution.
On Ubuntu, they can be installed as
```console
sudo apt install -y nlohmann-json3-dev libspdlog-dev libboost-program-options-dev libtbb-dev
```
Cuba 4.2.2 doesn't compile as C23, the default of GCC >= 15; there, configure it with
```console
CFLAGS="-O3 -fPIC -std=gnu17" ./configure
```
LoopTools, if you use it, has to be compiled in position independent mode
```console
FFLAGS="-O3 -fPIC" ./configure
```

### Building RSymSQCD

To compile RSymSQCD you need a C++20 compiler: g++ >= 10 or clang >= 10.
With g++ or libstdc++ 9 and 10 use Threading Building Blocks 2020, newer versions don't work with their parallel algorithms.

For example, with Collier:
```console
cmake -Bbuild -DCUBA_ROOT=YOUR_CUBA_LOCATION/Cuba-4.2.2 -DLHAPDF_ROOT=YOUR_LHAPDF_LOCATION/LHAPDF -DCOLLIER_ROOT=YOUR_COLLIER_LOCATION/COLLIER-1.2.10
cmake --build build
```
or with LoopTools:
```console
cmake -Bbuild -DCUBA_ROOT=YOUR_CUBA_LOCATION/Cuba-4.2.2 -DLHAPDF_ROOT=YOUR_LHAPDF_LOCATION/LHAPDF -DLOOPTOOLS_ROOT=YOUR_LT_LOCATION/LoopTools-2.16
cmake --build build
```
Add e.g. `-j 8` to the second command to compile in parallel; this needs up to 1 GB of memory per job.

The following CMake variables can be set with `-D<variable>=<value>`, in addition to the standard ones such as `CMAKE_CXX_COMPILER`:

| Variable | Default | Meaning |
| --- | --- | --- |
| `CUBA_ROOT` | | installation directory of Cuba |
| `LHAPDF_ROOT` | | installation directory of LHAPDF |
| `ENABLE_COLLIER` | `AUTO` | build in Collier (recommended; needs a Fortran compiler): `AUTO`, `ON` or `OFF`, see below |
| `COLLIER_ROOT` | | installation directory of Collier |
| `ENABLE_LOOPTOOLS` | `AUTO` | build in LoopTools: `AUTO`, `ON` or `OFF`, see below |
| `LOOPTOOLS_ROOT` | | installation directory of LoopTools |
| `CMAKE_BUILD_TYPE` | `Release` | build type: `Release` (`-O3`), `RelWithDebInfo` (`-O2` and debugging symbols) or `Debug` (`-O1`, debugging symbols and more compiler warnings, for development) |
| `OPTIMIZE_FOR_NATIVE` | `OFF` | add `-march=native` (only in `Release` builds): 7 to 15 % faster in our tests, but the program may not run on other CPUs |
| `ENABLE_TESTS` | `OFF` | build the tests |
| `ENABLE_COVERAGE` | `OFF` | for developers: measure the test coverage (Clang or GCC) |
| `ENABLE_WERROR` | `OFF` | for developers: more warnings, treated as errors |

The directories are needed only for libraries that aren't in a standard location, and can also be set as environment variables of the same names.

By default (`AUTO`) RSymSQCD is built with each of the two libraries for the one-loop integrals, Collier and LoopTools, that is found; at least one is needed.
If `COLLIER_ROOT` or `LOOPTOOLS_ROOT` is set, that library has to be there, otherwise CMake stops with an error.
`ON` always requires the library, `OFF` never uses it, even if its directory is given.

#### Collier or LoopTools?

We recommend Collier for the one-loop integrals:
* it is faster: the virtual part takes 15 to 40 % less CPU time than with LoopTools;
* it is stable for very heavy sgluons: for MRSSM gluino pairs with m_O above about 30 gluino masses LoopTools' integrals lose their accuracy and the integration doesn't finish.

Otherwise both give the same results. Collier has to be compiled with `-fPIC`, as its own CMake build does.
If both libraries are built in, Collier is the default, and `loop_library = LoopTools` or `Collier` in the `[technical]` section of the run card selects one of them, e.g. to compare them.

The tests (`-DENABLE_TESTS=On`, then `ctest --test-dir build`) and the programs that generated the matrix elements (`ancillary`) are in the git repository only, not in the release tarballs.

### Running RSymSQCD

The input is a run card. `run_card.ini` is a template with the models, the main processes and all settings, explained in its comments: copy it, uncomment the model and the process you want, and set the masses and scales. As it is, it calculates squark-antisquark production in the MRSSM at NLO:
```console
build/RSymSQCD run_card.ini
```
This prints the cross section of each partonic channel and the total in fb. With `-o NAME` the results are also written to `NAME.json` (an existing file is overwritten).
The PDF set of the card (here `MSHT20nlo_as118`) has to be installed, e.g. with `lhapdf install MSHT20nlo_as118`. The calculation uses 5 light flavours.

The processes are:

| `process` | Final state | Models |
| --- | --- | --- |
| `pp_sqLsqR`, `pp_sqLsqR+cc` | ${\tilde{q}_L \tilde{q}_R}$, without and with the charge conjugate | MRSSM |
| `pp_sqsq+cc` | ${\tilde{q} \tilde{q}}$ and the charge conjugate | MSSM |
| `pp_sqsqdagger` | ${\tilde{q} \tilde{q}^\dagger}$ | MRSSM, MSSM |
| `pp_sqgl+cc` | ${\tilde{q} \tilde{g}}$ and the charge conjugate (no DR at NLO unless the masses are equal) | MRSSM, MSSM |
| `pp_glglbar` | Dirac gluino pair | MRSSM |
| `pp_glgl` | Majorana gluino pair | MSSM |
| `pp_OO` | sgluon pair (MRSSM: pseudoscalar sgluons) | MRSSM, Sgluons |

`build/RSymSQCD --help` lists all options. The most useful ones:

* `--set section.key=value` overrides an entry of the card, e.g. `--set masses.gluino=2500` (can be repeated)
* `--precision hard=5` increases the accuracy of the hard real emission, which has the largest error (default 4). The number n stands for the accuracy 10⁻ⁿ of this part, not of the cross section: the hard and the soft + collinear part largely cancel, so the accuracy of the cross section is lower (by a factor of about 9 for `run_card.ini`, where the default gives 0.06 %). The errors printed after ± take this into account.
* `-` in place of the run card reads it from the standard input, e.g. `RSymSQCD - < run_card.ini`
* `--subprocess=NAME` calculates one partonic channel; `--list-subprocesses` prints their names

The program uses all cores. The environment variable `CUBACORES` limits the number of processes for the Born, virtual and soft + collinear parts, but not the threads of the hard real emission.

### On-shell squarks and gluinos

In the real emission an intermediate gluino or squark can go on shell, e.g. ${u g \to \tilde{u}_L \bar{\tilde{g}}}$ with ${\bar{\tilde{g}} \to \tilde{u}_R \bar{u}}$ (MRSSM) for a gluino heavier than the squarks. That is another process, squark-gluino production with a decay, and has to be taken out. By default this is done by diagram subtraction (`scheme = DS`), where `width_over_mass` = $\Gamma/m$ regulates the resonance; the results should not depend on it as long as it is small. The alternative is diagram removal (`scheme = DR`), which leaves out the resonant diagrams and has no such parameter, but isn't available for all channels. The two differ by the interference with the resonant diagrams, which is a difference between schemes, not an error. The program says at the start whether a particle can go on shell and which scheme it uses.

### Output

The results of each partonic channel (subprocess) are printed when it is finished, followed by their sum and the total cross section, e.g. for `run_card.ini` and `--precision hard=3`:
```
Results for subprocess gg->sqsq*(+g) [fb]
-----------------------------------------------
               Born:  4.181430724e-03 ± 2.2e-11
            Virtual:  3.720229983e-04 ± 4.9e-09
   Soft + collinear: -7.609788885e-02 ± 3.9e-10
Hard, non-collinear:  7.971293476e-02 ± 3.9e-05
-----------------------------------------------
                Sum:  8.168499629e-03 ± 3.9e-05

...

Total cross section [fb]
---------------------------------
    LO:  9.43061574e-03 ± 2.4e-10
   NLO:  1.48375707e-02 ± 4.5e-05
NLO/LO:  1.57334060e+00 ± 4.7e-03
```
The parts are the Born cross section, the virtual corrections, the real emission in the soft and collinear regions (with the counterterms of the PDFs) and the hard, non-collinear rest of it. The last two depend on the cuts `delta_s` and `delta_c` and largely cancel; only their sum is meaningful. Every value in a block has the same number of digits; the error (of the numerical integration only) tells how many of them are significant.

### Scale and PDF uncertainties

The renormalisation and the factorisation scale can be varied in the same run, separately, in the optional section `[uncertainties]` of the run card (by default nothing is varied):
```
[uncertainties]
mu_r = 3
mu_f = 1/2, 1, 2
```
Each entry is an odd number n of factors between 1/2 and 2 (3: 1/2, 1, 2; 5: also 1/√2 and √2) or a list of factors, which multiply `mu_r` and `mu_f` of `[collider]`. The largest deviations from the central cross section are printed, for the example above
```
Scale uncertainty of the total cross section [%]
muR times 0.5, 1, 2
muF times 0.5, 1, 2
9-point: all combinations of muR and muF
7-point: only those whose factors differ by at most 2
---------------------------------------------
                    LO              NLO
        muR:  +15.36  -12.46    +7.96   -7.56
        muF:  +24.03  -17.97    +8.02   -7.66
    9-point:  +43.09  -28.19   +14.06  -15.73
    7-point:  +43.09  -28.19   +14.06  -15.73
```
The last two lines are printed if both scales are varied:
* `9-point` takes all combinations of the factors;
* `7-point` leaves out those where the factors of μ_R and μ_F differ by more than 2, here (1/2, 2) and (2, 1/2), as they would bring in large logarithms of μ_R/μ_F that say little about the missing higher orders ([arXiv:0804.2800](https://arxiv.org/abs/0804.2800)). For other factors than 1/2, 1, 2 the numbers of points are different, e.g. 25 and 19 for 5 factors of each scale.

The variation of `mu_r` costs no time; two more values of `mu_f` take about 13 % more CPU time for `run_card.ini`. The central results don't change.

`pdf = yes` in the same section calculates the PDF uncertainty from all members of the PDF set, with the prescription of the set (LHAPDF: Hessian, symmetric Hessian or replicas; also with a separate α_s uncertainty for sets that have members for it), for a confidence level of 68 %. The 65 members of MSHT20 take about 4 times the CPU time of the plain run for `run_card.ini`.

If scales are varied too, the sum of both uncertainties follows:
```
PDF uncertainty of the total cross section [%]
MSHT20nlo_as118, 65 members (hessian), 68% CL
---------------------------------------------
                    LO              NLO
        PDF:  +16.95  -12.39   +17.62  -12.87

Scale (7-point) and PDF uncertainty added linearly [%]
---------------------------------------------
                    LO              NLO
scale + PDF:  +60.03  -40.58   +31.68  -28.60
```
The scale uncertainty (7-point, or that of the only scale varied) and the PDF uncertainty (with α_s, if the set has it) are added linearly, separately for the upper and the lower one. This is the prescription of NNLL-fast ([arXiv:1607.07741](https://arxiv.org/abs/1607.07741)). It doesn't treat the scale uncertainty as a statistical error, and is more conservative than a sum in quadrature, which is also used ([arXiv:1407.5066](https://arxiv.org/abs/1407.5066)). The PDF uncertainty is that at the central scales. As the parts are always printed too, they can be combined in another way.

The JSON file (option `-o NAME`) has the same numbers in full precision and what is needed to repeat the run:

* `totals`: `LO`, `NLO` and `K` = NLO/LO, each with `res` (the value) and `err` (its error)
* `cross sections`: the same for `born`, `virt` (virtual), `sc` (soft + collinear) and `hard` (hard, non-collinear) of every channel, and `id`, its name for `--subprocess`
* `uncertainties` (if asked for): under `pdf` the cross sections for all members of the PDF set (the central one first) and the relative uncertainty; under `scale` the factors, and at LO and NLO the cross section for each pair of them (rows: `mu_r`, columns: `mu_f`), from which other prescriptions, such as the 7-point one, can be calculated, and the relative envelopes
* `card`, `settings`, `technical parameters`, `program`, `date`: the run card as read, the accuracies, cuts and scheme, and the version of the program
* `units`: the unit of the cross sections, fb

## Models

* MRSSM
* MSSM
* SM + colour octet scalar

## Further reading

* [Source layout, models and channels](doc/overview.md)
* [Integration: phase-space slicing, luminosities, accuracy](doc/integration.md)
* [On-shell squarks and gluinos: diagram subtraction and removal](doc/resonances.md)
* [Matrix elements: conventions, loop libraries, generators](doc/matrix_elements.md)
* [Adding a process](doc/adding_a_process.md)
* [Tests and comparisons with other programs](doc/testing.md)

## Authors
Wojciech Kotlarski

Former author: Sebastian Liebschner


## Licence
This code is distributed under the terms of GPL3 licence.

## Acknowledgments

The code includes the $\text{Li}_2$ function from [polylogarithm](https://github.com/Expander/polylogarithm) package by Alexander Voigt, distributed under the [MIT licence](src/LICENSE.polylogarithm).
