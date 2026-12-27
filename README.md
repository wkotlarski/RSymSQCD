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

To compile RSymSQCD you need a C++20 compiler: g++ >= 10 or clang >= 10.
With g++ or libstdc++ 9 and 10 use Threading Building Blocks 2020, newer versions don't work with their parallel algorithms.

Location of `LoopTools`, `Cuba` and `LHAPDF` can be passed to cmake via `LT_PREFIX`, `CUBA_PREFIX` and `LHAPDF6_ROOT_DIR` variables

Example:
```console
cmake -Bbuild -DCUBA_PREFIX=YOUR_CUBA_LOCATION/Cuba-4.2.2 -DLT_PREFIX=YOUR_LT_LOCATION/LoopTools-2.16 -DLHAPDF6_ROOT_DIR=YOUR_LHAPDF_LOCATION/LHAPDF
cmake --build build
```

There is one project specific CMake variable: `OPTIMIZE_FOR_NATIVE` which enables (default is `OFF`) CPU specific optimizations (`-march=native`).
Use it if you plan to run the code on the same (or reasonably similar) machine as the one you are compiling it on.

`-DENABLE_COLLIER=On -DCOLLIER_PREFIX=YOUR_COLLIER_LOCATION/COLLIER-1.2.10` builds in Collier (compiled with `-fPIC`, as by its own CMake build) as an alternative to LoopTools: it is then the default; `loop_library = LoopTools` or `Collier` in the `[technical]` section of the run card selects one of them. Collier is faster and stable for very heavy sgluons (gluino pairs at m_O of 100 gluino masses and more), where LoopTools fails.
Both give the same results.

The tests (`-DENABLE_TESTS=On`, then `ctest --test-dir build`) and the programs that generated the matrix elements (`ancillary`) are in the git repository only, not in the release tarballs.

### Running RSymSQCD

The input is a run card. `run_card.ini` is a template with all models, processes and settings, explained in its comments: copy it, uncomment the model and the process you want, and set the masses and scales. As it is, it calculates squark-antisquark production in the MRSSM at NLO:
```console
build/RSymSQCD run_card.ini
```
This prints the cross section of each partonic channel and the total in fb, and writes them to `run_card.json` in the current directory (an existing file is overwritten; `-o NAME` changes the name to `NAME.json`).
The PDF set of the card (here `MSHT20nlo_as118`) has to be installed, e.g. with `lhapdf install MSHT20nlo_as118`. The calculation uses 5 light flavours.

The processes are:

| `process` | Final state | Models |
| --- | --- | --- |
| `pp_suLsuR` | ${\tilde{u}_L \tilde{u}_R}$ | MRSSM, MSSM |
| `pp_susu` | ${\tilde{u}_L \tilde{u}_L}$, ${\tilde{u}_R \tilde{u}_R}$, ${\tilde{u}_L \tilde{u}_R}$ | MSSM |
| `pp_sqLsqR`, `pp_sqLsqR+cc` | ${\tilde{q}_L \tilde{q}_R}$, without and with the charge conjugate | MRSSM |
| `pp_sqsq+cc` | ${\tilde{q} \tilde{q}}$ and the charge conjugate | MSSM |
| `pp_suLsuLdagger` | ${\tilde{u}_L \tilde{u}_L^\dagger}$ | MRSSM, MSSM |
| `pp_sqsqdagger` | ${\tilde{q} \tilde{q}^\dagger}$ | MRSSM, MSSM |
| `pp_sqgl+cc` | ${\tilde{q} \tilde{g}}$ and the charge conjugate (no DR at NLO unless the masses are equal) | MRSSM, MSSM |
| `pp_glglbar` | Dirac gluino pair | MRSSM |
| `pp_glgl` | Majorana gluino pair | MSSM |
| `pp_OO` | sgluon pair (MRSSM: pseudoscalar sgluons) | MRSSM, Sgluons |

`build/RSymSQCD --help` lists all options. The most useful ones:

* `--set section.key=value` overrides an entry of the card, e.g. `--set masses.gluino=2500` (can be repeated)
* `--precision hard=5` increases the accuracy of the hard real emission, which has the largest error (default 4)
* `-` in place of the run card reads it from the standard input, e.g. `RSymSQCD - < run_card.ini`; the results then go to `stdin.json` unless `-o NAME` is given
* `--subprocess=NAME` calculates one partonic channel; `--list-subprocesses` prints their names

The program uses all cores. The environment variable `CUBACORES` limits the number of processes for the Born, virtual and soft + collinear parts, but not the threads of the hard real emission.

### On-shell squarks and gluinos

In the real emission an intermediate gluino or squark can go on shell, e.g. ${u g \to \tilde{u}_L \bar{\tilde{g}}}$ with ${\bar{\tilde{g}} \to \tilde{u}_R \bar{u}}$ (MRSSM) for a gluino heavier than the squarks. That is another process, squark-gluino production with a decay, and has to be taken out. By default this is done by diagram subtraction (`scheme = DS`), where `width_over_mass` = $\Gamma/m$ regulates the resonance; the results should not depend on it as long as it is small. The alternative is diagram removal (`scheme = DR`), which leaves out the resonant diagrams and has no such parameter, but isn't available for all channels. The two differ by the interference with the resonant diagrams, which is a difference between schemes, not an error. The program says at the start whether a particle can go on shell and which scheme it uses.

### Output

The results of each partonic channel (subprocess) are printed when it is finished, followed by their sum and the total cross section, e.g. for `process = pp_suLsuR` in `run_card.ini` and `--precision hard=3`:
```
Results for subprocess uu->suLsuR(+g) [fb]
----------------------------------------------
               Born:  3.86016185e-02 ± 1.2e-08
            Virtual:  1.42394707e-02 ± 2.9e-09
   Soft + collinear: -3.31624340e-01 ± 1.1e-07
Hard, non-collinear:  3.42054099e-01 ± 1.9e-04
----------------------------------------------
                Sum:  6.32708485e-02 ± 1.9e-04

...

Total cross section [fb]
--------------------------------
    LO:  3.8601619e-02 ± 1.2e-08
   NLO:  6.3159248e-02 ± 1.9e-04
NLO/LO:  1.6361813e+00 ± 4.9e-03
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
---------------------------------------------
                          LO              NLO
        muR:  +15.36  -12.46    +8.57   -7.97
        muF:  +17.49  -14.00    +6.60   -5.96
muR and muF:  +35.53  -24.72   +14.07  -14.27
```
where the last line, printed if both are varied, takes all combinations of the factors. The variation of `mu_r` costs no time; two more values of `mu_f` take about 15 % more CPU time for `run_card.ini`. The central results don't change.

`pdf = yes` in the same section calculates the PDF uncertainty from all members of the PDF set, with the prescription of the set (LHAPDF: Hessian, symmetric Hessian or replicas; also with a separate α_s uncertainty for sets that have members for it), for a confidence level of 68 %. It is printed separately; how to combine it with the scale uncertainty is up to you. The 65 members of MSHT20 take about 4 times the CPU time of the plain run for `run_card.ini`.

The JSON file has the same numbers in full precision and what is needed to repeat the run:

* `totals`: `LO`, `NLO` and `K` = NLO/LO, each with `res` (the value) and `err` (its error)
* `cross sections`: the same for `tree` (Born), `virtual`, `SC` (soft + collinear) and `HnonC` (hard, non-collinear) of every channel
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
Wojciech Kotlarski and Sebastian Liebschner


## Licence
This code is distributed under the terms of GPL3 licence.

## Acknowledgments

The code includes the $\text{Li}_2$ function from [polylogarithm](https://github.com/Expander/polylogarithm) package by Alexander Voigt.
