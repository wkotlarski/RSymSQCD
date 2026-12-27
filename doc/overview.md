# Overview

RSymSQCD calculates total cross sections for the production of pairs of coloured particles, p p → X₃ X₄, at LO and NLO in the strong
coupling, in the MRSSM, the MSSM and the Standard Model with a colour octet scalar.

## What happens in a run

1. `src/main.cpp` reads the options and the run card. `src/card.cpp` checks the card (`read_run_card`): unknown entries, malformed values
   and masses the model doesn't have are errors, and all problems are reported at once. The result is a `RunCard` (`include/card.hpp`),
   which also defines the defaults.
2. The model object (`MRSSM`, `MSSM` or `Sgluons`) is made from the masses. Its member functions are the matrix elements.
3. The process and the order select a *channel list*, a vector of `NLOChannel` (`include/nlo_channel.hpp`).
4. `run_channels` (`main.cpp`) integrates the channels one after the other with `integrate_channel`, which makes the integrators for the
   Born, the virtual, the soft + collinear and the hard part from the entries of the channel.
5. The results are printed (`src/utils.cpp`) and written as JSON.

## Channels

A process is data, not code. A channel is one partonic initial state with everything that is needed to integrate it:

| Member | Meaning |
| --- | --- |
| `name`, `option` | name in the output, name for `--subprocess` |
| `flav` | flavour weights `{i, j, w}`: the luminosity f_i f_j enters with the weight w (PDG codes) |
| `born`, `virt`, `soft` | matrix elements; empty for a channel that starts with the real emission |
| `kernels` | for each incoming parton the splitting kernel, the Born it factorises onto, and whether the Born has the incoming partons in the opposite order (`swapped`, for dipoles only) |
| `hard` | real-emission matrix elements: with all diagrams, for DR and for DS (see [resonances.md](resonances.md)) |

The lists are in `src/models/MRSSM/channels.cpp` and `src/models/MSSM/channels.cpp` (squark and gluino pairs) and in
`include/channel_lists.hpp` (squark + gluino and sgluon pairs, which several models share).

### Flavour weights

Quarks are massless and squarks degenerate, so the matrix elements of u, d and their squarks serve all flavours, and the weights count
what they stand for:

- the two chiralities of the squarks, if they have the same matrix element;
- the two beam orderings, where one entry stands for both;
- the flavours with the same matrix element, e.g. 2·2·4 for g q → q̃ q̃′* q′.

A charge-conjugate process has the same matrix element but other PDFs, so it needs its own entries with negative PDG codes. Only for the
initial states q q̄ and g g does CP map the conjugate process onto the same initial state.

Two relations that are easy to get wrong:

- q q̄′ → q̃ q̃′* is t-channel gluino exchange only. It needs the u d̄ matrix elements; the crossed u u → ũL ũR ones agree only at Born
  level. In contrast q q′ → q̃ q̃′ may use the u u → ũL ũR ones, also at one loop: massless quarks have no t-u interference there.
- R-symmetry allows u g → ũL g̃̄ and u g → ũR g̃ only. They have the same matrix elements: a factor 2 for L and R.

Five light flavours are built in (flavour sums, splitting functions, the gluon anomalous dimension).

## Source layout

| Path | Content |
| --- | --- |
| `src/main.cpp` | options, choice of model and process, loop over the channels, JSON output |
| `src/card.cpp` | run card |
| `include/nlo_channel.hpp`, `include/channel_lists.hpp` | channels |
| `src/uncertainties.cpp` | scale and PDF uncertainties ([integration.md](integration.md#scale-variation-and-pdf-members)) |
| `src/XSections/`, `src/quadrature.cpp`, `src/pdf_table.cpp`, `src/splitting_kernels.cpp` | integrators ([integration.md](integration.md)) |
| `libs/catani_seymour/` | library of Catani-Seymour dipoles, independent of the program |
| `src/loop_functions/` | interface to LoopTools and Collier |
| `include/models/`, `src/models/<Model>/` | models; the files `<model>_*.cpp` are generated matrix elements |
| `run_card.ini` | template run card, the only one that is distributed |
| `test/` | tests, their run cards and reference results ([testing.md](testing.md)) |
| `ancillary/` | FeynArts models and generators of the matrix elements ([matrix_elements.md](matrix_elements.md)) |

The release tarballs contain neither `test` nor `ancillary` (`.gitattributes`, `export-ignore`).

### Generated matrix elements

The generated files have no `#include`s. Those listed in `src/models/<Model>/matrix_elements.cmake` are compiled one by one, with
`src/models/<Model>/matrix_element.hpp` put in front by the compiler option `-include`; the others are included by `<Model>.cpp`. New files go
into `matrix_elements.cmake`.
