# RSymSQCD developer documentation

How the program works inside and why it is written the way it is. To install and run it, see the
[README](../README.md); all settings are explained in [`run_card.ini`](../run_card.ini) and by `RSymSQCD --help`. The comparisons with other
programs, with their numbers, are in [`VALIDATION.md`](../VALIDATION.md).

| File | Content |
| --- | --- |
| [overview.md](overview.md) | from the run card to the result: source layout, models, channels |
| [integration.md](integration.md) | the four contributions, phase-space slicing, luminosities, integrators, accuracy |
| [catani_seymour.md](catani_seymour.md) | Catani-Seymour subtraction: library, use in the program, comparison with slicing, finite width in DS |
| [resonances.md](resonances.md) | on-shell squarks and gluinos in the real emission: diagram removal and subtraction |
| [matrix_elements.md](matrix_elements.md) | conventions of the matrix elements, loop libraries, renormalisation, the generators |
| [adding_a_process.md](adding_a_process.md) | what to write and what to check for a new process |
| [testing.md](testing.md) | the test suite, reference values, comparisons with other programs |

The physics is described in arXiv:1707.04557 (squark production in the MRSSM), whose notation is used here.
