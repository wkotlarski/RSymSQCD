# Adding a process

## Steps

1. **Generators.** Add the process to the `Switch` in `generate_virt.wl`, `generate_soft_eikonal.wl` and `generate_hard.wl`: particles, file name, averages over
   colours and spins, symmetry factor, helicity factor of external fermions, and the masses.
2. **Matrix elements.** Run the scripts ([matrix_elements.md](matrix_elements.md)), copy the files to `src/models/<Model>/`, list them in `matrix_elements.cmake` and
   declare the functions in `include/models/<Model>.hpp` (`model_declarations.py` writes the declarations).
3. **Channels.** Write the channel list: one entry per initial state, including the channels that start with the real emission. Add the correlated Borns to
   `src/models/<Model>/correlated_borns.cpp`; `test/dipole_limits.cpp` checks them and the flags `swapped`. Check the flavour weights
   ([overview.md](overview.md#flavour-weights)). Select the list in `src/main.cpp`.
4. **Run card.** Add the process to `run_card.ini`, with its models in brackets; `test/template_card.rb` tests every line.
5. **Tests.** Add a card to `test/run_cards`, a reference result to `test/ref_outputs` and both to the tables in `test/CMakeLists.txt`; add the matrix elements to
   the unit tests.
6. **Documentation.** The table of processes in the README, and the comparisons in `VALIDATION.md`.

## Checks, in this order

Each one finds errors that the later ones would only show as a wrong number.

1. **Born and real emission** at phase-space points against MadGraph standalone.
2. **Pole cancellation** at many phase-space points.
3. **Finite part of the virtual** against an independent program (MadLoop, GoSam). Poles don't test the finite parts of the counterterms; see the squark mass
   in [matrix_elements.md](matrix_elements.md#renormalisation).
4. **Cutoffs.** The cross section must not depend on δ_S and δ_C within the errors, over a few orders of magnitude.
5. **Diagram subtraction.** Stable at order Γ/m, and continuous where the resonance opens.
6. **Total cross section**, and each channel, against another NLO program.

If a difference remains, find its cause. Small ones have been real bugs more than once, here and in the other programs.
