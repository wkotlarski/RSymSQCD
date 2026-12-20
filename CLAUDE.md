# RSymSQCD: notes for working on the code

NLO (S)QCD corrections to pair production of coloured particles at the LHC in the MRSSM, the MSSM and
a sgluon simplified model, with two-cutoff phase-space slicing (δS, δC; Harris–Owens, hep-ph/0102128).
Reference calculation: arXiv:1707.04557 (squark production in the MRSSM); the renormalisation
constants are collected in Sec. 4 there.

## Layout

- `src/main.cpp`: reads the INI run card, selects model and process, sets up the integrators per
  partonic channel and writes the JSON output. The squark–gluino NLO block is a generic lambda
  `squark_gluino_nlo(model, params, mes)` shared by the MRSSM and the MSSM.
- `include/XSection*.hpp`, `src/XSection*.cpp`: integrators (Born, virtual, soft+collinear (SC),
  hard non-collinear (HnonC)), with Cuba; unequal final-state masses are supported.
- `include/models/<Model>.hpp`, `src/models/<Model>/`: one class per model. The generated matrix
  elements `src/models/<Model>/<model>_*.cpp` have no includes of their own: those listed in
  `src/models/<Model>/matrix_elements.cmake` are compiled one by one with
  `src/models/<Model>/matrix_element.hpp` included in front (`-include`); the rest are
  `#include`d in `<Model>.cpp`. Add new generated files to `matrix_elements.cmake`.
- `ancillary/`: not distributed. FeynArts model files with counterterms
  (`<Model>EWSB_myRenConst.mod`) and the Mathematica generators in `ancillary/generate_MEs/`.
- `run_cards/<Model>/<process>/*.ini`, `test/` (GoogleTest unit tests; LO/NLO cross sections
  compared with `test/ref_outputs/` by `test/compare_json_outputs.rb`).

## Generating matrix elements (`ancillary/generate_MEs/`)

Run with `wolframscript -file <script> <args>` from a directory that contains the model file
`<Model>EWSB_myRenConst.mod`: FeynArts loads it from the working directory. Output goes to
`src/models/<Model>/` relative to the working directory, so copy the results into the repository.

- `generate_virt.wl <Model> <nr>`: Born and virtual (with counterterms) to O(Dminus4^2); checks
  gauge invariance and UV finiteness and prints the IR poles at a numerical point.
- `generate_soft_eikonal.wl <Model> <nr>` → `partial_fraction_soft.wl <file>` →
  `integrate_soft.wl <file-fractioned>`: soft limit from colour-correlated Borns, integrated over the
  soft region (writes `matrixSoft_*_{dp,sp,finite}`). `generate_soft2.wl` is the older route via the
  full 2→3 matrix element.
- `generate_hard.wl <Model> <nr> <NoDR|DR|DS|DRgl|DSgl>`: 2→3 real emission; DR/DS (diagram
  removal/subtraction) for an on-shell squark (s45), DRgl/DSgl for an on-shell gluino (s35).
- Process numbers differ between the scripts; see the `Switch[processNr, ...]` at their top.
- The MSSM shares the process numbers with the MRSSM: for the Majorana gluino `-F[15] -> F[15]`
  and "glbar" → "gl" in the names.
- `generate_virt.wl` distributes `Re` over sums and real factors after `Refine` and expands only
  the coefficients of the loop functions in Dminus4: `Re[...]` around sums of loop functions with
  Dminus4-dependent coefficients made `Series` run for hours (gg -> sgluon pair: 2 min now).
- Large expressions: FORM overflows MaxTermSize for gg DR in squark+gluino (not generated; the C++
  throws if DR is requested there). Unbounded `Simplify`/`FullSimplify` calls can run for hours:
  use `TimeConstraint` or numerical checks instead.
  Larger MaxTermSize (>= 30M) makes FORM fail allocating its sort buffers, and defining `eta[i] = k[j]`
  before `PolarizationSum` (so that FormCalc substitutes the gauge vectors in FORM) breaks ReadForm
  in the helicity step, leaving an empty function: keep the substitution after `PolarizationSum`.

## Conventions and pitfalls

- Flavour weights `{i, j, weight}` in the channel lists: charge-conjugate processes have the same
  matrix element but antiquark PDFs, so they need their own entries (negative PDG codes); only for
  q q̄ and g g initial states does CP map the conjugate onto the same initial state.
- `WidthOverMass` sets the widths used in diagram subtraction (DS); results must not depend on it
  at O(Γ/m).
- The MRSSM sgluons: S[25] = φ_O, the CP-even scalar, m² = m_O² + 4 m_g̃²; S[26] = σ_O, the
  pseudoscalar, m = m_O. In counterterm names (`dZPOc1`, `dZSOc1`) P/S stand for φ/σ, not for
  pseudoscalar/scalar.
- In the MRSSM generators the sgluon-pair process numbers (virt 14/15, eik 26/27, hard 26-29) are
  shared with the simplified model and mapped to σ_O (S[25] -> S[26], names "sigmaOsigmaO"). At tree
  level σ_O couples like the simplified model's octet, so the Born and real emission equal it with
  m_O -> m_σ, and the virtual approaches it for heavy gluino and squarks (a useful check).
- q q̄′ -> q̃ q̃′* is t-channel gluino exchange only (crossing of q q̃ scattering): use the u d̄ MEs
  (process 16/28/30/31), not the uu -> ũL ũR ones, which agree only at Born level.
- In the model files `dMGl1` is δm_g̃ (mass dimension 1) and `dMO21` is δm² (dimension 2).
  The φ_O mass isn't a parameter of its own: its mass counterterm is δm_O² + 8 m_g̃ δm_g̃ (m_O, m_g̃
  on shell), which has the UV divergence of the on-shell δm_φ² but not its finite part.
- The virtuals are CDR (`Dimension->0`): the Born and the colour-correlated Borns have O(D-4)
  parts, and the soft (generate_soft_eikonal) and collinear (`XSection_SC`) pieces use them
  consistently. One-loop programs (GoSam, MadLoop, OpenLoops) return the finite part normalised to
  the 4-dimensional Born; mapping ours onto it with the total Born's O(eps) part only is exact only
  when all colour correlators have the same O(eps)/O(1) ratio. For a direct comparison generate
  the virtual with `HelicityME[Dimension->4]` (HV-like, Born without O(eps) parts).
- FormCalc: `HelicityME` and `ColourME` need the same argument order as `SquaredME[born, virt]`.
  Keep `FermionOrder->None`: Fierz reordering (`Automatic`) is wrong in D dimensions and shifts the
  IR poles.
- Pole cancellation (virtual + soft + collinear) and δS/δC independence are the basic checks of
  every new process; compare matrix elements at phase-space points with MadGraph5_aMC@NLO
  (standalone output) before integrating.
