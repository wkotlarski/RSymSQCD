# RSymSQCD: notes for working on the code

NLO (S)QCD corrections to pair production of coloured particles at the LHC in the MRSSM, the MSSM and
a sgluon simplified model, with two-cutoff phase-space slicing (δS, δC; Harris–Owens, hep-ph/0102128).
Reference calculation: arXiv:1707.04557 (squark production in the MRSSM); the renormalisation
constants are collected in Sec. 4 there. `VALIDATION.md` lists every comparison with other codes and
its numbers: check it before validating something again, and add new checks to it.

## Building, running, testing

- Build: `cmake -Bbuild -DCMAKE_PREFIX_PATH="<Cuba>;<LoopTools>" -DENABLE_TESTS=On` (or `CUBA_PREFIX`,
  `LT_PREFIX`, `LHAPDF6_ROOT_DIR`), then `cmake --build build -j8`. LoopTools must be built with `-fPIC`.
  `-DENABLE_COLLIER=On -DCOLLIER_PREFIX=<Collier>` adds Collier (needs a Fortran compiler), selected per run.
  Needs Boost.ProgramOptions, nlohmann_json, spdlog, fmt, oneTBB, LHAPDF 6 and GoogleTest for the tests.
- Run: `build/RSymSQCD <card.ini>` (`-` reads the card from stdin). Options: `--precision-{born,virt,sc,hard}`
  (relative accuracy 10^-n; defaults 6, 4, 6, 4), `--enable-{born,virt,sc,hard}=0|1`,
  `--subprocess=<name>` (one partonic channel; `--list-subprocesses` prints the names for the card's process and order),
  `--json-outputfile-name=<name>` (writes `<name>.json`, overwriting it), `--log-level`, `--verbosity-*` (> 0: number of τ points, Vegas iterations of the hard part),
  `--set "section.key=value"` (overrides a run-card entry; repeatable, a later one wins, keys not in the card are
  added with a warning; parsed in `src/card.cpp`, e.g. `--set masses.gluino=2500 --set collider.sqrt_s=13.6e3`).
  Results are in fb; each channel reports tree, virtual, soft+collinear (S+HC) and hard (HnonC) with errors, then
  the totals LO, NLO and K. The JSON output (format_version 2) also has the program version and git revision, date,
  settings, the card as read (`card`) and `totals`; the test scripts read only `cross sections`.
- Run card (`run_card.ini`: the only one shipped, a template with commented alternatives, add new processes and keys to it;
  the benchmark points of the tests are in `test/run_cards/<Model>/<process>/`; `struct RunCard`, `read_run_card` in `src/card.cpp`, which rejects
  unknown sections/keys, malformed values and masses the model doesn't use, and reports all problems at once):
  `[collider]` sqrt_s, pdf (LHAPDF name), mu_r, mu_f; `[process]` model (MRSSM, MSSM, Sgluons), process, order (LO,
  NLO), squark_flavours (MSSM, default 5); `[masses]` squarks, gluino, top, and pseudoscalar_sgluon (MRSSM, = m_O) or
  sgluon (Sgluons; no squarks, gluino); `[technical]` (optional) delta_s, delta_c (defaults 1e-5, 1e-6), scheme = DS
  (default) or DR, width_over_mass (Γ/m, only with DS, default 1e-3),
  loop_library = LoopTools or Collier (default: Collier if built in, else LoopTools); `[developer]` (optional) eta_sign, delta: the
  gauge vector η = (sqrt(1+δ²), 0, δ, eta_sign) of the DR real emission. Internally the models still get a negative
  width for DR (`RunCard::signed_width_over_mass`). Cards of the format before 1.0.0 (`[collider setup]`,
  `[technical parameters]`, WidthOverMass) are refused; `utils/convert_run_card.py` converts them.
- C++20; oldest compilers that accept the code: g++ 9 and clang 10 (syntax check 2026-12-25; with libstdc++ 9/10 only with TBB 2020, as
  their parallel algorithms need `tbb::task`). Both g++ and clang build everything in a few minutes.
  clang 21 with fmt 10.1 (Ubuntu 26.04, GitHub's `ubuntu-latest` since 2026) rejects spdlog's headers as C++20: CMake tests that and then defines
  `FMT_CONSTEVAL=` (no compile-time check of the format strings). CI runs only after a push to development or master, not on pull requests:
  test compiler or standard changes in a container of the current `ubuntu-latest` first.
- 5 light flavours are fixed (flavour sums, splitting functions, γ_g); a PDF set with another `NumFlavors` gives a warning.
- Implemented processes (`process = ...`):

  | Process | MRSSM | MSSM | Sgluons |
  | --- | --- | --- | --- |
  | pp_suLsuR | LO, NLO | LO, NLO | |
  | pp_sqLsqR, pp_sqLsqR+cc | LO, NLO | | |
  | pp_suLsuLdagger, pp_sqsqdagger | LO, NLO | LO, NLO | |
  | pp_sqsq+cc (all squark pairs), pp_susu (ũL ũL, ũR ũR, ũL ũR) | | LO, NLO | |
  | pp_glglbar (Dirac gluino pair) | LO, NLO | | |
  | pp_glgl (Majorana gluino pair) | | LO, NLO | |
  | pp_sqgl+cc (squark + gluino) | LO, NLO | LO, NLO | |
  | pp_OO (MRSSM: σ_O pair) | LO, NLO | | LO, NLO |
- Tests: `ctest --test-dir build` (`-R <regex>`, `-L <label>`, `-j`). GoogleTest unit tests of the matrix
  elements (tree, virtual, soft, hard against stored values; pole cancellation); then cross sections
  run from the cards, with the labels `LO`, `NLO` and `published` (`-L '^LO$'`: `LO` also matches `NLO`):
  - `LO`/`NLO`: every model, process and hard-emission scheme (NoDR, DR, DS, DRgl, DSgl) against
    `test/ref_outputs/{LO,NLO}/[<Model>/]<card>.json`, by `test/compare_json_outputs.rb`: each part of
    each channel within 3.5σ or 1e-5 relative (the deterministic integrators' error estimates aren't
    statistical). NLO tests take minutes each. Table-driven: `add_xsection_tests` in `test/CMakeLists.txt`.
  - `published`: tables of 1707.04557 (Tabs. 3-5), the thesis 1611.06622 (Tabs. 7.1, 7.2) and the
    RSymSQCD paper, by `test/compare_value.rb` (totals or K factors within the printed digits; runs vary
    a card with `--set`). Rows we don't reproduce, for a known reason, are disabled tests with the reason.
  Some unit tests compare doubles exactly and fail in the last bits on other compilers or flags.
  CI (`.github/workflows/test.yml`) runs only `-R matrix` and `-R '^LO'`, with the MMHT2014 PDFs only.
- Coverage: configure with `-DENABLE_COVERAGE=On` (Clang: source-based coverage, profiles in `<build>/profiles`,
  one per process; GCC: gcov; IPO off, the separately compiled generated matrix elements not instrumented), run
  the tests, then `utils/coverage.sh <build>` prints the line coverage per source file (Clang: also an HTML
  report in `<build>/coverage/html`).
- Releases: pushing a tag `v<version>` (annotated; its message becomes the release notes; `v1.0.0-rc1` gives a
  pre-release) runs `.github/workflows/release.yml`: `git archive` tarball without the paths marked `export-ignore` in
  `.gitattributes` (ancillary, test, .github, CLAUDE.md, VALIDATION.md, ...), built and run from the unpacked tarball,
  then published with its SHA-256. A file the build needs must not be export-ignored. Dependencies of both workflows
  are installed by `.github/actions/install-deps`.
- To regenerate a reference, run the card with `--json-outputfile-name` and replace the file; say in the
  commit why (a new matrix element, a bug fix) and by how much the channels moved.

## Layout

- `src/main.cpp`: reads the INI run card, selects model and process, runs the partonic channels of a
  channel list (`run_channels`) and writes the JSON output. Processes are data: a channel
  (`NLOChannel` in `include/nlo_channel.hpp`) holds its output name, `--subprocess` name, flavour
  weights, Born, virtual, soft, collinear kernels and hard MEs (NoDR, DR, DS with the resonant
  numerators); `integrate_channel` builds the four integrators from it. Channel lists:
  `src/models/MRSSM/channels.cpp`, `src/models/MSSM/channels.cpp` (pair production, LO lists with their
  own names), `include/channel_lists.hpp` (squark + gluino and sgluon pairs, shared by models). The hard
  scheme is chosen by `select_hard` (one possible resonance) or `squark_gluino_hard` (on-shell squark or
  gluino: NoDR, DR, DS, DRgl or DSgl from the masses and the scheme); both throw where no DR ME exists.
- `include/XSections/`, `src/XSections/`: integrators, all general in m3 != m4. The matrix elements
  don't depend on the boost of the partonic system, so all parts are factorised into luminosity ×
  partonic cross section, σ = ∫dτ L(τ) σ̂(τS) (`XSection::luminosity`, `integrate_tau`,
  `convolve_with_luminosity`), and the PDFs enter only through luminosities.
  `XSection_Tree` (Born) and `XSection_Virt` (virtual): adaptive Gauss–Kronrod in β = sqrt(1 − τ0/τ)
  (`src/quadrature.cpp`), the τ nodes computed in forked processes, and Gauss–Kronrod in T at each ŝ.
  `XSection_SC` (soft + hard-collinear, with the splitting kernels of `splitting_kernels.cpp`): the same τ
  integral of θ- or T-integrated soft/Born functions times luminosities that carry the x and z dependence
  (end-point terms in 1D, the hard-collinear z convolution in 2D). `XSection_HnonC` (hard non-collinear,
  Cuba's Vegas over τ and a log phase-space map with an explicit Jacobian, L(τ) from a table; with DS a
  multichannel integration, one Vegas run per channel: channel 0 plus one per resonance, which is
  generated with a Breit–Wigner and reshuffled on shell as in MadSTR istr=3. The subtraction term uses
  L(τ·resc²); for resc < 1 MadSTR's rescaled x stay below resc, so the two tails x > resc are subtracted,
  sampled with one point per event in a 7th Vegas dimension (unused without DS). Leaving them out moved
  q′q̄′ → q̃ g̃ q̄ by 0.85 %, integrating them exactly per point made DS 10 times slower).
- `include/models/<Model>.hpp`, `src/models/<Model>/`: one class per model. The generated matrix
  elements `src/models/<Model>/<model>_*.cpp` have no includes of their own: those listed in
  `src/models/<Model>/matrix_elements.cmake` are compiled one by one with
  `src/models/<Model>/matrix_element.hpp` included in front (`-include`); the rest are
  `#include`d in `<Model>.cpp`. Add new generated files to `matrix_elements.cmake`.
- `ancillary/`: not distributed. FeynArts model files with counterterms
  (`ancillary/models/<Model>.mod`) and the Mathematica generators in `ancillary/generate_MEs/`.
- `run_card.ini` (template), `test/`, `test/run_cards/`, `test/ref_outputs/`.

## Matrix-element conventions

- Virtual: `matrixVirt_*(alphas, s, t, FiniteGs, n, k, mu)` returns the coefficient of Dminus4^n ε^k
  (k = 0, −1, −2; Dminus4 = −2ε). `XSection_Virt` builds the finite part as
  V(0,0) − 2 V(1,−1) + π²/6 V(0,−2) + 4 V(2,−2) (the π²/6 term from the different ε prefactors of the
  virtual and the soft part), with `FiniteGs = 1` only in the first term. Accordingly the single pole is
  V(0,−1) − 2 V(1,−2) when the Born has O(ε) parts; leaving the second term out leaves −2 C_F B_ε/B.
- Pole cancellation, in units of (α_s/2π)·Born: double pole V + S = 0; single pole V + S + 2·A1 = 0 with
  A1_q = C_F(2 ln δS + 3/2) and A1_g = 2 C_A ln δS + (11 C_A − 2 n_f)/6 for each initial-state parton.
- Soft: `matrixSoft_*_{dp,sp,finite}`. Hard: `matrixHard_*` (NoDR), `_DR`, `_DS` with the resonant
  numerators `_DS_res35` (gluino in s35) and `_DS_res45` (squark in s45).
- Flavour weights `{i, j, weight}` in the channel lists: charge-conjugate processes have the same
  matrix element but antiquark PDFs, so they need their own entries (negative PDG codes); only for
  q q̄ and g g initial states does CP map the conjugate onto the same initial state. Weights count
  the L/R squarks, the two beam orderings and equal-ME flavours (e.g. 2·2·4 for g q -> q̃ q̃′* q′).
- q q̄′ -> q̃ q̃′* is t-channel gluino exchange only (crossing of q q̃ scattering): use the u d̄ MEs
  (process 16/28/30/31), not the uu -> ũL ũR ones, which agree only at Born level. q_i q_j -> q̃ q̃ may use
  the uu -> ũL ũR ME (no t/u interference for massless quarks, exact also at one loop).
- R-symmetry: u g -> ũL g̃̄ and u g -> ũR g̃ only; the two have identical MEs (factor 2 for L/R).

## Generating matrix elements (`ancillary/generate_MEs/`)

Run with `wolframscript -file <script> <args>`. The scripts put `ancillary/models` first in FeynArts' `$ModelPath`
(FeynArts has an `MSSM.mod` of its own), so the model files needn't be copied. Output goes to
`src/models/<Model>/` relative to the working directory, so copy the results into the repository.
Generate in a scratch directory, not in the checkout (FORM files `fc-*.frm` and `.mx` dumps are left there).

- `generate_virt.wl <Model> <nr>`: Born and virtual (with counterterms) to O(Dminus4^2); checks
  gauge invariance and UV finiteness and prints the IR poles at a numerical point.
- `generate_soft_eikonal.wl <Model> <nr>` → `partial_fraction_soft.wl <file>` →
  `integrate_soft.wl <file-fractioned>`: soft limit from colour-correlated Borns, integrated over the
  soft region (writes `matrixSoft_*_{dp,sp,finite}`; the intermediate files go to `soft_mes/<model>/` in the working directory).
  The older route via the full 2→3 matrix element (`generate_soft.wl`, in git up to 9748e4f) gave the same.
- `generate_hard.wl <Model> <nr> <NoDR|DR|DS|DRgl|DSgl>`: 2→3 real emission; DR/DS (diagram
  removal/subtraction) for an on-shell squark (s45), DRgl/DSgl for an on-shell gluino (s35).
  Then run `ancillary/generate_MEs/optimize_hard.py <files>` on the new files (needs FORM, e.g. FormCalc's):
  it replaces the divisions by reciprocals computed once and lets FORM (`Format O3`: Horner, common
  subexpressions) rewrite the expanded polynomial, 2-4 times faster. Optimised files start with
  `// optimised by optimize_hard.py` and are skipped. FORM's output is reproducible, and its Horner order can
  change the accuracy near the cuts by a factor of ~10-100.
- Partial fractions (`MultivariateApart`) cancel between terms near the soft and collinear cuts and lose all
  digits for a soft parton when an internal line goes on shell as E5 -> 0 (degenerate masses, e.g. the gluino
  in g g -> q̃ g̃ q̄ for m_g̃ = m_q̃: relative error 3e2 at x = 2E5/√ŝ = 1e-9, where the channels without a Born
  are integrated (dS0); the cross section was off by 11 %). `generate_hard.wl` keeps FormCalc's form
  (products of propagators) except for the files in `keepPartialFractions`, where it is less accurate or much
  slower after FORM; `RSYM_PARTIAL_FRACTIONS=all|none` overrides the list. For a new process compare both
  against a float128 evaluation of the same expression at generic, soft (x down to 1e-9) and collinear points.
  Even so the real MEs lose up to ~8 digits in double near the cuts: compare hard MEs with relative
  tolerances, not to the last digit.
- Process numbers differ between the scripts; see the `Switch[processNr, ...]` at their top.
- The MSSM shares the process numbers with the MRSSM: for the Majorana gluino `-F[15] -> F[15]`
  and "glbar" → "gl" in the names.
- Adding a process: a `Switch` entry in each script (process, file name, colour/spin average, final-state
  symmetry factor, helicity factor for external fermions), masses in `massOf`/`mass3`/`mass4`, then
  generate born+virt, the soft chain and the hards; declare the functions in `<Model>.hpp`, add the files
  to `matrix_elements.cmake`, add the channels to the model's channel list, `run_card.ini` and a test card. Then check, in this order:
  Born and real emission against MadGraph standalone at phase-space points, pole cancellation at many
  points, δS/δC independence of the cross section, DS: Γ -> 0 limit equals NoDR and the result is stable
  in Γ/m at O(Γ/m).
- `generate_virt.wl` distributes `Re` over sums and real factors after `Refine` and expands only
  the coefficients of the loop functions in Dminus4: `Re[...]` around sums of loop functions with
  Dminus4-dependent coefficients made `Series` run for hours (gg -> sgluon pair: 2 min now).
- `generate_virt.wl` collects each virtual by loop function and simplifies each coefficient (5 s limit),
  for all processes. A `FullSimplify` of the whole virtual (done for MRSSM squark pairs until 2026-12) scatters
  the loop functions over the result: MRSSM g g -> ũL ũL* had 35000 loop-function calls (441 distinct) in 2.2 MB,
  which g++ couldn't compile in 16 GB; collected it is 105 KB and 1.6 times faster per point.
- Performance of the generators: use `Dispatch[Abbr[]]`/`Dispatch[Subexpr[]]` for the replacements
  (an undispatched list of ~15k rules is O(leaves × rules)); FormCalc's `TermCollect` can cycle in `//.`
  for large expressions (switched off for gluino pairs); `MultivariateApart` is the slow step of the hard
  MEs: `termwiseApart` applies it term by term, since its default `Together` on the whole expression doesn't
  finish for gg -> gluino pair + g.
  Unbounded `Simplify`/`FullSimplify` calls can run for hours: use `TimeConstraint`, simplify per
  loop-function coefficient, or check numerically.
- DR (`generate_hard.wl`) must remove every squark that can be resonant: in u d → ũL g̃ d the s-channel
  squark is a d̃ (S[14]), not an ũ. Until 2026-12-21 only S[13] was removed, and those DR MEs kept the
  non-integrable d̃ pole. Check new DR MEs against MadGraph with all squarks excluded (`$$ ul ur dl ...`).
- Large expressions: FORM overflows MaxTermSize for gg DR in squark+gluino (not generated; the C++
  throws if DR is requested there, DS works). Larger MaxTermSize (>= 30M) makes FORM fail allocating its
  sort buffers, and defining `eta[i] = k[j]` before `PolarizationSum` (so that FormCalc substitutes the
  gauge vectors in FORM) breaks ReadForm in the helicity step, leaving an empty function: keep the
  substitution after `PolarizationSum`. That channel would need numerical helicity amplitudes.
- Gauge vectors: the physical polarisation sums use eta[1] -> k[2], eta[2] -> k[1]. In FormCalc `Eps`
  stands for −i ε(...), so in the real squared ME terms with a single `Eps` must vanish (checked
  numerically, then dropped); `Eps^2` is replaced by the Gram determinant.

## Physics conventions and pitfalls

- `width_over_mass` (scheme = DS) sets the widths used in DS; results must not depend on it at O(Γ/m). DR and DS differ
  by a few per cent when the gluino is just above the squark mass: that is a scheme difference, not a bug.
  The DS hard part is integrated to an absolute accuracy 10^-precision-hard · |S+HC| / sqrt(n channels),
  since it is much smaller than S+HC, with which the log δ terms cancel.
- The MRSSM sgluons: S[25] = φ_O, the CP-even scalar, m² = m_O² + 4 m_g̃²; S[26] = σ_O, the
  pseudoscalar, m = m_O. In counterterm names (`dZPOc1`, `dZSOc1`) P/S stand for φ/σ, not for
  pseudoscalar/scalar.
- In the MRSSM generators the sgluon-pair process numbers (virt 14/15, eik 26/27, hard 26-29) are
  shared with the simplified model and mapped to σ_O (S[25] -> S[26], names "sigmaOsigmaO"). At tree
  level σ_O couples like the simplified model's octet, so the Born and real emission equal it with
  m_O -> m_σ, and the virtual approaches it for heavy gluino and squarks (a useful check).
- In the model files `dMGl1` is δm_g̃ (mass dimension 1) and `dMO21` is δm² (dimension 2).
  The φ_O mass isn't a parameter of its own: its mass counterterm is δm_O² + 8 m_g̃ δm_g̃ (m_O, m_g̃
  on shell), which has the UV divergence of the on-shell δm_φ² but not its finite part.
- In the MRSSM the squark mass counterterm δm²_q̃ has no UV pole (Dirac gluino, "supersoft"), so a
  missing or wrong squark mass counterterm passes every pole check (UV finiteness, IR pole cancellation):
  only the finite part, compared with an independent calculation, shows it.
- The Dirac gluino: squark loops renormalise only its λ component, so δZ_L != δZ_R in general (equal for
  degenerate squarks). The MRSSM SQCD one-loop beta function vanishes, so δg_s is UV finite by design;
  the simplified sgluon model needs the MS-bar pole in δg_s.
- The virtuals are CDR (`Dimension->0`): the Born and the colour-correlated Borns have O(D-4)
  parts, and the soft (generate_soft_eikonal) and collinear (`XSection_SC`) pieces use them
  consistently. One-loop programs (GoSam, MadLoop, OpenLoops) return the finite part normalised to
  the 4-dimensional Born; mapping ours onto it with the total Born's O(eps) part only is exact only
  when all colour correlators have the same O(eps)/O(1) ratio. For a direct comparison generate
  the virtual with `HelicityME[Dimension->4]` (HV-like, Born without O(eps) parts).
- FormCalc: `HelicityME` and `ColourME` need the same argument order as `SquaredME[born, virt]`.
  Keep `FermionOrder->None`: Fierz reordering (`Automatic`) is wrong in D dimensions and shifts the
  IR poles.
- Soft integrals with massive legs depend only on the energies and velocities of those legs; the
  massive-massive one is [(−1/2ε + ln δS)(L3+L4) + G3 + G4]/(4 E3 E4 (β3+β4)) with
  G = −Li2(2β/(1+β)) − L²/4.

## Numerics and performance

- One-loop integrals go through `include/loop_functions.hpp` (`src/loop_functions/`): LoopTools' C++
  interface (`A0`, `B0i(bb0, ...)`, `C0i`, `D0i`, `setmudim`, `setlambda`, `clearcache`) and conventions,
  computed by LoopTools or Collier (`loop_library` in the run card; in the tests the environment variable
  `RSYMSQCD_LOOP_LIBRARY`, which ctest sets for the "(Collier)" copies of the ME tests). The generated MEs
  get the names from `using namespace loop_functions` in `matrix_element.hpp`; only
  `src/loop_functions/looptools_backend.cpp` includes `clooptools.h` (it defines the coefficient names and
  `Re` as macros). The coefficient list with Collier's array indices is `include/loop_coefficients.def`.
- Collier backend: Collier normalises with Γ(1+ε), LoopTools with r_Γ; the finite parts differ by π²/6 times
  the 1/ε² coefficient, absorbed by Δ_IR2 = π²/6. The 1/ε and 1/ε² coefficients come from evaluations with
  (Δ_UV, Δ_IR1, Δ_IR2) = (1, 1, π²/6) and (0, 0, 1 + π²/6) minus the finite one, cached per kinematics:
  Collier's separate Δ_UV coefficients can't be used: Collier 1.2.10 returns 0 for DB00(0;0,0), whose
  value is (Δ_IR − Δ_UV)/12 (correct for p² ≠ 0 and for the scaleless B0, B1). LoopTools returns 1e123 for the single pole of DB0/DB1(0,0,0) (no ME uses them).
- `XSection_Virt` clears the loop-integral cache after every point (`clearcache()`): without it the cache
  grows with the number of points until the run is killed for lack of memory.
- Virt and SC compute their τ nodes in forked processes (`quadrature::map_in_processes`, number from
  `CUBACORES`, default all cores; LoopTools can't run in threads); `XSection_HnonC` evaluates its integrand
  in threads (`std::execution::par_unseq`, oneTBB) with Cuba's forking off. A fork after the TBB pool exists
  can hang (child stuck in a futex, CPU time frozen): rerun, or set `CUBACORES=0`.
- PDFs are interpolated between grid knots (LHAPDF: cubic in ln x), with jumps in the derivatives at the
  knots. Integrals over momentum fractions are split at the knots (`pdf_x_knots`, `luminosity_breakpoints`,
  `quadrature::breakpoints`) and use fixed Gauss rules on each piece; without the split adaptive rules
  don't converge (the collinear subtraction (f(x/z) − f(x))/(1 − z) acts like a derivative), and the old
  Cuhre integration had biases of up to ~10 times its error estimate in S+HC. Near z -> 1 the
  hard-collinear integrand has only the integrable log(1 − z): its map 1 − z = δS + (1 − x − δS)(1 − v)³
  handles that also for δS = 0 (off-diagonal kernels); a log map in 1 − z down to δS made the integrand
  fall exponentially and 7-point rules missed 4·10⁻⁴ with δS = 1e-9.
- NLO antiquark PDFs (MSHT20, MMHT2014) turn negative at large x, so L(τ) can be negative above some τ (0.2-0.7,
  depending on the flavours), for heavy final states already at threshold. The hard part's table interpolates ln L
  only where the 4 nodes around are positive and of similar size, and L itself elsewhere; don't take L > 0 for granted.
- The τ integrals are deterministic and their error estimates (|Kronrod − Gauss|) are conservative;
  vary δS, δC or the precision to test the numerics.
- Results needn't be bitwise identical after a change of the numerics; compare channels within errors.

## Comparing with other codes

- MadGraph5_aMC@NLO standalone for Born and real-emission MEs: param-card values must fit 20 characters
  (longer mantissas silently truncate the exponent); compile point-check drivers inside each `P*`
  directory (they need `nexternal.inc`). In the MRSSM UFO the gluino is `go`, the antigluino `xglu~`,
  the squarks `ul`, `ur`, `dl`, ...
- MadGraph5_aMC@NLO 2.x (incl. 2.9.27) has a bug for massive colour-octet final states: `fks_Sij.f`
  applies the g -> gg damping h_damp when j_fks is a massive octet, which loses part of the hard real
  emission (−0.4 % for sgluon pairs at 1 TeV, −1.5 % at 300 GeV). Patch it (`pmass(jj_fks).eq.zero`) before
  comparing sgluon or gluino pairs. 3.x tests the PDG code in `fks_Sij` (but not in `fks_Hij`, MC@NLO).
- MadLoop's counterterms with the Dirac gluino (MRSSM NLO UFO) are wrong: use it only for channels
  without gluino counterterms (gg, d d̄ -> ũ ũ*). GoSam with hand-written counterterms is the reference
  for gluino-exchange channels; GoSam's `ir_subtraction` uses C_F for massive octets.
- Prospino leaves the b quark out of the squark-gluino luminosity: compare with b = 0 PDFs.
- Prospino evaluates the derivative of the top-stop B0 in the gluino self-energy (`Pro2_sq_gl/integral.f`, SL1BP
  INUM=5) with made-up widths (gluino, squark 0.2 m, top 1.5 m): this shifts gluino-pair NLO by -0.4 % at
  (m_q̃, m_g̃) = (1000, 1500). For exact comparisons scale the widths there by 1e-9 (= the principal value).
- MG5_aMC + MSSMatNLO UFO (arXiv:1907.04898, Python 2, MG 3.x converts it) is an independent NLO reference for
  the MSSM: use `restrict_default` (distinct masses), widths 0. MadLoop normalises the poles to the 4-dimensional
  Born: where our Born has an O(D-4) part (u ū → g̃ g̃) the single poles differ by (16/3) B₁/B₀ and the finite
  parts aren't comparable. MG names: MSSM `go ul ur dl ... b1 b2 t1 t2`; MRSSM UFO `go xglu~ sig8p`; sgluon UFO
  `sig8p`. The NLO generation of all squark pairs (190 FKS processes) needs more than 21 GB.
- MadLoop standalone as a reference: its first evaluations in a run (`CHECKCYCLE`) are a check phase without stability
  test or quad precision (return code 1x3), and CutTools results there were off by up to 1e-5 (units α_s/2π Born).
  Evaluate each point several times and keep the last result, use IREGI (`MLReductionLib` 3) as a cross-check,
  and put a real `MadLoopParams.dat` into `P*/MadLoop5_resources/` (the generated link to `../MadLoopParams.dat`
  dangles, so MadLoop silently uses its defaults). Every residual difference has to be traced to its cause: a
  finite part of ours must be an exact quadratic in ln μ² (a quick test of which code is noisy).
- `test/{MSSM,MRSSM,Sgluons}_matrix_elements.cpp` cover every defined matrix-element function (MG references,
  MadLoop for the MSSM virtuals, pole cancellation, DS limits, stored values). They are generated: regenerate
  them when a matrix element changes, and add new functions to them.
- The NNLL-fast-MRSSM grids use DS (MadSTR istr=3), like RSymSQCD's default; most of the test cards set DR.
- MadSTR (all branches as of 2026-12, for MG 2.9 and 3.x) with DS (istr 3, 4) leaves part of an on-shell resonance in the cross section if it is
  much heavier than the final state: `get_pdf_flux_ratio` (`transform_os.f`) compares the reshuffled parton energies, given in
  MadGraph's frame, with the beam energy. Remove that line (the test x > 1 after it is right) before comparing. The ss NNLL-fast grids
  are too high for this reason at m_sq < 1.4 TeV and m_gl > 1.4 TeV (up to 6 %, see `VALIDATION.md`).
- MadGraph's error is too small when narrow peaks are undersampled: compare several seeds or the steps `res_*.txt` of a run.
- The cross sections in 1707.04557 (Sec. 5, Tabs. 3-5) were computed with MadGraph5_aMC@NLO + GoSam and
  hand-written counterterms in `ancillary/MG-validation/matrix.f90` ("method 2"); RSymSQCD (slicing) was
  the cross-check. The original file (git 2d21a2f) had a wrong gg -> q̃ q̃* counterterm (fixed in c79f0a4):
  its gg block multiplies the gluino mass counterterm by the squark-mass derivative factor, so the squark
  mass counterterm is effectively missing. Tab. 4 (ũL ũR) agrees with the current references; Tab. 5
  (ũL ũL*) differs at BM1 (0.512 vs 0.5145 fb) and BM3 (502 vs 520 fb); the wrong gg counterterm isn't the
  cause (with it MadGraph + GoSam gives +0.1 %, +0.6 %, +7.3 % at BM1-3, while the current counterterms reproduce
  RSymSQCD at all three). The paper's BM1 values are 0.5-0.7 % low for all four PDF sets of Tab. 5
  (unexplained); at BM3 only the MMHT2014nlo68cl entry is off, the other PDF columns agree, so 502 is
  most likely an error in the table. `ctest -L published` reruns these tables. See `VALIDATION.md`.
- The gg -> q̃ q̃* virtual of 1707.04557 (App. C) was wrong; the unit-test reference agrees with MadLoop.
- MadGraph5_aMC@NLO + GoSam + MadSTR (on-shell gluino in the real emission): MadSTR needs a gluino width in MG's
  param card, but GoSam puts it into the t-channel gluino propagators of the virtual (Born off by 1e-5..1e-4,
  then the PSP check zeroes the finite part). Give the OLP its own zero-width card through the `ModelFile` line
  of `OLP_virtuals/OLE_order.olc` (the `P0_*/OLE_order.olc` are links to it). Launch MadSTR runs with
  `<proc>/bin/aMCatNLO`, not from the MG shell. Put `set OLP GoSam` in the generation script: if
  `mg5_configuration.txt` says MadLoop, MG silently generates the virtuals with MadLoop.
- GoSam process directories: the Makefile doesn't track files `#include`d in `matrix/matrix.f90` (e.g. a
  counterterm include), so touch `matrix.f90` after changing one, or the old object file is linked.
