# RSymSQCD: notes for working on the code

NLO (S)QCD corrections to pair production of coloured particles at the LHC in the MRSSM, the MSSM and
a sgluon simplified model, with two-cutoff phase-space slicing (δS, δC; Harris–Owens, hep-ph/0102128).
Reference calculation: arXiv:1707.04557 (squark production in the MRSSM); the renormalisation
constants are collected in Sec. 4 there. `VALIDATION.md` lists every comparison with other codes and
its numbers: check it before validating something again, and add new checks to it.

**The explanations are in `doc/`** (read the file for the area you work on, and keep it up to date with the code; this file has only
working notes that aren't there): `overview.md` (layout, channels, flavour weights), `integration.md` (slicing, luminosities, integrators,
accuracy), `resonances.md` (DR, DS), `matrix_elements.md` (conventions, loop libraries, renormalisation, generators), `adding_a_process.md`,
`testing.md` (tests, pitfalls of other codes).

## Building, running, testing

- Build: `cmake -Bbuild -DCMAKE_PREFIX_PATH="<Cuba>;<LoopTools>" -DENABLE_TESTS=On` (or `CUBA_ROOT`,
  `LOOPTOOLS_ROOT`, `LHAPDF_ROOT`), then `cmake --build build -j8`. LoopTools must be built with `-fPIC`.
  `COLLIER_ROOT=<Collier>` adds Collier (recommended; needs a Fortran compiler), selected per run. Each of the two loop libraries
  is used if it is found (`ENABLE_COLLIER`, `ENABLE_LOOPTOOLS` = `AUTO`, `ON` or `OFF`); at least one is needed.
  Needs Boost.ProgramOptions, nlohmann_json, spdlog, fmt, oneTBB, LHAPDF 6 and GoogleTest for the tests.
- Run: `build/RSymSQCD <card.ini>` (`-` reads the card from stdin). Options: `--precision hard=5,...` (parts born, virt, sc, hard)
  (relative accuracy 10^-n; defaults 6, 4, 6, 4), `--enable-{born,virt,sc,hard}=0|1` (for development, not in `--help`: single parts are unphysical),
  `--subprocess=<name>` (one partonic channel; `--list-subprocesses` prints the names for the card's process and order),
  `--output <name>` (writes `<name>.json`, overwriting it; without it no file is written), `--log-level`, `--verbosity hard=1,...` (> 0: number of τ points, Vegas iterations of the hard part),
  `--set "section.key=value"` (overrides a run-card entry; repeatable, a later one wins, keys not in the card are
  added with a warning; parsed in `src/card.cpp`, e.g. `--set masses.gluino=2500 --set collider.sqrt_s=13.6e3`).
  Results are in fb; each channel reports Born, virtual, soft+collinear (S+HC) and hard with errors (JSON: born, virt, sc, hard), then
  the totals LO, NLO and K. The JSON output (format_version 3) also has the program version and git revision, date,
  settings, the card as read (`card`) and `totals`; the test scripts read only `cross sections`.
- Run card (`run_card.ini`: the only one shipped, a template with commented alternatives, add new processes and keys to it;
  the benchmark points of the tests are in `test/run_cards/<Model>/<process>/`; `struct RunCard`, `read_run_card` in `src/card.cpp`, which rejects
  unknown sections/keys, malformed values and masses the model doesn't use, and reports all problems at once):
  `[collider]` sqrt_s, pdf (LHAPDF name), mu_r, mu_f; `[process]` model (MRSSM, MSSM, Sgluons), process, order (LO,
  NLO), squark_flavours (MRSSM, MSSM: final-state squarks of the first n of d, u, s, c, b; default 5); `[masses]` squarks, gluino, top, and pseudoscalar_sgluon (MRSSM, = m_O) or
  sgluon (Sgluons; no squarks, gluino); `[technical]` (optional) delta_s, delta_c (defaults 1e-5, 1e-6), scheme = DS
  (default) or DR, width_over_mass (Γ/m, only with DS, default 1e-3),
  loop_library = LoopTools or Collier (default: Collier if built in, else LoopTools); `[uncertainties]` (optional)
  mu_r, mu_f = odd n or list of factors, pdf = yes/no (scale variation, PDF members in one run, `src/uncertainties.cpp`; they must leave the central results bitwise the same); the
  gauge vector of DR is fixed in the matrix elements (momentum of the other incoming parton). Internally the models still get a negative
  width for DR (`RunCard::signed_width_over_mass`). Cards of the format before 1.0.0 (`[collider setup]`,
  `[technical parameters]`, WidthOverMass) are refused; `utils/convert_run_card.py` converts them.
- C++20; oldest compilers: g++ 10 (std::span, std::bind_front) and clang 10 (with libstdc++ 10 only with TBB 2020, as
  their parallel algorithms need `tbb::task`). Both g++ and clang build everything in a few minutes.
  clang 21 with fmt 10.1 (Ubuntu 26.04, GitHub's `ubuntu-latest` since 2026) rejects spdlog's headers as C++20: CMake tests that and then defines
  `FMT_CONSTEVAL=` (no compile-time check of the format strings). CI runs after a push to development or master and on pull requests:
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
  one per process; GCC: gcov; the separately compiled generated matrix elements not instrumented), run
  the tests, then `utils/coverage.sh <build>` prints the line coverage per source file (Clang: also an HTML
  report in `<build>/coverage/html`).
- Releases: pushing a tag `v<version>` (annotated; its message becomes the release notes; `v1.0.0-rc1` gives a
  pre-release) runs `.github/workflows/release.yml`: `git archive` tarball without the paths marked `export-ignore` in
  `.gitattributes` (ancillary, test, .github, CLAUDE.md, VALIDATION.md, ...), built and run from the unpacked tarball,
  then published with its SHA-256. A file the build needs must not be export-ignored. Dependencies of both workflows
  are installed by `.github/actions/install-deps`.
- To regenerate a reference, run the card with `--output` and replace the file; say in the
  commit why (a new matrix element, a bug fix) and by how much the channels moved.

## Layout

See `doc/overview.md`. The integrators are general in m3 != m4. The hard scheme is chosen by `select_hard` (one possible resonance) or
`squark_gluino_hard` (squark or gluino on shell: NoDR, DR, DS, DRgl or DSgl); both throw where no DR ME exists. `ancillary/` and `test/` are not distributed.

## Matrix-element conventions

See `doc/matrix_elements.md`, and `doc/overview.md` for the flavour weights. Leaving the term −2 V(1,−2) out of the single pole leaves −2 C_F B_ε/B.
`XSection_Virt` uses `FiniteGs = 1` only in V(0,0). q q̄′ -> q̃ q̃′* uses the u d̄ MEs (process 16/28/30/31).

## Generating matrix elements (`ancillary/generate_MEs/`)

See `doc/matrix_elements.md` for the scripts and their pitfalls and `doc/adding_a_process.md` for the order of the checks. In addition:

- Output goes to `src/models/<Model>/` relative to the working directory: generate in a scratch directory and copy the results into the repository.
- The older soft route via the full 2→3 matrix element (`generate_soft.wl`, in git up to 9748e4f) gave the same as the eikonal one.
- `optimize_hard.py` marks its output (first line) and skips such files. FORM's Horner order can change the accuracy near the cuts by a factor of ~10-100.
- `RSYM_PARTIAL_FRACTIONS=all|none` overrides `keepPartialFractions` in `generate_hard.wl`. The degenerate-mass failure: g g -> q̃ g̃ q̄ at m_g̃ = m_q̃,
  relative error 3e2 at x = 2E5/√ŝ = 1e-9 (channels without a Born are integrated down to dS0).
- The MSSM shares the process numbers with the MRSSM: for the Majorana gluino `-F[15] -> F[15]` and "glbar" → "gl" in the names.
- `Re` is distributed over sums and only the coefficients of the loop functions are expanded in Dminus4: `Re[...]` around sums made `Series` run for hours.
- FormCalc's `TermCollect` can cycle in `//.` for large expressions (switched off for gluino pairs). `MultivariateApart` is the slow step of the hard
  MEs: `termwiseApart` applies it term by term; its default `Together` on the whole expression doesn't finish for gg -> gluino pair + g.
- DR must remove every squark that can be resonant (until 2026-12-21 only S[13], not S[14], was removed): check new DR MEs against MadGraph with all
  squarks excluded (`$$ ul ur dl ...`).
- gg DR in squark+gluino: FORM overflows MaxTermSize; >= 30M makes it fail allocating its sort buffers. It would need numerical helicity amplitudes.
- Gauge vectors: eta[1] -> k[2], eta[2] -> k[1]. Check numerically that the terms with a single `Eps` vanish before dropping them; `Eps^2` is replaced by
  the Gram determinant.

## Physics conventions and pitfalls

See `doc/resonances.md` and `doc/matrix_elements.md` (Renormalisation). In addition:

- In the MRSSM generators S[25] = φ_O and S[26] = σ_O. The sgluon-pair process numbers (virt 14/15, eik 26/27, hard 26-29) are shared with the
  simplified model and mapped to σ_O (S[25] -> S[26], names "sigmaOsigmaO"). At tree level σ_O couples like the simplified model's octet, so Born and
  real emission equal it with m_O -> m_σ, and the virtual approaches it for heavy gluino and squarks (a useful check).
- The φ_O mass counterterm is δm_O² + 8 m_g̃ δm_g̃: it has the UV divergence of the on-shell δm_φ², but not its finite part.
- The simplified sgluon model needs the MS-bar pole in δg_s (in the MRSSM δg_s is UV finite).
- Mapping our finite parts onto those normalised to the 4-dimensional Born with the total Born's O(eps) part is exact only when all colour
  correlators have the same O(eps)/O(1) ratio.
- Soft integrals with massive legs depend only on the energies and velocities of those legs; the massive-massive one is
  [(−1/2ε + ln δS)(L3+L4) + G3 + G4]/(4 E3 E4 (β3+β4)) with G = −Li2(2β/(1+β)) − L²/4.

## Numerics and performance

See `doc/integration.md` and `doc/matrix_elements.md` (Loop integrals). In addition:

- `RSYMSQCD_LOOP_LIBRARY` selects the loop library in the unit tests (ctest sets it for the "(Collier)" copies). The coefficient list with Collier's
  array indices is `include/loop_coefficients.def`.
- Collier: the 1/ε and 1/ε² coefficients are evaluations with (Δ_UV, Δ_IR1, Δ_IR2) = (1, 1, π²/6) and (0, 0, 1 + π²/6) minus the finite one, cached per
  kinematics. LoopTools returns 1e123 for the single pole of DB0/DB1(0,0,0) (no ME uses them).
- A fork after the TBB pool exists can hang: child stuck in a futex, CPU time frozen.
- Without the split at the PDF knots the old Cuhre integration had biases of up to ~10 times its error estimate in S+HC; a log map in 1 − z missed
  4·10⁻⁴ with δS = 1e-9. The DS tails integrated exactly per point instead of sampled made DS 10 times slower.
- L(τ) can be negative above τ = 0.2-0.7 (MSHT20, MMHT2014, depending on the flavours).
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
  for gluino-exchange channels; GoSam's `ir_subtraction` uses C_F for massive octets, and so does
  its pole check: with an external gluino or sgluon every point fails it and the finite part is set to 0, while MadGraph says
  "POLES CANCELLED". Switch `PSP_check` off in each subprocess' `config.f90` and compare the poles with MadFKS instead.
- MRSSM NLO UFO in MadGraph: the gluino mass in the matrix elements is `MSOFT` entry 1 (MD3), not `MASS` 1000021. Set both, and check
  `mdl_MD3` in a run's `log.txt`: with only the second one changed the cross section was off by a factor of 2.3.
- Prospino leaves the b quark out of the squark-gluino luminosity: compare with b = 0 PDFs.
- Prospino evaluates the derivative of the top-stop B0 in the gluino self-energy (`Pro2_sq_gl/integral.f`, SL1BP
  INUM=5) with made-up widths (gluino, squark 0.2 m, top 1.5 m): this shifts gluino-pair NLO by -0.25 % at
  (m_q̃, m_g̃) = (1000, 1500). Its soft cut `DEL` = 1e-4 m² (`hadron{ss,sb,gg,sg}.f`) adds -0.1 % (squark pairs), -0.2 % (gluino pairs),
  -0.35 % (squark + gluino): set 1e-6. For exact comparisons scale the widths there by 1e-9 (= the principal value).
- MG5_aMC + MSSMatNLO UFO (arXiv:1907.04898, Python 2, MG 3.x converts it) is an independent NLO reference for
  the MSSM: use `restrict_default` (distinct masses), widths 0. MadLoop normalises the poles to the 4-dimensional
  Born: where our Born has an O(D-4) part (u ū → g̃ g̃) the single poles differ by (16/3) B₁/B₀ and the finite
  parts aren't comparable. MG names: MSSM `go ul ur dl ... b1 b2 t1 t2`; MRSSM UFO `go xglu~ sig8p`; sgluon UFO
  `sig8p`. The NLO generation of all squark pairs (190 FKS processes) needs more than 21 GB in one process: `set low_mem_multicore_nlo_generation True`
  and `set nb_core 4` (2.5 GB per process), with `TMPDIR` on a disk (11 GB of temporary files) and the model directory in `PYTHONPATH`.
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
