# Testing

Configure with `-DENABLE_TESTS=On`, then

| Command | Tests | Time |
| --- | --- | --- |
| `ctest --test-dir build -LE 'LO\|published'` | matrix elements, poles, run card, options | seconds |
| `ctest --test-dir build -L '^LO$'` | LO cross sections | seconds |
| `ctest --test-dir build -L NLO` | NLO cross sections | minutes each |
| `ctest --test-dir build -L published` | tables of publications | minutes each |

`-L LO` alone also matches `NLO`. Continuous integration runs only the matrix elements and the LO cross sections, after a push.

## Unit tests

`test/{MRSSM,MSSM,Sgluons}_matrix_elements.cpp` cover every matrix-element function: values from MadGraph and MadLoop, pole cancellation, limits of diagram
subtraction, and stored values. With both loop libraries built in, the tests with virtual matrix elements run with each of them. Some compare to the last
digits and can fail with other compilers or flags without anything being wrong.

## Cross sections

The cards are in `test/run_cards`, the results in `test/ref_outputs`. `test/compare_json_outputs.rb` compares each part of each channel (called with two JSON files, it compares these without running the program); they must agree within 3.5 standard
deviations or 10⁻⁵. Together the cards cover every process and every treatment of resonances.

To replace a reference, run the card with `--output` and copy the file. Say in the commit message why it changed, and by how much.

The `published` tests reproduce the tables of arXiv:1707.04557, of the thesis arXiv:1611.06622 and of the RSymSQCD paper. Rows that are known to be different are disabled, with the
reason given in `test/CMakeLists.txt`.

## Coverage

Configure with `-DENABLE_COVERAGE=On`, run the tests, then `utils/coverage.sh build`.

## Comparing with other programs

Results are in `VALIDATION.md`. What has to be known to get agreement:

**MadGraph5_aMC@NLO**

- `fks_Sij.f` of the 2.x versions loses a part of the real emission if a massive colour octet is in the final state: −0.4 % for sgluon pairs at 1 TeV, more for lighter
  ones. The damping factor must be applied only for massless `j_fks`.
- MadLoop's counterterms are wrong for the Dirac gluino of the MRSSM. Use GoSam with counterterms of your own, or channels without a gluino.
- Values in the parameter card must not be longer than 20 characters, or the exponent is cut off without a warning.
- The error of narrow peaks can be underestimated: compare several seeds.
- MadLoop's first evaluations are a test phase without stability checks. Evaluate each point several times and use the last result.

**MadSTR** drops a part of the subtraction term if the resonance is much heavier than the final state (`get_pdf_flux_ratio` in `transform_os.f` compares energies in
the wrong frame). Remove that line; the test x > 1 after it is right.

**GoSam with MadSTR.** MadSTR needs a gluino width, but GoSam would use it in the t-channel propagators as well. Give GoSam its own parameter card, with zero width.

**Prospino** leaves the b quark out of the squark-gluino luminosity, and uses made-up widths in one self-energy of gluino pairs (−0.25 % at m_q̃ = 1000 GeV, m_g̃ = 1500 GeV).
Its cut between soft and hard radiation (`DEL` = 10⁻⁴ m² in `Pro2_sq_gl/hadron*.f`) lowers squark pairs by 0.1 %, gluino pairs by 0.2 % and squark + gluino by 0.35 % at the masses of `VALIDATION.md`; use 10⁻⁶ for precise comparisons.
With an on-shell squark or gluino its subtraction term is defined differently (fixed ŝ, only above the threshold): 1-2 % for squark pairs at the same masses, 0.3 % for squark + gluino at (1500, 1000) GeV.
