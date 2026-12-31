# Matrix elements

## Signatures and conventions

| Function | Content |
| --- | --- |
| `matrixTree_*(αs, s, t, k)` | squared Born, coefficient of order k in D − 4 |
| `matrixVirt_*(αs, s, t, FiniteGs, n, k, μ)` | 2 Re(M_V M_B*), coefficient of (Dminus4)ⁿ εᵏ, k = 0, −1, −2 |
| `matrixSoft_*_{dp,sp,finite}` | soft limit integrated over the soft region: double pole, single pole, finite part |
| `matrixHard_*` | squared 2 → 3 matrix element; suffixes `_DR`, `_DS`, `_DS_res35`, `_DS_res45`: see [resonances.md](resonances.md) |

All are averaged over the spins and colours of the initial state and contain the symmetry factor of the final state.

D = 4 − 2ε and Dminus4 = −2ε. The virtual part is needed to second order in Dminus4, since it multiplies double poles. The finite part is

    V(0,0) − 2 V(1,−1) + 4 V(2,−2) + π²/6 V(0,−2)

where the last term comes from the different ε-dependent prefactors of the virtual and the soft part. The single pole is V(0,−1) − 2 V(1,−2).

The calculation is done in dimensional regularisation, with quark lines in D dimensions and two polarisations for external gluons (conventional
dimensional regularisation would have D − 2; the cross sections are the same, hep-ph/9610553): Born and colour-correlated Borns have terms of order ε, which the soft
and collinear parts use in the same way. One-loop programs normalise to the four-dimensional Born, so for a direct comparison of the finite parts
the virtual has to be generated with `HelicityME[Dimension->4]`.

### Pole cancellation

In units of α_s/(2π) times the Born, at each phase-space point: V + S = 0 for the double pole, and V + S + A₁ + A₂ = 0 for the single pole, with
A_q = C_F (2 ln δ_S + 3/2) and A_g = 2 C_A ln δ_S + (11 C_A − 2 n_f)/6 for the two incoming partons.

## Loop integrals

The matrix elements call the functions of `include/loop_functions.hpp`, which have the names and conventions of LoopTools and are calculated by LoopTools
or Collier (`loop_library` in the card; `ENABLE_LOOPTOOLS`, `ENABLE_COLLIER` in CMake, at least one is needed). Only `src/loop_functions/looptools_backend.cpp` includes LoopTools' header, which defines macros such as `Re`.

Collier normalises the integrals differently. The finite parts differ by π²/6 times the coefficient of 1/ε², which is absorbed in Collier's
parameter Δ_IR2. The poles are obtained from evaluations with different Δ. Collier's separate UV coefficients are not used: version 1.2.10
returns 0 for the derivative of B₀₀ at p² = m₁ = m₂ = 0, where (Δ_IR − Δ_UV)/12 is right.

Collier has two independent implementations. The default one, COLI, returns NaN at some special kinematics, for example for about half of the phase
space in the triangles and boxes with φ_O if m_φ² = 2 m_q̃² (m_O = m_q̃ = 2 m_g̃). `collier_wrapper.f90` repeats such integrals with the other one, DD.
If a partonic cross section still isn't finite, the program stops with an error.

Collier is the default if it is built in, and recommended. It is faster (15 to 40 % less CPU time for the virtual part), and it stays stable for very
heavy sgluons: with LoopTools the integration of g g → gluino pair doesn't finish for m_O above about 30 m_g̃ (fine at 30, not at 35; the program
warns), and that of the squark-antisquark pairs for m_O of about 700 m_q̃ (fine at 470).

## Renormalisation

Masses are on shell, α_s is MS-bar with five flavours; the heavy particles are subtracted from its running. Some properties of the MRSSM:

- The Dirac gluino makes the squark mass counterterm UV finite. **A missing or wrong squark mass counterterm therefore passes every pole check**; only the
  finite part, compared with an independent calculation, shows it.
- The one-loop β function of supersymmetric QCD in the MRSSM vanishes, so δg_s is UV finite.
- Squark loops renormalise only one of the two chiral components of the Dirac gluino: in general δZ_L ≠ δZ_R.
- The sgluons are φ_O (scalar, m² = m_O² + 4 m_g̃²) and σ_O (pseudoscalar, m = m_O). The mass of φ_O isn't a free parameter, and its counterterm
  follows from those of m_O and m_g̃. In the names of the counterterms P and S stand for φ and σ, *not* for pseudoscalar and scalar.
- In the model files `dMGl1` is δm_g̃, but `dMO21` is δm².

## Generators

`ancillary/generate_MEs` has the Mathematica programs (FeynArts, FormCalc) that write the files in `src/models`; run them as `wolframscript -file <script> <arguments>`
in a scratch directory, since FORM leaves temporary files.

| Step | Script |
| --- | --- |
| Born and virtual | `generate_virt.wl <Model> <nr>`: also checks gauge invariance and UV finiteness and prints the IR poles |
| soft limit | `generate_soft_eikonal.wl <Model> <nr>` (from colour-correlated Borns), then `partial_fraction_soft.wl`, then `integrate_soft.wl` |
| real emission | `generate_hard.wl <Model> <nr> <NoDR\|DR\|DS\|DRgl\|DSgl>`, then `optimize_hard.py <files>` |

The numbers of the processes are listed at the top of each script; they differ between the scripts. The models are `ancillary/models/<Model>.mod`. The directory `MRSSMQCD_UFO` next to them is a UFO model of the MRSSM for the comparison with MadGraph (Python 3).

### Size and speed

- The virtual is collected by loop functions, and each coefficient is simplified on its own with a time limit. `FullSimplify` of the whole expression scatters
  the loop functions: g g → ũL ũL* once had 35000 calls of 441 different ones and didn't compile in 16 GB.
- `optimize_hard.py` lets FORM rewrite the real emission (Horner scheme, common subexpressions), which makes it 2 to 4 times faster.
- Use `Dispatch` for the replacement lists of FormCalc's abbreviations, and never `Simplify` without `TimeConstraint`.

### Numerical stability

The real emission cancels strongly near the cuts, and even good expressions lose up to 8 digits there: compare them with relative tolerances.
Partial fractions can be much worse. When an internal line goes on shell for a soft parton, which happens for degenerate masses, terms cancel to all
digits, and one cross section was off by 11 %. `generate_hard.wl` therefore keeps the products of propagators, except for the files in
`keepPartialFractions`. For a new process compare both forms with a quadruple-precision evaluation at generic, soft and collinear points.

### FormCalc pitfalls

- `HelicityME` and `ColourME` need the arguments in the same order as `SquaredME`.
- Keep `FermionOrder -> None`. Fierz reordering is wrong in D dimensions and shifts the poles.
- `Eps` stands for −i ε(…). Terms with one `Eps` vanish in the real squared matrix elements.
- The gauge vectors of the physical polarisation sums have to be substituted after `PolarizationSum`; earlier, `ReadForm` silently returns an empty function.
