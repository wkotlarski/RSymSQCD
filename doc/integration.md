# Integration

## Contributions

At NLO the cross section of a channel is the sum of

- the Born (B) and the virtual corrections (V), with the 2 → 2 phase space;
- the real emission in the soft region, parton energy E₅ < δ_S √ŝ/2, and in the hard-collinear region, 1 ∓ cos θ₅ < δ_C (S+HC). There the
  matrix elements are replaced by their limits and integrated analytically over the emitted parton, together with the PDF counterterms;
- the rest of the real emission (HnC), integrated numerically with the full 2 → 3 matrix element.

The program prints them as Born, Virtual, "Soft + collinear" and "Hard, non-collinear"; in the JSON file they are `tree`, `virtual`, `SC` and `HnonC`.

This is phase-space slicing with two cutoffs (Harris and Owens, hep-ph/0102128). S+HC and HnC depend on ln δ_S and ln δ_C and are much larger
than their sum. The sum depends on the cutoffs only through the terms neglected in the limits, which vanish for δ → 0; δ_C ≪ δ_S is assumed.
Varying the cutoffs is a check of the matrix elements and of the integration.

The renormalisation scale enters in α_s and the virtual part, the factorisation scale in the PDFs and the collinear part.

## Luminosities

Matrix elements don't depend on the boost of the partonic system. All parts are therefore written as

$$\sigma = \int_{\tau_0}^1 d\tau\, L(\tau)\, \hat\sigma(\tau S), \qquad
  L(\tau) = \sum_{ij} w_{ij} \int_\tau^1 \frac{dx}{x}\, f_i(x)\, f_j(\tau/x),$$

and the PDFs enter only through luminosities (`XSection::luminosity`). In the collinear part the luminosities also carry the dependence on the
momentum fractions x and z. This removes one or two dimensions from the integrals.

The PDFs are needed only at one factorisation scale. At fixed Q, LHAPDF's bicubic interpolation is a cubic in ln x between two x knots, so
`PDFTable` tabulates its coefficients once per run and gives the same values up to rounding (10⁻¹⁴ of the largest parton density), several times faster:
S+HC takes about a third of the CPU time. Each interval is compared with LHAPDF when the table is built; where the cubic doesn't hold
(densities that LHAPDF cuts off at 0, other interpolators, x below the grid) LHAPDF is called.

Two properties of PDF sets matter:

- **Knots.** LHAPDF interpolates between grid points in x, and the derivatives jump there. The integrals over momentum fractions are split at the
  knots and use fixed Gauss rules in between (`PDFTable::x_knots`, `luminosity_breakpoints`). Without the split, adaptive rules don't converge: the
  collinear subtraction (f(x/z) − f(x))/(1 − z) acts like a derivative of the PDF.
- **Sign.** PDFs beyond LO needn't be positive. Antiquark PDFs turn negative at large x in some sets, and so can L(τ), for heavy final states
  already at the threshold. Code that takes ln L has to allow for that.

## Integrators

| Class | Part | Method |
| --- | --- | --- |
| `XSection_Tree` | B | adaptive Gauss-Kronrod in β = √(1 − τ₀/τ), in which the integrand is smooth at threshold, and in T |
| `XSection_Virt` | V | the same |
| `XSection_SC` | S+HC | the same τ integral, over soft and Born functions times luminosities |
| `XSection_HnonC` | HnC | Vegas (Cuba) in 6 dimensions, a 7th for diagram subtraction |

The first three are deterministic. Their errors are the differences of the Kronrod and the Gauss rules: conservative estimates, not standard
deviations. The error of the hard part is statistical.

**Collinear part.** Near z → 1 the integrand has only the integrable singularity ln(1 − z). The map 1 − z = δ_S + (1 − x − δ_S)(1 − v)³ handles it
also for δ_S = 0, which occurs for off-diagonal splittings. A logarithmic map in 1 − z makes the integrand fall exponentially, and fixed rules
then miss a part of it.

**Hard part.** The variables of the phase-space map (`phase_space`) are the logarithms of τ, of E₅ and of 1 ∓ cos θ₅, the energy of a heavy particle
and two angles: the cuts are edges of the unit cube, and the soft and collinear singularities are flat. L(τ) is interpolated from a table, built
once per channel: ln L where the neighbouring nodes are positive and of similar size, else L itself.

## Accuracy

`--precision-born`, `-virt`, `-sc` and `-hard` ask for the accuracy 10⁻ⁿ of a part, relative to its value. For the hard part that isn't always a sensible
target, and it is then absolute:

- With diagram subtraction the hard part is small, as the resonance is subtracted. The target is 10⁻ⁿ |S+HC|, since it is with S+HC that the
  logarithms of the cutoffs cancel.
- Channels without a Born contribute little. They are integrated after the others, with at least 10⁻ⁿ |σ|/√(number of channels) as the target, where σ is the
  sum of the channels with a Born. Otherwise most of the run would go into channels that don't matter.

If a channel is calculated alone (`--subprocess`), the second rule can't apply, so it may take longer than within the process.

## Parallelism

- Virtual and soft + collinear: the τ nodes are evaluated in forked processes (`quadrature::map_in_processes`), because LoopTools has global state.
  `CUBACORES` sets their number, by default all cores.
- Hard part: the integrand is evaluated in threads (`std::execution::par_unseq`, oneTBB); Cuba's own forking is switched off.

A fork after the thread pool has been created can hang in rare cases: rerun, or set `CUBACORES=0`.

The cache of the loop library is cleared after every phase-space point. It would otherwise grow with their number until the memory is full.
