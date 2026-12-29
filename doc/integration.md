# Integration

## Contributions

At NLO the cross section of a channel is the sum of

- the Born (B) and the virtual corrections (V), with the 2 → 2 phase space;
- the real emission in the soft region, parton energy E₅ < δ_S √ŝ/2, and in the hard-collinear region, 1 ∓ cos θ₅ < δ_C (S+HC). There the
  matrix elements are replaced by their limits and integrated analytically over the emitted parton, together with the PDF counterterms;
- the rest of the real emission (HnC), integrated numerically with the full 2 → 3 matrix element.

The program prints them as Born, Virtual, "Soft + collinear" and "Hard, non-collinear"; in the JSON file they are `born`, `virt`, `sc` and `hard`, as in `--precision`.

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

## Scale variation and PDF members

The scales can be varied in one run (`[uncertainties]` of the run card), as the partonic cross sections are needed only once:

- **μ_R** needs no integration. With K = α_s(ξμ_R)/α_s(μ_R), the Born B and the sum C of the other parts at the central μ_R (and any μ_F),

$$\sigma(\xi\mu_R) = K^2 B + K^3 \left[ C + \frac{\alpha_s(\mu_R)}{2\pi} \beta_0 \ln\xi^2\, B \right], \qquad \beta_0 = 11 - \tfrac{2}{3} \cdot 5,$$

  as only the renormalisation of α_s, with 5 flavours, brings in ln μ_R (`scale_variation` in `src/uncertainties.cpp`). It holds for every channel. A process whose
  Born isn't O(α_s²), or with other renormalised couplings or MS-bar masses, would need a different formula.
- **μ_F** changes the PDFs and the ln μ_F of the collinear part. `XSectionParameters::pdf_tables` holds a `PDFTable` for the central μ_F and for every other one. The matrix
  elements are evaluated once per point and multiplied by the luminosities of all tables. The first table alone decides about the integration points and the
  accuracy; `XSection::variations` returns the results of the others. For the hard part they are summed next to Vegas, with Vegas' own weights of the
  points and iterations, and not as further components, which would change its grid. The same sum for the central integrand has to reproduce Vegas' result (checked in every run).

- **PDF members** are further tables. If α_s(μ_R) of a member differs from that of the central one by a factor k, the Born is rescaled with k² and the other parts with k³
  (`pdf_variation`); LHAPDF's `PDFSet::uncertainty` then calculates the uncertainty.

The envelopes are taken over the factors of one scale, over all combinations, and over those with 1/2 ≤ ξ_R/ξ_F ≤ 2 (`ScaleChoice::restricted`), the region of
[arXiv:0804.2800](https://arxiv.org/abs/0804.2800); for the factors 1/2, 1, 2 that is the 7-point variation. `total_uncertainty` adds the last one (or that of the only
scale varied) and the PDF uncertainty at the central scales linearly, as NNLL-fast does ([arXiv:1607.07741](https://arxiv.org/abs/1607.07741)). In the JSON output they are
`uncertainties/scale/<order>/relative envelope/mu_r and mu_f, ratio at most 2` and `uncertainties/scale and pdf`.

The tables after the first need only the difference to the central result (`XSection::for_all_pdfs`): both are calculated with 3-point Gauss rules between the PDF
knots, instead of the 7 or 15 points of the central result, and the difference is added to that. All members share the x knots, so a point is located once
(`PDFTable::locate`) and the splitting kernels, logarithms and matrix elements are calculated once for all of them.

So the central cross section doesn't depend on whether uncertainties are calculated, and most of the statistical error of the hard part cancels in the ratios. Separate runs at the
varied scales agree within ~10⁻⁵, much less than their error: they use the same random numbers, but adapt the grid to a different integrand.

## Accuracy

`--precision born=n,virt=n,sc=n,hard=n` (any of them) asks for the accuracy 10⁻ⁿ of a part, relative to its value, not to the
cross section. S+HC and the hard part have opposite logarithms of the cutoffs and largely cancel: for `run_card.ini` they are −0.1262 and +0.1300 fb, and the
NLO cross section is 0.0148 fb, so an error of 10⁻⁴ of the hard part is one of 9·10⁻⁴ of the cross section (reached: 5.5·10⁻⁴). The smaller the cutoffs, the
larger this factor. S+HC doesn't limit the accuracy: its default is n = 6, and the quadrature reaches ~10⁻⁸. The error of the sum is calculated from the
absolute errors of the parts, so it is right in any case. For the hard part that isn't always a sensible
target, and it is then absolute:

- With diagram subtraction the hard part is small, as the resonance is subtracted. The target is 10⁻ⁿ |S+HC|, since it is with S+HC that the
  logarithms of the cutoffs cancel.
- Channels without a Born contribute little. They are integrated after the others, with at least 10⁻ⁿ |σ|/√(number of channels) as the target, where σ is the
  sum of the channels with a Born. Otherwise most of the run would go into channels that don't matter.

If a channel is calculated alone (`--subprocess`), the second rule can't apply, so it may take longer than within the process.
`--verbosity hard=1` prints the absolute targets. They are what is asked for; what was reached is the error of the result, and if it's larger because the
maximum number of evaluations was used, a warning says so.

## Parallelism

- Virtual and soft + collinear: the τ nodes are evaluated in forked processes (`quadrature::map_in_processes`), because LoopTools has global state.
  `CUBACORES` sets their number, by default all cores. The nodes are dealt out in turn, as the cost of a node grows with ŝ.
- Hard part: the integrand is evaluated in threads (`std::execution::par`, oneTBB), in batches of 10⁵ points; Cuba's own forking is switched off.

A fork after the thread pool has been created can hang in rare cases: rerun, or set `CUBACORES=0`.

The cache of the loop library is cleared after every phase-space point. It would otherwise grow with their number until the memory is full.
