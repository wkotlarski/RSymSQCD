# Catani-Seymour subtraction

Status (2026-12-26): available for all processes (`ir_method = dipoles` in `[technical]`; the default is slicing), with diagram removal and diagram subtraction. All channels agree with
slicing (below). The library has unit tests.

## Check: p p → O O at NLO

`ancillary/catani_seymour/pp_OO.cpp` calculates NLO − LO of each channel with the existing Born, virtual and real matrix elements. In fb, 13.6 TeV, MSHT20nlo_as118,
m_t = 172.5 GeV; slicing with δ_S = 1e-5, δ_C = 1e-7, `--precision hard=4`:

| m_O, μ_R, μ_F [GeV] | channel | slicing | Catani-Seymour |
| --- | --- | --- | --- |
| 300, 300, 300 | q q̄ | 921.5(32) | 921.50(8) |
| | g g | 35920(170) | 35905.3(14) |
| | g q | −748.3(51) | −747.3(15) |
| | g q̄ | −362.6(11) | −362.35(53) |
| 1000, 1000, 1000 | q q̄ | 2.3802(50) | 2.38044(14) |
| | g g | 26.384(88) | 26.3774(3) |
| | g q | −3.0419(41) | −3.0429(7) |
| | g q̄ | −0.29897(31) | −0.29899(3) |
| 1000, 2000, 500 | q q̄ | 2.2347(45) | 2.23487(13) |
| | g g | 20.661(85) | 20.6537(3) |
| | g q | 0.5384(38) | 0.5374(7) |
| | g q̄ | −0.02409(29) | −0.02411(3) |
| 2500, 2500, 2500 | q q̄ [1e-4] | 6.8005(76) | 6.8012(2) |
| | g g [1e-3] | 5.061(10) | 5.06163(2) |
| | g q [1e-3] | −1.06658(68) | −1.06657(1) |
| | g q̄ [1e-5] | −1.7507(10) | −1.7507(<1) |

The differences are much smaller than the slicing errors: Vegas runs with quasi-random numbers, for which its error estimate is too large.

- The poles of V + I cancel to 1e-14 (g g) and 1e-15 (q q̄). ΣD/R → 1 in all soft and collinear limits, for g g and g q also at fixed azimuth, so the spin correlations are right.
- The result is independent of a cut on 2 p_a·p_i/ŝ between 1e-8 and 1e-11. Below ~1e-13 the existing real matrix element of g g is dominated by rounding (it differs
  by up to 2 % from that of the thesis there), and single points spoil the integral.
- R − ΣD of g q at small m_O needs more points: it cancels partly with K + P, and for ŝ ≫ m_O² the pair of O is light and the emission almost collinear.
- The Born of g g → O O is (spin) × (colour): [e₁·e₂ − 2 s (e₁·p_T)(e₂·p_T)/(t₁u₁)] · [u₁ FᵃFᵇ + t₁ FᵇFᵃ], t₁ = t − m², u₁ = u − m². All colour correlators have the same spin correlation
  and the same O(ε) part. This won't hold for other processes.

It tests all splittings of incoming partons, scalar emitters, I, K and P for them, colour and spin correlations and the scale dependence. Unequal masses, fermion emitters and Borns
with O(ε) parts are tested by the squark and gluino processes below.

## Why

With phase-space slicing S+HC and HnC are much larger than their sum, and δ_S, δ_C have to be chosen and varied for each process. A subtraction needs no cutoffs:

$$\hat\sigma_{\rm NLO} = \int_3 \Big[ R - \sum_{\rm dipoles} D \Big] + \int_2 \big[ V + B\otimes I \big] + \int_0^1 dx \int_2 B\otimes(K+P) .$$

## Which method

| | Catani-Seymour | FKS | Nagy-Soper |
| --- | --- | --- | --- |
| Subtraction terms per point, a + b → Q + Q′ + g | 12 dipoles, each with its own Born kinematics | soft, 2 collinear, 2 soft-collinear | fewer momentum mappings, with more complicated splitting functions |
| Integrated terms | analytic, process independent | analytic, tied to the variables E₅, θ₅; the soft one exists here (`matrixSoft_*`) | partly numerical for massive partons |
| Needs | colour- and spin-correlated Borns | colour-correlated Borns; spin correlations only for a local cancellation in φ | as Catani-Seymour |
| Pays off | few legs; a reusable library | few singular regions, matching to showers | many legs |

Nagy-Soper reduces the number of mappings for many legs, and has only advantages we don't need with two final-state particles.

FKS would be the smaller step for RSymSQCD alone. All final-state particles are heavy, so there are only the soft and two collinear regions, without the
partition of phase space that complicates FKS in general; its variables are those of `XSection_HnonC`, and the analytic S+HC parts carry over. It isn't
the more complicated method here.

Catani-Seymour is proposed nevertheless, because the dipoles are Lorentz invariant and independent of the process, so that they can be a library for other
programs as well (FlexibleSUSY). The formulas are published and can be checked one by one. The integration should not depend on the choice: it gets the
subtraction terms as a function of the phase-space point, so FKS remains possible, for example as a check.

## The library

`dipoles.hpp`: the unintegrated dipoles. `integrated.hpp`: `I_term` (one ordered emitter-spectator pair of the operator I) and `CollinearRemainder` (K + P of one
incoming parton, in the MS-bar scheme, as distributions in x), for massless incoming partons and massive fermions and scalars with any masses in the final state.
The tests compare the sum of the final-final terms (j,k) + (k,j) with a numerical integral of the unintegrated dipoles in D dimensions (fermions and scalars, unequal
masses, 1e-6); final-initial fermions are checked against scalars; the rest is tested by the sgluon pairs above.

`libs/catani_seymour`: C++17 and the standard library only, no process, no model, no fixed number of legs, functions of single
momenta. The caller supplies the correlated Borns, and applies the recoil of the initial-initial dipoles to all final-state momenta.

For FlexibleSUSY's decays the following would have to be added: final-state g → g g, g → Q Q̄, and dipoles with a massive coloured particle in the *initial* state (the
decaying one). [CDST] doesn't cover these; Basso, Dittmaier, Huss, Oggero, arXiv:1507.04676, do for one decaying particle.

## Dipoles needed here

p_a + p_b → p_3 + p_4 + p_5, where p_5 is the only massless final-state parton.

| Channel | Dipoles (emitter, spectator) |
| --- | --- |
| Born + gluon | (3,4), (4,3); (3,a), (3,b), (4,a), (4,b); (a,3), (a,4), (b,3), (b,4); (a,b), (b,a) |
| quark in the final state | for each leg that can split collinearly onto a Born: (a,3), (a,4), (a,b) |
| no collinear singularity | none |

The final-state splittings g → Q Q̄ and Q → Q′ + massless quark have no singularity, as all masses are large. On-shell resonances are treated as now (DR, DS): the DS term
is finite and separate from the dipoles.

## Correlated Borns

`generate_soft_eikonal.wl <Model> <nr> born` writes `<model>_<Born>_correlated_born_matrix.cpp` with

- `matrixCorrelated_<Born>`(α_s, s, T, order in Dminus4) = {B, B⟨T₁·T₂⟩, B⟨T₁·T₃⟩}. Colour conservation gives the others (`correlated_born` in `include/correlated_borns.hpp`). They are products
  with the Born, not ratios, because the O(ε) parts can have other colour correlations than the 4-dimensional Born (u ū → g̃ g̃);
- `matrixPolarisation_<Born>`(s, T, leg) = A for Borns with incoming gluons: for a linear polarisation e, B(e)/B = 1 + A cos 2φ, φ the angle between e and the scattering plane. The colour-summed A is used
  for all spectators: in the collinear limit only the sum over the spectators matters, and in each dipole the term with A integrates to 0 over the azimuth, so I, K and P don't change.

The generator checks the Casimirs, colour conservation and that the two polarisations sum to the Born.

## Integrated part

- **I(ε)**: [CDST] eq. `insop2`, with V^(S), V^(NS) for gluinos (as quarks, C_F → C_A) and squarks (app. C). Sgluons: as squarks with C_F → C_A.
- **K, P**: finite, a convolution in x. As everywhere in this program, the PDFs enter only through luminosities: with the Born at τ′ = xτ,

  $$\int d\tau\, L(\tau) \int_0^1 dx\, \hat\sigma_B(x\tau S)\, K(x) = \int d\tau' \hat\sigma_B(\tau' S) \int_{\tau'}^1 \frac{dx}{x}\, L(\tau'/x)\, K(x) ,$$

  so they need only the table of L(τ), not the PDFs at two momentum fractions as `luminosity_collinear` now. That part takes about half of the CPU time of a typical run. K depends also on s_ja and the masses, hence on
  the scattering angle.
- μ_F enters through P and the luminosities, and μ_R as before: the planned scale variation carries over.

## Conventions to settle before writing the integrated part

- **Prefactor.** LoopTools takes out r_Γ = Γ²(1−ε)Γ(1+ε)/Γ(1−2ε), [CS] 1/Γ(1−ε), the slicing part Γ(1−ε)/Γ(1−2ε). r_Γ Γ(1−ε) = 1 + O(ε³), so the term π²/6 V(0,−2) of the
  virtual part, which comes from the prefactor of the slicing formulas, should be absent here:

      V(0,0) − 2 V(1,−1) + 4 V(2,−2)

  Confirmed by the check above: with that term the result would be off by about 0.26 fb at m_O = 1 TeV, 50 times the error of the comparison.
- **O(ε) terms of the Born.** V multiplies its poles by the D-dimensional Borns. I(ε) has to multiply the correlated Borns with the same O(ε) terms; the generator keeps them (Dminus4).
- **Gluon polarisations.** The Borns are averaged over 2 polarisations of the incoming gluons but summed over D − 2, [CS] average over 2 − 2ε. This is a common factor of V and
  I ⊗ B, so it drops out of the finite sum if I multiplies the same D-dimensional Born; K and P then multiply the 4-dimensional one. Confirmed by g g and g q above.
- **Regularisation scheme.** Conventional dimensional regularisation (CDR) throughout, as in the rest of RSymSQCD: SUSY is restored by the counterterm of the
  quark-squark-gluino coupling. For virtual corrections in dimensional reduction (DR-bar calculations, for example FlexibleSUSY's SUSY models) I needs the known
  scheme-dependent constants (γ̃ of [CS], sec. 4 there), and α_s and masses the usual conversion. Not implemented.
- **Averages.** The colour factors T_R (g → q q̄) and C_F (q → g q) already relate Borns and real emissions averaged over their own colours. No further factor.

## The Rust crate of 2017

It has all four types of unintegrated dipoles, I(ε) for them, and was tested with H/γ* → b b̄, i.e. only for final-final dipoles. Compared with the papers (2026-12-26, by reading):

- V^(NS) for squarks (`ff_dipoles.rs`) has 2 Li₂(1−ρ_j²) + 2 Li₂(1−ρ_k²) where [CDST] app. C has each once;
- missing: incoming gluons and splittings that change the parton, spin correlations, K and P;
- masses of 1500 and scales are fixed in the code, and the poles of I are implemented only for final-final.

So the formulas here are taken from the papers. The crate is useful as a second implementation of the final-final functions.

## In the program

The channel lists are those of slicing. `dipole_process` (`include/correlated_borns.hpp`) puts the dipoles of a channel together from its Born and its collinear `kernels`: each Born matrix element is
looked up in `src/models/<Model>/correlated_borns.cpp`, which lists its correlated Born, its polarisation function and the kinds of its external particles. A channel without `kernels` has no dipoles.

`CollinearKernel::swapped` tells that the incoming partons are those of the Born matrix element in the opposite order, e.g. g u → … u with g → ū and the Born u ū. Slicing integrates over the
scattering angle and doesn't depend on it, so a wrong flag shows up only with dipoles: `test/dipole_limits.cpp` compares ΣD with the real emission in the soft and collinear limits of every channel, for the NoDR, DR and DS
matrix elements. Without the flags, or with the wrong sign of A, it fails.

`XSection_Dipoles` integrates it for two massive particles of any masses. The parts take the places of those of slicing in the output, with other names on the screen:

| JSON | on the screen | content | integration |
| --- | --- | --- | --- |
| `virtual` | Virtual + I | V + B⊗I | as V in slicing, in forked processes |
| `SC` | K + P | B⊗(K + P) with the PDF counterterms | adaptive in τ and x, fixed Gauss rule in rapidity |
| `HnonC` | Real - dipoles | R − ΣD, and the DS term | `XSection_HnonC` with the dipoles as a function and another map of phase space; points with 2 p_a·p_5/ŝ < 1e-10 are left out |

The accuracy `--precision hard=n` is relative to the largest part of the channel, as R − ΣD can be close to 0; without the other parts (`--enable-virt=0` etc.) it is relative to
R − ΣD itself, which takes much longer. The entry `technical parameters/ir_method` of the JSON file tells the method.

Scale and PDF uncertainties (`[uncertainties]` of the run card) work as with slicing ([integration.md](integration.md#scale-variation-and-pdf-members)). V + I and R − ΣD depend on μ_F and the
PDFs only through the luminosities. K + P is linear in ln μ_F: if μ_F is varied, it is calculated at μ_F and 2 μ_F, which gives all other scales.

### Squarks and gluinos compared with slicing (2026-12-26)

- 12 processes (MRSSM q̃_L q̃_R, q̃ q̃*, ũ_L ũ_L*, g̃ g̃̄, q̃ g̃; MSSM ũ_L ũ_R, ũ ũ, q̃ q̃, q̃ q̃*, ũ_L ũ_L*, g̃ g̃, q̃ g̃) at (m_q̃, m_g̃) = (1000, 1500) and (1500, 1000) GeV, 13.6 TeV, μ = 1250 GeV, DS with
  Γ/m = 1e-3, default precision: every channel agrees within 1.6σ, the totals within 1.2e-4. Dipoles take 1-19 s of wall time and 2.5-15 times less CPU time, and quote 7-19 times smaller errors.
- The 52 NLO test cards (NoDR, DR, DS, equal masses) against the stored slicing results: agreement except in the resonant channels of some DS cards with Γ/m = 0.1 and 1e-2, up to 5e-4 of the total. This is
  the effect of the next section: the two with the largest deviation, `pp_suLsuR_BMP2_DS` and `pp_suLsuR_BMP3_DS` (Γ/m = 0.1), agree at 1e-2, 1e-3 and 1e-4.

### Finite width in diagram subtraction

The DS matrix elements have the width in the resonant propagators, which breaks gauge invariance. They miss the collinear limit, the Born times the splitting function, by a relative amount ∝ Γ² at a fixed
point (~1e-3 at Γ/m = 1e-2, 1e-5 at 1e-3), and by O(1) within Γ of the resonance, so that the integral over phase space is roughly ∝ Γ. The rest is singular: the cross section contains a term ~ Γ ln(cut), in slicing with the
cut δ_C and here with the cut on 2 p_a·p_5/ŝ. Example, g q → q̃_L q̃_R* q in the MSSM, (1000, 1500), 13 TeV: slicing changes by 0.0048 fb per decade of δ_C at Γ/m = 1e-2, about 0.0005 fb at 1e-3; the total is 87 fb.

Total cross sections with dipoles, 13 TeV, μ = 1500 GeV (errors 0.004-0.005):

| Γ/m | MSSM q̃ q̃* (ũ, d̃) | MRSSM q̃ q̃* | MRSSM q̃_L q̃_R |
| --- | --- | --- | --- |
| 3e-2 | 87.135 | 64.701 | 57.391 |
| 1e-2 | 86.935 | 64.600 | 57.304 |
| 3e-3 | 86.868 | 64.568 | 57.274 |
| 1e-3 | 86.843 | 64.555 | 57.268 |
| 3e-4 | 86.839 | 64.557 | 57.266 |
| 1e-4 | 86.839 | 64.554 | 57.261 |

The default 1e-3 is within 1.2e-4 of the value at 1e-4; 1e-2 is up to 1.1e-3 too high in these cases. MG5_aMC + MadSTR doesn't show it: MSSM q̃ q̃* is 86.887(17) fb at Γ/m = 1e-2 and 86.870(16) fb at 1e-3 (two seeds each), to be
compared with the numbers above plus 0.043 fb for its reshuffling frame.

### Time and accuracy compared with slicing (2026-12-26)

p p → O O, simplified model, all channels, setup of the table above (δ_S = 1e-5, δ_C = 1e-7), Collier, 16 cores, on a busy machine (use the ratios only). The last column is the
deviation from a run with dipoles and `--precision hard=5`, 64.23165(52) fb.

| m_O = μ_R = μ_F = 1000 GeV | NLO [fb] | quoted error | CPU [s] | wall time [s] | deviation |
| --- | --- | --- | --- | --- | --- |
| dipoles, hard 3 | 64.215(22) | 3.4e-4 | 3.8 | 2.9 | −2.6e-4 |
| dipoles, hard 4 | 64.2315(35) | 5.4e-5 | 4.3 | 3.0 | −2e-6 |
| dipoles, hard 5 | 64.23165(52) | 8.1e-6 | 25 | 35 | |
| slicing, hard 2 | 64.2(41) | 6.4e-2 | 50 | 9 | −3.8e-4 |
| slicing, hard 3 | 64.20(48) | 7.5e-3 | 51 | 10 | −5.4e-4 |
| slicing, hard 4 | 64.239(88) | 1.4e-3 | 65 | 19 | 1.1e-4 |

With the default accuracy (hard 4) at the four points of the first table dipoles need 12-16 times less CPU time and 4.6-6.4 times less wall time, and quote errors 17-25 times smaller.
Slicing doesn't reach the quoted error of dipoles in a reasonable time, but its real errors are much smaller than the quoted ones (last column): for a real accuracy of a few 1e-4 the advantage is
a factor of about 13 in CPU time. Two reasons:

- S+HC costs about 10 s of CPU time per channel, which `--precision sc=4` instead of 6 hardly changes; K + P costs 0.3-0.7 s. The luminosities with two momentum fractions of S+HC could probably be made
  faster; this part of the advantage isn't one of the method.
- The hard part of slicing is large and cancels S+HC: 896 fb against a correction of 26 fb for g g, R − ΣD is 1.2 fb.

Slicing also has a cutoff error. For g g → O O at 13 TeV (MMHT2014, card `pp_OO_1000_NLO.ini`), slicing minus dipoles is −0.242 fb (−5e-3) at δ_S = 1e-3, −0.032 fb (−7e-4) at 1e-4
and 0.002-0.009 fb at 1e-5 and 1e-6 (within the noise), independently of δ_C. In both models: the MRSSM differs by the same −0.032 fb at 1e-4.

## Steps

1. Done: `libs/catani_seymour/test/dipoles.cpp` (mapped momenta, soft and collinear limits) and q q̄ → O O.
2. Done: sgluon pairs in the simplified model, all channels, with correlated Borns written by hand; compared with slicing.
3. Done: the integrated dipoles in the library, also for gluinos and unequal masses.
4. Done: the sgluon pair in the program, and the time compared with slicing (above).
5. Done: squark pairs, gluino pairs, squark + gluino, with DR and DS; correlated Borns from the generator.
6. Optional: dipoles restricted by a parameter α, whose independence is a strong check of I, K and P.
