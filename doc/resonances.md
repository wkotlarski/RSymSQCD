# On-shell squarks and gluinos in the real emission

## The problem

The real emission can contain an intermediate particle that goes on shell. For m_g̃ > m_q̃, for example, u g → ũL ũR ū includes
u g → ũL g̃̄ followed by g̃̄ → ũR ū. That is squark-gluino production at LO with a decay: it is counted there, it isn't a correction to squark pair
production, and it diverges when the width of the gluino is neglected.

| Process | Heavier particle | Resonance |
| --- | --- | --- |
| squark pairs | gluino | gluino → squark + quark |
| gluino pairs | squark | squark → gluino + quark |
| squark + gluino | squark or gluino | the heavier one |

Which matrix elements a channel uses follows from the masses and from `scheme` in the run card (`select_hard` in `include/nlo_channel.hpp`,
`squark_gluino_hard` in `include/channel_lists.hpp`). If nothing can be on shell, the full matrix element is used, and `scheme` has no effect.

## Diagram subtraction (DS, the default)

The full matrix element, with a width Γ in the resonant propagators, minus the resonant contribution on the mass shell:

$$|M|^2(p)\, \frac{L(\tau)}{\hat s} \;-\; \sum_{\rm res} \frac{N(q)}{(s-M^2)^2 + M^2\Gamma^2}\, \frac{L(\tau')}{\hat s'} .$$

Here N is the squared resonant diagram without its propagator (`_DS_res35`: gluino, `_DS_res45`: squark). It is evaluated with the momenta q, the
point p moved onto the mass shell (`subtraction_term`):

1. The resonance keeps its three-momentum in the partonic centre-of-mass frame and gets the mass M.
2. Its decay products keep their directions in its rest frame; the other heavy particle keeps its momentum.
3. The energy of the final state changes by a factor r, so ŝ′ = r² ŝ and τ′ = r² τ.

The prescription is that of the MadSTR plugin of MadGraph5_aMC@NLO with `istr = 3` (Frixione et al., arXiv:1907.04898). Points to know when comparing:

- **Width.** Γ is a regulator. The result converges for Γ/m → 0 with corrections of order Γ/m; the default is 10⁻³. The corrections contain a term ∝ Γ ln δ_C: the width in the resonant
  propagators breaks gauge invariance, and near the resonance the matrix element misses the collinear limit. MSSM g q → q̃_L q̃_R* q at (m_q̃, m_g̃) = (1000, 1500) GeV, 13 TeV, S+HC + HnC in fb (integration errors
  0.003, but the same random numbers in each row; the total cross section of q̃ q̃* is 87 fb and has two such channels):

  | Γ/m | δ_C = 10⁻⁵ | 10⁻⁶ | 10⁻⁷ |
  | --- | --- | --- | --- |
  | 3·10⁻² | −0.6733 | −0.6597 | −0.6461 |
  | 10⁻² | −0.7153 | −0.7105 | −0.7057 |
  | 3·10⁻³ | −0.7307 | −0.7293 | −0.7275 |
  | 10⁻³ | −0.7355 | −0.7348 | −0.7344 |
  | 3·10⁻⁴ | −0.7368 | −0.7366 | −0.7361 |

  So a width of 10⁻² shifts the total by about 7·10⁻⁴, the default by less than 10⁻⁴.
- **Frame.** Step 1 depends on the frame, also for Γ → 0. MadSTR works in the frame of MadGraph's event generation (Born-like final
  state with p_z = 0), RSymSQCD in the partonic centre-of-mass frame. The difference was less than 0.1 % of the squark-pair cross section at the points examined.
- **Tails.** MadSTR rescales the momentum fractions of each event, so for r < 1 they stay below r. L(τ′) contains the regions above r as well. They
  are subtracted, with one sample per event in a seventh integration variable. Without this q′q̄′ → q̃ g̃ q̄ was off by 0.85 %.

**Prospino** (2.1) defines the subtraction term differently: for total cross sections it keeps ŝ (and so the flux and the luminosity) fixed, and subtracts only for
√ŝ > m_q̃ + m_g̃. Both are valid definitions, but the results differ: for q̃ q̃* and q̃ q̃ + c.c. in the MSSM at (m_q̃, m_g̃) = (1000, 1500) GeV and 13 TeV, Prospino is higher by 3.25 fb
(1.9 % and 1.0 %), all in the g q channels. The difference of the two subtraction terms alone is −3.18 to −3.30 fb, depending on Γ/m (`VALIDATION.md`).

The integration has one Vegas run for the general phase space and one for each resonance, generated according to its Breit-Wigner curve
(`resonant_phase_space`). Points at equal distances above and below the pole are averaged, which cancels the leading fluctuations. Each run has its own grid.

## Diagram removal (DR)

The resonant diagrams are left out of the amplitude. This needs no width, but:

- it breaks gauge invariance; the result depends on the vector η of the physical polarisation sums. It is fixed in the matrix elements to the
  momentum of the other incoming parton, as in 1707.04557, whose Fig. 7 shows the dependence on it (at most 0.1 % of the cross section for the vectors η₋ there);
- it also removes the interference of the resonant with the other diagrams;
- the matrix element of g g → q̃ g̃ q̄ was not generated, since FORM fails on the expression. Squark-gluino production with DR is refused, unless the masses
  are equal.

Every particle that can be resonant has to be removed. In u d → ũL g̃ d, for example, the squark in the s channel is a d̃.

## DR or DS?

They differ by the interference, a real ambiguity in the definition of the process: 1 to 4 % of the cross section in the comparisons for squark pairs in
`VALIDATION.md`. DS is the default, because it is gauge invariant for Γ → 0, available everywhere, and the choice of the
NNLL-fast-MRSSM grids.
