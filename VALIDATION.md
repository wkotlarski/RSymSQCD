# Validation of RSymSQCD: comparison data

As of 2026-12-27. All three models (MRSSM, MSSM, sgluon simplified model) agree with independent codes: matrix
elements to 3e-11 or better, cross sections within the statistical errors. The open deviations are listed at the end.

Cross sections are in fb. Unless stated otherwise: 13 TeV, MMHT2014nlo68cl, two-cutoff slicing with δS = 1e-4 to 1e-5
and δC = 1e-5 to 1e-6, top mass 172-173 GeV. Benchmark of the MRSSM point checks: m_q̃ = 1500 GeV (all squarks),
m_g̃ = 1000 GeV, m_O = 5000 GeV, α_s = 0.1184.

## References

| Reference | Version | Used for |
| --- | --- | --- |
| MadGraph5_aMC@NLO standalone | 2.9.27 | Born and real-emission matrix elements at phase-space points |
| MadGraph5_aMC@NLO + GoSam OLP | 2.9.27 + 2.1.1 | Full NLO cross section of a squark pair |
| MadGraph5_aMC@NLO + GoSam + MadSTR | 2.9.27 + 2.1.1 | Squark pairs with an on-shell gluino (DR and DS) |
| GoSam, with hand-coded counterterms | 2.1.1 | Virtuals with gluino exchange |
| MadLoop | 2.9.27 | Virtuals without gluino counterterms (gg, d d̄) |
| Prospino | 2.1 | MSSM squark + gluino, squark and gluino pairs |
| MG5_aMC 3.8.1 with the MSSMatNLO UFO (arXiv:1907.04898) | 3.8.1 | MSSM: all Born, real-emission (NoDR, DR) and virtual matrix elements (MadLoop); NLO cross sections |
| NNLL-fast-MRSSM NLO grids | | MRSSM squark pairs |
| PhD thesis, arXiv:1611.06622, Tab. 7.1 and 7.2 | | Sgluon simplified model |
| arXiv:1707.04557 | | MRSSM squark pairs |

## Matrix elements vs MadGraph standalone

Each Born and real-emission matrix element agrees with MadGraph at 8 or more phase-space points. DS rows use a width
of 1e-9 off resonance, so they test the full matrix element of the DS code.

| Model | Process | Matrix elements | Max. relative deviation |
| --- | --- | --- | --- |
| MRSSM | q q̄, gg → q̃ q̃*; qq → q̃ q̃ | Born, all channels | 1e-15 |
| MRSSM | Squark pairs | Real emission, 9 channels (uu, gu → ũL ũR ū, u ū, d d̄, gg, gu, g ū, gd, g d̄) | 3e-11 |
| MRSSM | q q′ → q̃ q̃′ g covered by uu → ũL ũR g: u d → ũL d̃R g at (p1, p2) + (p2, p1) = uu → ũL ũR g; also u s, and b b → b̃1 b̃2 g = uu (massless b); u d → ũR d̃L g = u d → ũL d̃R g; u d → ũL d̃L g has no diagrams (R-symmetry). The u d term alone is 12-99 % of uu, so the identity isn't trivial (MG only, 2026-12-22) | Real emission, MG vs MG | 2.2e-16 |
| MRSSM | u d̄ → ũL d̃L* | Born | 9e-16 |
| MRSSM | u d̄ → ũL d̃L* g | Real emission | 9e-13 |
| MRSSM | g u → ũL d̃L* d | Real emission, no DR / DS | 1.7e-11 / 2.5e-13 |
| MRSSM | Dirac gluino pair | Born u ū, gg; real u ū, gg, gu (no DR and DS) | 2.4e-13 |
| MRSSM | u g → ũL g̃̄ | Born; real ug; no DR and DS/DSgl for 6 channels | 2e-13 |
| MRSSM | σ_O pair | Born u ū, gg | 1e-14 |
| MRSSM | σ_O pair | Real u ū, gg, gu, g ū | 1.3e-13 |
| Sgluon model | O pair | Real emission, all channels | 4e-12 |

## Virtuals

The IR poles cancel in V + S + 2·A1 (single pole) and V + S (double pole) in every process, in units of
(α_s/2π)·Born, with A1_q = C_F(2 ln δS + 3/2) and A1_g = 2 C_A ln δS + (11 C_A − 10)/6.

| Model | Process | Reference | Max. relative deviation |
| --- | --- | --- | --- |
| MRSSM | u ū, d d̄ → ũL ũL*; uu → ũL ũR (finite and poles) | GoSam | 5e-11 |
| MRSSM | ud → ũL d̃R, θ and π − θ | uu → ũL ũR | 5e-11 |
| MRSSM | gg → ũL ũL* (finite and poles) | MadLoop / GoSam | 1e-13 / 6e-13 |
| MRSSM | u ū → g̃ g̃̄, finite and single pole (HV-like virtual) | GoSam, derivative step → 0 | 7e-13 / 3e-12 (with the step h = 1e-3 of the two-point derivative in the hand-written chiral counterterm: 3e-6, scaling as h²) |
| MRSSM | u g → ũL g̃̄ (finite and poles) | GoSam | 5e-11 at (m_q̃, m_g̃, m_O) = (1500, 1000, 5000), (1000, 1500, 5000), (1200, 1250, 600) GeV; 2e-10 at (800, 1700, 1e5) |
| MRSSM | gg → g̃ g̃̄, finite and single pole | GoSam | 3e-11 / 3e-12 |
| MRSSM | gg, u ū → σ_O σ_O, finite and single pole (9 points, 2 mass sets) | GoSam | 1.1e-10 / 2.2e-11 |
| MRSSM | gg → g̃ g̃̄ | MadLoop, integrated virtual (m_g̃ 500) | 8048.8(3.1) vs 8046.3 fb |
| MRSSM | Squark pairs, gluino pair, u g → ũL g̃̄, σ_O pair, u d̄ → ũL d̃L* | Pole cancellation | 2e-11 |
| MRSSM | σ_O pair, finite part for m_g̃ = m_q̃ = 1e5 GeV | Sgluon model | 1.4e-4 (gg), 3.6e-4 (u ū), falling as 1/M² |
| Sgluon model | gg, q q̄ → O O | MG5_aMC virtual-only run (integrated) | 6.689 vs 6.690 fb |
| Sgluon model | gg, q q̄ → O O | Pole cancellation, 50 points | 1e-13 |

Values at one point (√s = 6 TeV, t = -22208172 GeV², as in App. C of 1707.04557; 2026-12-29) for u ū, gg → g̃ g̃̄, u g → ũL g̃̄ and u ū, gg → σ_O σ_O:
RSymSQCD and GoSam agree to 1e-13 (Born, poles, finite part), LoopTools and Collier to 3e-14. They are listed in the paper and
checked by `MRSSMVirtualMatrixElementTest.NewProcesses`; for u ū → g̃ g̃̄ both contain
the value with the D-dimensional Born; GoSam's (4-dimensional Born) was converted with the difference of the soft and collinear parts, to 1e-14.

u g → ũL g̃̄ (2026-12-25; 6 points per mass set, μ = 1000 to 3000 GeV, absolute deviations in units of α_s/2π Born) uses hand-written GoSam
counterterms: the field constants of the external legs (the gluino's λ and χ components separately), δg_s, and the mass
counterterms of the internal squark and gluino. Its Born has no O(ε) part, so the finite parts compare directly. Leaving out the squark mass,
gluino mass or chiral gluino counterterm moves the finite part by 0.006 to 17; the squark mass counterterm doesn't show up in the poles.

The gluino-pair finite parts can only be compared with a 4-dimensional (HV-like) Born: in CDR each colour-correlated
Born has its own O(ε) part. The CDR and HV results for V + S + C agree to 1e-11. MadLoop's own counterterms with the
Dirac gluino are wrong, so GoSam is the reference for gluino-exchange channels.

## MRSSM cross sections

| Process | Setup | RSymSQCD | Reference | Agreement |
| --- | --- | --- | --- | --- |
| pp → ũL ũL* | BMP1, μ = 1500 GeV | 0.514494(28) | MG5_aMC + GoSam 0.514428(91) | 0.7σ |
| pp → ũL ũL* | BMP2, μ = 1500 GeV, DR | 0.30107(20) | MG5_aMC + GoSam + MadSTR istr=1 0.300923(55) | 0.7σ |
| pp → ũL ũL* | BMP3, μ = 500 GeV, DR | 520.2(7) | MG5_aMC + GoSam + MadSTR istr=1 520.31(9) | 0.2σ |
| pp → q̃_L q̃_R | m_q̃ 1500, m_g̃ 2000, m_O 100 TeV, DR / DS | 6.3999(38) / 6.3300(38) | MG5_aMC + GoSam + MadSTR 6.4005(36) / 6.3313(16) | 0.1σ / 0.3σ |
| pp → q̃_L q̃_R | BMP1 | 19.712(11) | MG5_aMC + GoSam 19.716(5) | 0.3σ |
| pp → q̃_L q̃_R | BMP2, DR / DS | 5.9129(38) / 5.8453(38) | MG5_aMC + GoSam + MadSTR 5.9117(14) / 5.8478(13) | 0.3σ / 0.6σ |
| pp → q̃_L q̃_R | BMP3, DR | 172.29(18) | MG5_aMC + GoSam + MadSTR 172.29(4) | 0.0σ |
| pp → q̃ q̃ (ss) | m_q̃ 1500, m_g̃ 2000, m_O 100 TeV, DR | 6.4325(38) | MadSTR istr=1 (DR) 6.4331(36) | 0.1σ |
| pp → q̃ q̃ (ss) | same, DS, Γ/m 1e-2 / 1e-3 | 6.3581(38) / 6.3558(38) | MadSTR istr=3 6.3595(16) (1e-2); grid 6.3536(38) | 0.3-0.8σ |
| pp → q̃ q̃ (ss) | m_q̃ 500, m_g̃ 3000, DR | 54.269(53) | MadSTR istr=1 54.246(37) | 0.4σ |
| pp → q̃ q̃ (ss) | m_q̃ 500, m_g̃ 3000, DS, Γ/m 1e-2 / 3.3e-3 | 56.290(53) / 56.305(53) | MadSTR istr=3, corrected 56.288(42) / 56.304(67) | 0.0σ |
| pp → q̃ q̃ (ss) | m_q̃ 500, m_g̃ 2000, DS, Γ/m 1e-2 | 203.76(18) | MadSTR istr=3, corrected 203.92(19) | 0.6σ |
| pp → q̃ q̃ (ss) | m_q̃ 1000, m_g̃ 3000, DS, Γ/m 1e-2 | 11.550(9) | MadSTR istr=3, corrected 11.548(8) | 0.2σ |
| pp → q̃ q̃ (ss) | NNLL-fast grid, 13 TeV, 25 points in m_q̃, m_g̃ = 0.5-3 TeV, m_O 2 and 100 TeV | | NNLL-fast grid | −0.14 to +0.08 %, mean −0.01 %, ≤ 1.1σ |
| pp → q̃ q̃* (sb) | NNLL-fast grid, 13 TeV, 28 points, same range | | NNLL-fast grid | −0.19 to +0.14 %, mean 0.00 %, ≤ 1.7σ |
| ss / sb | NNLL-fast grids, 13.6 TeV, 8 / 6 points, same range | | NNLL-fast grid | −0.13 to +0.09 %, ≤ 1.3σ / −0.13 to +0.19 %, ≤ 1.7σ |
| Paper tables, squark pairs | 1707.04557 draft setup | | Draft tables | within 1σ, except the BMP1 gu (DR) row of the draft, which predates the DR fix |

"ss" is pp_sqLsqR+cc, "sb" is pp_sqsqdagger; q̃_L q̃_R is pp_sqLsqR, i.e. ss without the charge-conjugate process. The ss,
sb and 1500, 2000 rows use the set-up of the NNLL-fast grids: PDF4LHC21_40_pdfas, μ = m_q̃.

The NNLL-fast grids use DS (MadSTR istr=3, Γ/m = 3.2e-3). With m_g̃ just above m_q̃, RSymSQCD with DR is up to 2 % higher;
that is the DR − DS difference, shown by the MadSTR runs above. The grid comparison uses the scheme of the grid.

**MadSTR and the ss grids at light squarks and heavy gluinos.** There the ss grids are too high, and the grid rows above leave
these points out:

| √S, m_q̃, m_g̃, m_O | Grid | RSymSQCD, DS | Grid / RSymSQCD − 1 |
| --- | --- | --- | --- |
| 13 TeV, 500, 2000, 100 TeV | 205.03(12) | 203.76(18) | +0.6 % |
| 13 TeV, 500, 3000, 100 TeV | 58.73(5) | 56.29(5) | +4.3 % |
| 13 TeV, 1000, 3000, 100 TeV | 11.574(8) | 11.550(9) | +0.2 % |
| 13.6 TeV, 500, 2000, 100 TeV | 228.49(16) | 227.00(20) | +0.7 % |
| 13.6 TeV, 500, 3000, 100 TeV | 66.07(5) | 63.29(6) | +4.4 % |
| 13.6 TeV, 500, 3000, 2 TeV | 59.82(4) | 56.58(6) | +5.7 % |
| 13.6 TeV, 1000, 3000, 100 TeV | 13.608(12) | 13.594(10) | +0.1 % |

Cause: `get_pdf_flux_ratio` in MadSTR's `transform_os.f` sets the on-shell subtraction term to 0 if the energy of a reshuffled
incoming parton exceeds the beam energy. MadGraph passes the momenta in the frame where the squark pair has p_z = 0, not in the
lab frame, so points with x < 1 lose the term too, and their on-shell gluino stays in the cross section with a weight ∝ 1/Γ.
"Corrected" in the table further up means that line removed (the test x > 1 follows it). Checks (2026-12-25):

- With the line removed MadGraph agrees with RSymSQCD (three rows above, at two widths for 500, 3000).
- The subtracted real emission of MadSTR and RSymSQCD agrees point by point; the condition above reproduces MadSTR's zeros exactly.
- The dropped terms of the u g channel (500, 3000, Γ/m 1e-2) integrate to 0.1517(16) fb with MadGraph's integrator and to
  0.1504(6) fb with an independent program.
- Released MadSTR gives less than the full effect, because the narrow peak is undersampled: in the u u channel, runs of 2 million
  points show 0.108(16) fb with underestimated errors (0.073 fb if weighted with them), runs of 20 million 0.155(8) fb.
- GoSam and RSymSQCD virtuals agree at these masses to 1e-6, and the DR results agree (54.269(53) and 54.246(37) fb).

The full size of the terms, relative to the grid, is above 0.1 % at 85 of the 325 mass points with m_g̃ > m_q̃ (m_q̃ ≤ 1.4 TeV,
m_g̃ ≥ 1.4 TeV), above 1 % at 32 (m_q̃ ≤ 0.9 TeV, m_g̃ ≥ 1.9 TeV) and at most 6 % (500, 3000), nearly the same at 13 and 13.6 TeV. The
grids contain a random part of it. sb is not affected within 0.2 %: its cross section is about 90 times larger there.

The DS results depend on the frame in which the on-shell reshuffling keeps the momentum of the resonance: RSymSQCD uses the partonic
centre-of-mass frame, MadSTR the frame where the Born-like final state has p_z = 0. The shift stays finite for Γ → 0, i.e. it is part of the
scheme ambiguity of DS. In MadSTR's frame ss is 0.04 % higher at m_q̃ 1500, m_g̃ 2000 and at BMP2, 0.08 % higher at 1000, 1500 and 0.01 % lower
at 500, 3000 (all at Γ/m = 1e-2). The section "High-precision comparison" lists it for each process.

The MRSSM gluino-pair, squark + gluino and σ_O results are also checked by pole cancellation, δS/δC independence and, where
possible, a limit:

| Process | Setup | LO | NLO | K | Checks |
| --- | --- | --- | --- | --- | --- |
| pp → g̃ g̃̄ | m_q̃ 1500, m_g̃ 1000, μ 1000, DR / DS 1 % | 296.606 | 493.52(52) / 491.12(52) | 1.664 / 1.656 | δS 1e-4 vs 1e-5, δC 1e-6 vs 1e-7 |
| pp → q̃ g̃ + c.c. | m_q̃ 1500, m_g̃ 1000, μ 1250 | 152.01 | 247.272(242) | 1.627 | δS, δC 1e-4..1e-6 within 0.5σ |
| q g → q̃ g̃ (+g) + c.c., 13.6 TeV, MSHT20nlo_as118, m_O 5000 | m_q̃ 1000, m_g̃ 2500 / exchanged, μ 1750 | 7.9326 / 16.2382 | 12.667(13) / 29.986(28) | 1.597 / 1.847 | V + S + C + H constant for δS = 1e-6..1e-5 to 0.013 % (hard=5) / 0.01 %, lower by 0.15 / 0.11 % at 1e-4 and 1.2 / 0.8 % at 1e-3; for δC = 1e-8..1e-4 (δS 1e-3) to 1.3e-5 (hard=5) / 1.5e-5, for δC = 1e-8..1e-6 (δS 1e-5) to 3e-6 (hard=5; same for g g → g̃ g̃̄, m_g̃ 2000, m_q̃ 2500) (2026-12-30) |
| pp → q̃ g̃ + c.c. | m_q̃ 1000, m_g̃ 1500, μ 1250 | 111.59 | 163.388(176) | 1.464 | |
| pp → σ_O σ_O | m_σ 1000, m_g̃ 1500, m_q̃ 2000, μ 1000 | 30.484 | 51.081(38) (δS 1e-4), 51.111(60) (δS 1e-5) | 1.676 | |
| pp → σ_O σ_O | m_g̃ = m_q̃ = 30 TeV | | 50.9843(380) | | Sgluon model 50.9840(380) |
| pp → q̃ q̃* | BMP1 | 3.74682 | 4.44035 | | q q̄′ channel 1.73274(94), δS 1e-4: 1.73225(61) |

With the LO PDF, the σ_O LO cross section equals the sgluon model exactly (36.2079 fb).

## High-precision comparison with MG5_aMC

2026-12-26 and 27, 13 TeV, fixed order. RSymSQCD: δS = 1e-5, δC = 1e-7, precision-hard 5. MadGraph: the mean of two seeds. Masses (m_q̃, m_g̃) in GeV.

**Without on-shell resonances.** MSSM: MG5_aMC 3.8.1 + MSSMatNLO (MadLoop), CTEQ6.6 without b quarks, μ = 1500 GeV. Sgluon model and MRSSM σ_O pair:
MG5_aMC 2.9.27 with the `fks_Sij.f` fix (the MRSSM with GoSam), MSHT20nlo_as118, m_O 1000, μ 1500.

| Process | RSymSQCD | MG5_aMC | Difference |
| --- | --- | --- | --- |
| MSSM ũL ũR (1500, 1000) | 9.59737(68) | 9.59734(56) | 0.0σ |
| MSSM ũ ũ (1500, 1000) | 21.7013(11) | 21.7023(11) | 0.6σ |
| MSSM ũL ũL* (1500, 1000) | 0.576211(39) | 0.576279(32) | 1.3σ |
| MSSM q̃ q̃ + c.c., ũ and d̃ (1500, 1000) | 43.5030(18) | 43.5075(27) | 1.4σ |
| MSSM q̃ q̃*, ũ and d̃ (1500, 1000) | 5.92663(21) | 5.92710(36) | 1.1σ |
| MSSM q̃ q̃ + c.c., five flavours (1500, 1000) | 45.8778(17) | 45.8775(25) | 0.1σ |
| MSSM q̃ q̃*, five flavours (1500, 1000) | 9.74426(40) | 9.74388(61) | 0.5σ |
| MSSM g̃ g̃ (1000, 1500) | 9.1164(11) | 9.11687(49) | 0.4σ |
| MRSSM σ_O pair, m_q̃ 2000, m_g̃ 1500 | 46.8345(57) | 46.8354(91) | 0.1σ |
| Sgluon model O pair | 46.7580(57) | 46.7607(30) | 0.4σ |

**With on-shell resonances (DS, Γ/m = 1e-2).** MG5_aMC 2.9.27 + MadSTR istr = 3 (both fixes, see above), MSHT20nlo_as118, μ = 1500 GeV, m_O 5000; the
MSSM with MadLoop, the MRSSM with GoSam. "Shift" is the change of our result in MadSTR's reshuffling frame; the difference includes it.

| Process | RSymSQCD | Shift | MG5_aMC | Difference |
| --- | --- | --- | --- | --- |
| MSSM q̃ q̃ + c.c., ũ and d̃ (1000, 1500) | 244.568(12) | +0.044 | 244.591(41) | 0.5σ |
| MSSM q̃ q̃*, ũ and d̃ (1000, 1500) | 86.9154(37) | +0.044 | 86.887(17) | 4.1σ, width (below) |
| MSSM q̃ q̃*, ũ and d̃ (1000, 1500), Γ/m = 1e-3 | 86.8450(37) | +0.043 | 86.870(16) | 1.1σ |
| MSSM q̃ q̃ + c.c., five flavours (1000, 1500) | 280.219(14) | +0.115 | 280.109(52) | 4.2σ, width (below) |
| MSSM q̃ q̃ + c.c., five flavours (1000, 1500), Γ/m = 1e-3 | 280.187(14) with the shift | | 280.172(55) | 0.3σ |
| MSSM q̃ q̃*, five flavours (1000, 1500) | 152.876(8) | +0.115 | 152.814(31) | 5.5σ, width (below) |
| MSSM q̃ q̃*, five flavours (1000, 1500), Γ/m = 1e-3 | 152.697(8) | +0.116 | 152.783(33) | 0.9σ |
| MSSM q̃ g̃ + c.c. (1500, 1000) | 231.096(25) | +0.04 | 231.10(14) | 0.3σ |
| MSSM q̃ g̃ + c.c. (1000, 1500) | 154.030(19) | +0.02 | 154.03(7) | 0.3σ |
| MSSM g̃ g̃ (1500, 1000) | 193.072(24) | +0.082 | 193.177(37) | 0.5σ |
| MRSSM ũL ũR (1500, 1000) | 10.0032(7) | none | 9.9985(30) | 1.5σ |
| MRSSM ũL ũR (1000, 1500) | 26.2095(21) | +0.006 | 26.2178(74) | 0.3σ |
| MRSSM q̃L q̃R (1500, 1000) | 19.5099(13) | none | 19.5135(80) | 0.4σ |
| MRSSM q̃L q̃R (1000, 1500) | 57.2976(46) | +0.043 | 57.327(18) | 0.7σ |
| MRSSM q̃L q̃R + c.c. (1500, 1000) | 19.5540(13) | none | 19.5575(80) | 0.4σ |
| MRSSM q̃L q̃R + c.c. (1000, 1500) | 57.6799(46) | +0.046 | 57.712(18) | 0.8σ |
| MRSSM ũL ũL* (1500, 1000) | 0.544052(34) | none | 0.54405(26) | 0.0σ |
| MRSSM ũL ũL* (1000, 1500) | 6.92840(58) | +0.003 | 6.9380(50) | 1.3σ |
| MRSSM q̃ q̃* (1500, 1000) | 4.49476(24) | none | 4.4949(11) | 0.1σ |
| MRSSM q̃ q̃* (1000, 1500) | 64.5930(55) | +0.046 | 64.612(8) | 2.8σ, width (below) |
| MRSSM q̃ g̃ + c.c. (1500, 1000) | 237.569(25) | +0.013(9) | 237.647(85) | 0.7σ |
| MRSSM q̃ g̃ + c.c. (1000, 1500) | 158.134(19) | +0.023(6) | 158.216(25) | 1.8σ, 4 seeds |
| MRSSM g̃ g̃̄ (1500, 1000) | 451.312(49) | +0.08(4) | 451.66(19) | 1.3σ |
| MRSSM g̃ g̃̄ (1000, 1500) | 17.6449(17) | none | 17.6566(83) | 1.4σ |

- **Width.** The two q̃ q̃* differences at (1000, 1500) come from the term ∝ Γ ln(cut) of our DS cross section (`doc/resonances.md`), +0.10 fb (MSSM) and +0.05 fb
  (MRSSM) at Γ/m = 1e-2, which MadSTR doesn't show (MSSM: 86.887(17) at 1e-2, 86.870(16) at 1e-3). Our values for Γ → 0, calculated with dipole subtraction, plus the
  shift are 86.883(5) and 64.600(6) fb: 0.2σ and 1.2σ from MadGraph. The default Γ/m = 1e-3 is within 1.2e-4 of the limit.
  Checked with slicing at 1e-3 (2026-12-27, MSSM): 86.8450(37) fb, 0.3σ from the dipoles at the same width (86.843(5)) and, with the shift, 1.1σ from MadGraph.
  With five flavours (2026-12-30) our MSSM cross sections fall by 0.147 fb (q̃ q̃ + c.c.) and 0.178 fb (q̃ q̃*) from 1e-2 to 1e-3, those of MadGraph don't change within errors.
- MSSM g̃ g̃ (1500, 1000) needs the cutoff correction +0.015 fb as well: in the gg channel σ(δS) = 195.433(23) − 131.6(3.7) δS ln(1/δS). For
  q q̄ → q̃L q̃R*, σ(δS) = 1.66405 − 0.52 δS ln(1/δS): −3e-4 relative at δS = 1e-4, so comparisons at 1e-4 need δS ≤ 1e-5. No δC dependence.
- The MRSSM q̃ q̃* number of MadGraph is twice q̃L q̃L* (all flavours; q̃L q̃R* is forbidden by R-symmetry); ũL ũL* is a part of the same run.
- GoSam's own check of the poles (`PSP_check`) uses C_F for massive octets, so with an external gluino or sgluon it rejects every point and sets the finite part
  to 0, while MadGraph reports "POLES CANCELLED". It was switched off and replaced by a comparison with MadFKS at each point. The only deviations are a few
  q q̄ → g̃ g̃̄ points at 1e-5 to 3e-5 and two at 2e-3 and 4e-3 next to the threshold, where V/B ≈ 240.

## Published tables in the test suite

`ctest -L published` (2026-12-21, `development` 569060a + the test suite) reruns the cross-section tables of
1707.04557, of the thesis 1611.06622 and of the RSymSQCD paper; tolerances and the entries kept as disabled tests are
listed in `test/CMakeLists.txt`.

| Table | Agrees | Doesn't agree |
| --- | --- | --- |
| 1707.04557 Tab. 3 (q̃L q̃R, q̃ q̃*; LO and K) | σ_LO(LO PDF), K(LO) in all rows; σ_LO(NLO PDF), K(NLO) for q̃L q̃R BM2, BM3 | K(NLO) 0.5-1 % lower in the paper (q̃L q̃R BM1, q̃ q̃* BM1-3), σ_LO(NLO PDF) of q̃ q̃* BM2 1.78 vs 1.7745; the paper's columns are inconsistent there (19.72 / 11.2 = 1.76, printed 1.75) |
| 1707.04557 Tab. 4 (ũL ũR, 4 PDFs) | 11 of 12 within 0.2 % | NNPDF3.0 BM1 10.1 vs 10.043 |
| 1707.04557 Tab. 5 (ũL ũL*, 4 PDFs) | BM2 except NNPDF; BM3 with MMHT2014nlo68clas118 (509) and CT14 (512) | BM1 in all four PDFs (+0.5 to +0.7 %, NNPDF −0.3 %); BM3 MMHT2014nlo68cl 502 vs 520.2; NNPDF BM2, BM3 (−0.4 %, −0.2 %) |
| 1611.06622 Tab. 7.1 (sgluons, LO, 13 and 14 TeV) | all, within 2e-3 | |
| 1611.06622 Tab. 7.2 (sgluons, NLO) | 13 TeV within 5e-3 (the MG5_aMC h_damp bug) | 14 TeV column 2.4-2.7 % low: it equals the thesis source's commented-out "old table" |
| RSymSQCD paper, sgluon table | all | |

In Tab. 5 at BM3 the paper's MMHT2014nlo68cl value is the outlier of its own row: the nlo68cl/as118 ratio is 1.024
at BM2 and 0.986 at BM3 in the paper, 1.022 here, and the other PDF columns agree. The BM1 offset is the same for
every PDF, so it comes from the calculation, not from the PDF setup.

## MSSM vs Prospino

Squark + gluino, 13 TeV, m_q̃ = 1500 GeV (degenerate), m_g̃ = 1000 GeV, μ = 1250 GeV. Prospino leaves the b quark out of
the squark-gluino luminosity, so the comparison uses PDF copies with b = 0.

| Order | PDF | RSymSQCD | Prospino 2.1 | Agreement |
| --- | --- | --- | --- | --- |
| LO | CTEQ6L1 | 151.73 | 151.6(1) | 0.08 % |
| NLO | CTEQ6.6 | 249.045(29) | 248.840(49) | 0.08 %; both larger effects behind it are explained below ("Squark + gluino") |

MG5_aMC 2.9.27 + MadSTR (2026-12-30, the same PDFs, Γ/m = 1e-2): 249.061(56) fb; MadSTR's frame changes our result by +0.036 fb: 0.3σ.

With b quarks: LO 152.63 fb, NLO 251.48(29) fb. K-factor 1.6414 vs Prospino's 1.6389.

## MRSSM renormalisation constants: 1707.04557 vs the GoSam counterterms

The constants printed in Sec. 4 of 1707.04557 for the gluino fields (δZ_L, δZ_R), the gluino mass and the gluon field agree with separately
written expressions, the ones of the counterterms used with GoSam, to 1e-14 relative (2026-12-21, repeated 2026-12-28): (m_g̃, m_q̃, m_O) =
(1000, 1500, 5000), (2000, 1200, 3000), (1500, 1500, 10000) GeV, m_t = 172 GeV, finite parts for two values of the UV pole, and the coefficients
of the 1/ε poles. Evaluated with LoopTools, in dimensional reduction: the extra terms of the HV scheme aren't covered.

## MSSM renormalisation constants vs Beenakker et al.

δm_q̃², δm_g̃, δg_s and the SUSY-restoring shift of ĝ_s agree with the formulas of hep-ph/9610490 ("Renormalization of UV Divergences") to
better than 1e-27 at five mass points (both orderings of m_q̃ and m_g̃), for two values each of the UV pole and of μ (2026-12-28). The field
constants aren't listed there; they were compared with FormCalc and enter the virtual matrix elements checked against MadLoop (below).

## MSSM matrix elements vs MG5_aMC + MSSMatNLO

All 158 MSSM functions (13 Borns, 13 virtuals, 39 soft functions, 49 real-emission NoDR/DR, 20 DS, 24 resonant
numerators) at 3 phase-space points and (m_q̃, m_g̃) = (1500, 1000) and (1000, 1500) GeV, μ = 1200 GeV; the unit test
`test/MSSM_matrix_elements.cpp` stores them. The MRSSM and sgluon-model functions are checked in the same way against
the MRSSM and sgluon UFOs (`test/{MRSSM,Sgluons}_matrix_elements.cpp`).

| Matrix elements | Reference | Max. relative deviation |
| --- | --- | --- |
| Born (13), real emission NoDR (31) and DR (18) | MG standalone, s-channel resonances excluded with `$$` | 5e-12 |
| Virtuals, 12 of 13 (finite part and poles) | MadLoop (IREGI) | 1e-12 |
| u ū → g̃ g̃ (finite part and single pole) | MadLoop + CDR → HV conversion | 5e-13 |
| DS at Γ/m = 1e-12 (20) | NoDR | 7e-12 |
| MRSSM: Born (10), real emission NoDR and DR (37) | MG standalone (MRSSMQCD UFO) | 5e-12 |
| Sgluon model: Born (2), real emission (4) | MG standalone (sgluon UFO) | 3e-13 |

u ū → g̃ g̃ is the only MSSM Born with an O(D−4) part. MadLoop's virtual is in HV (4-dimensional Born); since
V + S + C is scheme independent, ours − MadLoop must equal −[(S_CDR − S_HV) + (C_CDR − C_HV)]/(α_s/2π B₀), with S_HV
the soft function generated with D−4 → 0 in the colour-correlated Borns and C_CDR − C_HV = 2 A1_q (−2 B₁): it does,
to 5e-13 at 6 points and for δS = 1e-3 and 1e-5. MadLoop needs care: the first points of a run are its check phase
(no stability test, CutTools in double precision), and there g g → ũL ũL* was off by up to 1e-5 in units of
α_s/2π Born; with IREGI and the check phase skipped it agrees to 1e-12, and our finite part is an exact quadratic in
ln μ² (to 1e-13) where MadLoop/CutTools scattered by ±8e-7. The DR matrix elements of
u d → ũL g̃ d and u d̄ → ũL g̃ d̄ (MSSM and MRSSM) kept the d̃ resonance until 2026-12-21 (the generator removed only
up-type squarks); no shipped card used them.

## Soft limits: eikonal vs full 2→3 matrix elements

The soft functions come from `generate_soft_eikonal.wl` (colour-correlated Borns times eikonal factors). For the MRSSM
processes d d̄, u ū, g g → ũL ũL* and u u → ũL ũR its soft limits, including the terms in D−4, were compared with those of the full
squared 2→3 matrix elements in D dimensions (`generate_soft.wl`, removed after 9748e4f; 2026-12-25): equal at 3 points
(1e-46 relative at a soft scale of 1e-40). Integrated, both give the same `matrixSoft_ddbar_suLsuLdaggerg_*` as in the code, byte for byte (MRSSM;
in the MSSM checked with the full matrix elements).

## MSSM NLO vs MG5_aMC + MSSMatNLO and Prospino

13 TeV, CTEQ6.6 without b quarks, μ = the heavier final-state mass, fixed-order NLO.

| Process (m_q̃, m_g̃) | RSymSQCD | MG5_aMC + MSSMatNLO | Prospino 2.1 | Prospino without its ad-hoc widths |
| --- | --- | --- | --- | --- |
| g̃ g̃ (1000, 1500) | 9.1163(110) | 9.1140(23) | 9.0749(17) | 9.0980(18) |
| ũL ũL* (1500, 1000) | 0.57621(39) | 0.57620(13) | | |
| q̃ q̃ + c.c., ũ and d̃ (1500, 1000) | 43.5030(18) | 43.488(14) | | |
| q̃ q̃ + c.c., all flavours (1500, 1000) | 45.8778(17) | | 45.8369(86) | |
| q̃ q̃*, all flavours (1500, 1000) | 9.74426(40) | | 9.7334(18) | |

q̃ q̃ by channel class (each with its g q reals and the q̄ q̄ part), RSymSQCD vs MG5_aMC + MSSMatNLO: q q → q̃ q̃ (LL + RR)
13.7845(11) vs 13.7825(80); q q → q̃L q̃R 10.8025(8) vs 10.8003(78); q q′ → q̃ q̃′ 12.0078(10) vs 11.9984(79) (1.2σ);
q q′ → q̃L q̃′R 6.9082(5) vs 6.9067(35). Two final-state flavours (MG: `p p > sq2 sq2 [QCD]` with ul ur dl dr), μ = 1500,
req_acc_FO 3e-4; ours dS 1e-5, dC 1e-7, precision-hard 5, 4432 s (2026-12-21).

Prospino evaluates the derivative of the top–stop B0 in the gluino self-energy (`Pro2_sq_gl/integral.f`, SL1BP INUM=5)
with made-up widths (gluino, squark 0.2 m, top 1.5 m), which moves it by 23 % at (1000, 1500), and the cross section of gluino
pairs by 0.25 %. The rest of the difference, and the one for squark pairs, comes from Prospino's cut between soft and hard radiation, `DEL` = 10⁻⁴ m² in
`Pro2_sq_gl/hadron{ss,sb,gg}.f` (2026-12-28; errors as printed, with χ²/dof of 2.1-2.6 between its Vegas iterations):

| Prospino, fb | 10⁻³ | 10⁻⁴ (default) | 10⁻⁵ | 10⁻⁶ | RSymSQCD |
| --- | --- | --- | --- | --- | --- |
| q̃ q̃ + c.c. (1500, 1000) | 45.6534(85) | 45.8369(86) | 45.8738(86) | 45.8804(86) | 45.8778(17) |
| q̃ q̃* (1500, 1000) | 9.6888(18) | 9.7334(18) | 9.7421(18) | 9.7437(18) | 9.74426(40) |
| g̃ g̃ (1000, 1500), without the widths | 9.0183(17) | 9.0980(18) | 9.1135(18) | 9.1162(18) | 9.1164(11) |

**On-shell gluino or squark.** Prospino is higher by 3.25 fb for q̃ q̃* (−8.24 vs −4.99 fb) and q̃ q̃ + c.c. (−4.83 vs −1.58 fb) at (1000, 1500), 1.9 % and 1.0 % of
the cross sections, all in the g q initial state; for g̃ g̃ at (1500, 1000) by 2.98 fb. This is the definition of the subtraction term: for total cross sections Prospino keeps ŝ
fixed and subtracts only for √ŝ > m_q̃ + m_g̃, our DS keeps the momentum of the resonance and uses the shifted ŝ. The difference of the two subtraction
terms, calculated separately for squark pairs, is −3.18 fb for Γ/m = 3.2·10⁻³ (Prospino's width) and −3.30 fb for 10⁻³. With Γ/m = 3.2·10⁻³ in both programs the g q
channels differ by −3.188(16) fb for q̃ q̃* (−8.180(4) vs −4.992(15)) and −3.203(25) fb for q̃ q̃ + c.c. (−4.785(2) vs −1.583(25)) (2026-12-28).
Our DS is independent of Γ/m between 1e-2 and 1e-4 at O(Γ/m).

**Squark + gluino** (1500, 1000), μ = 1250, here with an on-shell squark in gg, q q and q q̄ (2026-12-28): RSymSQCD 249.045(29) fb (`hard=5`); Prospino 248.840(49), 249.567(49),
249.699(49) fb for `DEL` = 10⁻⁴, 10⁻⁵, 10⁻⁶ m². The remaining −0.65 fb is again the subtraction term. By initial state, with `DEL` = 10⁻⁶ m² and small widths (Γ/m = 3·10⁻⁴):

| fb | RSymSQCD | Prospino | difference | difference of the subtraction terms |
| --- | --- | --- | --- | --- |
| g g | −1.1196(7) | −1.0689(7) | −0.051(1) | −0.05 |
| q q, q q̄ | −9.427(8) | −8.847(7) | −0.579(11) | −0.56 to −0.58 |
| g q (no resonance; default widths) | 259.589(29) | 259.564(49) | +0.02(6) | 0 |

With its default width (Γ/m = 3.2·10⁻³) Prospino has −8.792(5) fb for q q + q q̄; ours changes by 0.008 fb between Γ/m = 10⁻² and 3·10⁻⁴.

## Sgluon simplified model

Thesis setup: 13 TeV, MMHT2014nlo, μR = μF = m_O. MG5_aMC 2.9.27 has a bug for massive colour-octet final states
(`fks_Sij.f` applies the g → gg energy damping when j_fks is a massive octet); with it fixed, MadGraph agrees with
RSymSQCD. The thesis table used the unpatched MadGraph.

| m_O (GeV) | RSymSQCD | MG5_aMC, patched | Thesis Tab. 7.2 (unpatched MG5_aMC) |
| --- | --- | --- | --- |
| 1000 | 50.98(4) | 51.00(1) | 50.79 |
| 1500 | 1.7315(11) | 1.732(1) | 1.726 |
| 2000 | 0.08841(5) | 0.08845(3) | 0.08832 |

LO vs thesis Tab. 7.1 (MMHT2014lo): +0.2, +1.0 and −0.3 permille at 1, 1.5 and 2 TeV.

Single channels, MG5_aMC patched vs RSymSQCD: gg only at m_O = 300 GeV 83507(15) vs 83522(200) fb; gg only at 1 TeV
48.45(2) vs 48.42; q q̄ only at 1 TeV 5.426(2) vs 5.427(2). The same bug affected the Dirac gluino pair: gg only at
m_g̃ = 500 GeV 47090(19) vs 47117(70) fb after the fix.

## Four squark flavours (squark_flavours = 4) vs MadGraph samples without sbottoms

MRSSM, NLO, 13 TeV, MSHT20nlo_as118, m_q̃ = 1.7, m_g̃ = 2.5, m_O = 5 TeV, μ = average mass, in fb (2026-12-30). MadGraph 2.9.27 (five flavours, setup as above), events with sbottoms removed:

| process | RSymSQCD, 5 | RSymSQCD, 4 | MG5_aMC, 4 |
| --- | --- | --- | --- |
| q̃L q̃R + c.c. | 1.7695(11) | 1.7623(11) | 1.765 |
| q̃ q̃* | 0.77609(52) | 0.64799(42) | 0.648 |
| q̃ g̃ + c.c. | 1.6892(15) | 1.6838(15) | 1.684 |

The flavour weights for 1 to 5 flavours are compared with an enumeration of the partonic reactions in `test/squark_flavours.cpp` (MRSSM and MSSM).

## Squark masses with equal cross sections in the MSSM and the MRSSM vs 1907.11641

Fig. 5 of 1907.11641 (tree level, according to its notebook; 13 TeV, first two generations) against RSymSQCD at LO (MMHT2014lo68cl, μ = m_q̃; the flavour weights of the gg and q q̄ → q̃′ q̃′*
channels scaled from five to four final-state flavours): for m_g̃ = 1, 3, 5 TeV and MRSSM masses of 1.25 to 4 TeV the MSSM mass with the same cross section
agrees within 5 GeV with the published curves (read from the vector graphics) (2026-12-28). A K-factor common to both models
and independent of the mass would cancel in this comparison. The tree-level tables of 2019 themselves (five flavours) agree with RSymSQCD within 0.3 % at the points
checked (m_q̃ = 1, 1.5, 2, 2.5, 3, 4 TeV; the three gluino masses; both models).

## Integration: factorised luminosity × partonic cross section vs the old 3D/4D Cuba integration

The integrators were rewritten (2026-12-21) as σ = ∫dτ L(τ) σ̂(τS), with the PDF integrals split at the PDF grid
knots (see CLAUDE.md, Numerics). Compared with the previous code (Cuhre/Divonne over x1, x2, T, z; Vegas over
x1, x2 and the 2 → 3 phase space), MRSSM σ_O pair (13.6 TeV, MSHT20, m_O = 1 TeV, m_q̃ = m_g̃ = 1.5 TeV),
pp_sqsqdagger BMP2 DR and pp_sqgl+cc 1500/1000 DS, every channel and part:

| Part | Agreement with the old code | Notes |
| --- | --- | --- |
| Born | ≤ 0.05σ (≤ 3·10⁻⁸) | new errors 10-100 times smaller |
| Virtual | ≤ 0.13σ | ~300 times fewer loop evaluations |
| S+HC | ≤ 5.5·10⁻⁶ relative (up to ~10σ of Cuhre's errors) | new values stable to ≤ 3·10⁻⁷ under a change of the z map and of the Gauss rule (7 vs 15 points per knot interval) and to 10⁻¹⁰ in the requested precision; the old Cuhre runs don't converge at precision 7 |
| Hard (no DS / DR / DS) | ≤ 0.36σ | DS subtraction term with MadSTR's rescaled-x luminosity (tails x > resc sampled by Vegas) |

The 11 NLO test references whose S+HC parts moved by more than 2σ of their old errors (2.5·10⁻⁷ to 5.5·10⁻⁶
relative, all in gq channels) were regenerated with the new code.

## Renormalisation-scale dependence

The scale variation (`[uncertainties] mu_r`) computes the cross section at ξ μ_R from the central one:
σ(ξ μ_R) = K² B + K³ [V + S+HC + H + α_s/(2π) β₀ ln ξ² B], with K = α_s(ξ μ_R)/α_s(μ_R) and β₀ = 23/3. It is right only if all
other explicit logarithms of μ_R cancel between the virtual and the S+HC part. Checked (2026-12-27) against separate
runs at μ_R/2 and 2 μ_R with μ_F fixed, in every partonic channel:

- processes: all of the MRSSM (pp_sqLsqR as part of pp_sqLsqR+cc), of the MSSM and the sgluon pair of the simplified model, 15 in total;
- setup: 13.6 TeV, MSHT20nlo_as118, central μ_R = μ_F = 1.5 TeV, (m_q̃, m_g̃) = (1.5, 2) and (2, 1.5) TeV, m_O = 1.2 TeV
  (simplified model: 1.5 TeV);
- result: V + S+HC agrees in all 296 comparisons; largest deviation 3.4·10⁻⁷ of the larger of |B| and |V + S+HC|.

The hard part wasn't run: `XSection_HnonC` uses μ_R only in α_s, so it scales with K³.

## Scale and PDF uncertainties vs published ones

One run each with `mu_r = 3`, `mu_f = 3`, `pdf = yes` (2026-12-27), with the masses, PDFs and top mass of the reference; pp = percentage points.
The 7- and the 9-point envelope are the same at all points of the tables and grids below.

| Reference | Compared | Result |
| --- | --- | --- |
| 1611.06622 Tab. 7.1 (sgluons, LO, MG5_aMC, MMHT2014lo68cl) | 9-point scale and PDF, m_O = 1-2 TeV, 13 and 14 TeV | all within the digits given (0.1 pp) |
| 1611.06622 Tab. 7.2 (NLO, MG5_aMC, MMHT2014nlo68cl) | the same | PDF within 0.1 pp; scale up to 1.0 pp larger here (13 TeV, 1 TeV: +15.5 −15.8 vs +14.6 −15.4), as MG's cross sections are too low (h_damp bug) |
| NNLL-fast-MRSSM grids (2402.10160; MG5_aMC, 13.6 TeV, PDF4LHC21_40_pdfas) | 9-point scale and PDF+α_s at NLO, 6 points of q̃L q̃R + c.c. and 5 of q̃ q̃* (here with `hard=3`) | within 0.2 pp (scale 0.1 pp), e.g. q̃L q̃R (3000, 3000): +17.3 −16.2, +29.5 −28.2 in both |
| 1707.04557 Tabs. 4, 5 (ũL ũR, ũL ũL*; BM1-3, NLO, 4 PDF sets: Hessian, 90 % CL rescaled, replicas) | PDF uncertainty in all 24 entries | within 0.1 pp (cross sections: see the published tables above) |
| 1707.04557 Fig. 15 (ũL ũR, ũL ũL*; BM2, m_O = 5 TeV, DR, 13 TeV, LO PDFs at LO) | σ_LO and σ_NLO at μ_R = μ_F = 0.3, 0.75, 1.5, 3, 6 TeV, read off the vector graphics | within 0.3 % |

## Open deviations and what isn't covered

- Tab. 5 of 1707.04557 (ũL ũL*, MMHT2014nlo, 13 TeV) gives 0.512 / 0.301 / 502 fb at BM1-3, against 0.5145 / 0.3011 /
  520.2 fb here and in MG5_aMC + GoSam with the current counterterms (rows above; values in fb). The paper's numbers
  came from MG5_aMC + GoSam with the counterterms of `ancillary/MG-validation/matrix.f90` before c79f0a4, whose gg
  block lacks the squark mass counterterm. Rerun with that gg counterterm (2026-12-20): 0.51491(9), 0.30261(6) and
  558.30(9) fb, i.e. +0.1 %, +0.6 % and +7.3 %, while the paper is −0.5 %, 0 % and −3.5 %. So the old counterterm
  isn't the cause, and the paper's BM1 and BM3 values are not reproduced. Tab. 4 (ũL ũR) agrees.
- gg → q̃ g̃ with DR isn't generated (FORM runs out of memory); DS is available for that channel.
- φ_O (scalar sgluon) pair production isn't implemented. Its mass counterterm, δm_O² + 8 m_g̃ δm_g̃, is checked only
  for its UV divergence (equal to that of the on-shell δm_φ²).
- No published NLO cross sections exist for the Dirac gluino pair, MRSSM squark + gluino or the σ_O pair. The reference is MG5_aMC + GoSam with our
  own counterterms, a separate implementation of the same renormalisation conditions.
