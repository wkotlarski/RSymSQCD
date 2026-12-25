<<FeynArts`
<<FormCalc`

(* the model files are in ../models; first in the path, since FeynArts has an MSSM.mod of its own *)
PrependTo[$ModelPath, FileNameJoin[{ParentDirectory @ DirectoryName @ $InputFileName, "models"}]];

(* default is 1 for one-loop which is fine for UV divergences but not for IR
ones *)
$Dminus4MaxPower = 2;

(* optional 4th argument SoftLimit: keep only the leading term in the soft
   limit (the only one integrate_soft.wl uses) before the partial fractions;
   the default for the gluino pair, whose full expression is very large.
   For gg -> glglbar g (16) the D-dimensional helicity matrix elements need more
   than 20 GB: use generate_soft_eikonal.wl, which gives the same leading term
   from colour-correlated 2->2 Born matrix elements in about a minute *)
If[Length[$ScriptCommandLine] < 4 || Length[$ScriptCommandLine] > 5,
   Print["Need 3 or 4 arguments. Got ", $ScriptCommandLine];
   Quit[1]
];

model = $ScriptCommandLine[[2]];
processNr = ToExpression[$ScriptCommandLine[[3]]];
diagRemoval =
   Switch[$ScriptCommandLine[[4]],
      "NoDR", False,
      "DR", True,
      _, Print["Diagram removal yes/no"]; Quit[1]
   ];

Switch[model,
   (* exclude W, Z, gamma *)
   "MSSM"|"MRSSM", SetOptions[InsertFields, Model -> model, InsertionLevel -> {Particles}, ExcludeParticles -> {V[n_ /; n != 5]}],
   (* exclude W, Z *)
   "SMQEDQCD", SetOptions[InsertFields, Model -> "SMQCD", InsertionLevel -> {Particles}, ExcludeParticles -> {V[2], V[3]}],
   "SMQCD", SetOptions[InsertFields, Model -> "SMQCD", InsertionLevel -> {Particles}, ExcludeParticles -> {V[n_ /; n != 5]}],
   (*
SetOptions[InsertFields, Model -> "MyMRSSM",
         ExcludeParticles -> {S[n_ /; n != 26],(*V[n_/;n\[NotEqual]5],*)
          F[n_ /; n == 15]}];
      SetOptions[InsertFields, Model -> "MyMRSSM"];
      *)
   _, Print["Unknown model ", model]; Quit[1]
];

Switch[processNr,
   1,
      process = {F[3, {1}], -F[3, {1}]} -> {S[26], S[26], V[5]};
      procName = "qqbar_OO",
   2,
      process = {V[5], V[5]} -> {S[26], S[26], V[5]};
      procName = "gg_OO",
   3,
      process = {F[3, {1}], F[3, {1}]} -> {S[13, {1}], S[13, {4}], V[5]};
      procName = "uu_suLsuRg";,
   4,
      process = {F[3, {1}], F[4, {1}]} -> {S[13, {1}], S[14, {4}], V[5]};,
   5,
      process = {F[3, {1}],-F[3, {1}]} -> {S[13, {1}],-S[13, {1}],V[5]};
      procName = "uubar_suLsuLdaggerg";,
   6,
      process = {F[4, {1}],-F[4, {1}]} -> {S[13, {1}],-S[13, {1}],V[5]};
      procName = "ddbar_suLsuLdaggerg";,
   7,
      process = {V[5], V[5]} -> {S[13, {1}], -S[13, {1}], V[5]};
      procName = "gg_suLsuLdaggerg";,
   8,
      process = {V[5], V[5]} -> {F[3, {3}], -F[3, {3}], V[5]};
      procName = "gg_ttbar";,
   9,
      process = {V[5], -F[3, {1}]} -> {S[13, {1}], -S[13, {1}], -F[3, {1}]};
      procName = "gubar_suLsuLdaggerubar";,
   10,
      process = {V[5], F[3, {1}]} -> {S[13, {1}], -S[13, {1}], F[3, {1}]};
      procName = "gu_suLsuLdaggeru";,
   11,
      process = {V[5], -F[4, {1}]} -> {S[13, {1}], -S[13, {1}], -F[4, {1}]};
      procName = "gdbar_suLsuLdaggerdbar";,
   13,
      process = {V[5], F[3, {1}]} -> {S[13, {1}], S[13, {4}], -F[3, {1}]};
      procName = "gu_suLsuRubar";,
   14,
      process = {V[5], F[4, {1}]} -> {S[13, {1}], -S[13, {1}], F[4, {1}]};
      procName = "gd_suLsuLdaggerd";,
   (* Dirac gluino pair *)
   15,
      process = {F[3, {1}], -F[3, {1}]} -> {F[15], -F[15], V[5]};
      procName = "uubar_glglbarg";,
   16,
      process = {V[5], V[5]} -> {F[15], -F[15], V[5]};
      procName = "gg_glglbarg";,
   _, Print["Unknown process ", processNr]; Quit[1]
];
gluinoPair = MatchQ[process[[2, 1]], F[15, ___]];
finalMass = If[gluinoPair, MassGlu, MassSq];

top = CreateTopologies[0, 2 -> 3];
ins = InsertFields[top, process];
(* diagram removal *)
If[diagRemoval,
   ins = DiagramSelect[ins, (Not[SChannelQ[F[15]][##]] && Not[SChannelQ[-F[15]][##]])&];
];

Neglect[MassFu[1]]=0;
Neglect[MassFu[2]]=0;
Neglect[MassFd[_]]=0;

mOfLeg[i_Integer] := TheMass[Flatten[List@@process][[i]]];
Square[mOfLeg[3]];
Square[mOfLeg[4]];

SetOptions[CalcFeynAmp, FermionChains->Chiral, Dimension->0, FermionOrder->None];
SetOptions[PolarizationSum, GaugeTerms->Off];
SetOptions[HelicityME, Dimension->0];

(* For gg->suLsuL*g with Transverse->False FormCalc crashes because the
   expression is larger than a hardcoded maximal size. One needs to edit file
   ReadForm.tm in FormCalc directory and change TERMBUF to lets say 6000000 *)
amp = CalcFeynAmp[CreateFeynAmp[ins], Invariants->False, Normalized->False, Transverse->False];
amp2 = SquaredME[amp];
_Hel = 0;
result = amp2[[1]] /. amp2[[2]] /. HelicityME[amp];
(* incoming gluons (if present) should be 4-dimensional *)
If[processNr == 7 || processNr == 16,
   result = PolarizationSum[result, Dimension->4, SumLegs->{1,2}]
];
(* real emission gluons should be D-dimensional because they correspond to
   gluons in loops in virtual matrix elements *)
result = PolarizationSum[result, Dimension->0];
result = result /. ColourME[amp] //. Dispatch[SubExpr[]] //. Dispatch[Abbr[]];

If[Count[Flatten[List@@process], V[5]] >= 2,
   If[processNr == 7 || processNr == 16,
      f[proc_] := Module[{ins, amp},
         ins = InsertFields[top, proc];
         amp = CalcFeynAmp[CreateFeynAmp[ins], Invariants->False, Normalized->False, Transverse->False];
         PolarizationSum[amp] //. Dispatch[Abbr[]] //. Dispatch[Subexpr[]]
      ];

      With[{X = process[[2, 1]], Y = process[[2, 2]]},
      ghostProcesses = {
         { U[5], -U[5]} -> {X, Y,  V[5]},
         {-U[5],  U[5]} -> {X, Y,  V[5]},
         { U[5],  V[5]} -> {X, Y,  U[5]},
         {-U[5],  V[5]} -> {X, Y, -U[5]},
         { V[5],  U[5]} -> {X, Y,  U[5]},
         { V[5], -U[5]} -> {X, Y, -U[5]}
      }];
      result -= Plus@@(f /@ ghostProcesses)
      ,
      Print["Ghost sutraction is only handled for processes 7 and 16"];
      Quit[1]
   ]
];

If[!FreeQ[result, Dminus4^2],
   Print["INFO: Process contains terms O(Dminus4^4)"]
];

momReplaceRules = {
   Pair[k[i_Integer], k[j_Integer]] /; j<i :> Pair[k[j], k[i]],
   Pair[k[i_Integer], k[4]] /; i<4 :> Pair[k[i], k[1]] + Pair[k[i], k[2]] - Pair[k[i], k[3]] - Pair[k[i], k[5]],
   Pair[k[4], k[5]] -> Pair[k[1], k[5]] + Pair[k[2], k[5]] - Pair[k[3], k[5]] - Pair[k[5], k[5]],
   Eps[k[i1_], k[i2_], k[i3_], k[4]] :> Eps[k[i1], k[i2], k[i3], k[1]] + Eps[k[i1], k[i2], k[i3], k[2]] - Eps[k[i1], k[i2], k[i3], k[3]] - Eps[k[i1], k[i2], k[i3], k[5]],
   Eps[k[i1_], k[i2_], k[4], k[5]] :> Eps[k[i1], k[i2], k[1], k[5]] + Eps[k[i1], k[i2], k[2], k[5]] - Eps[k[i1], k[i2], k[3], k[5]],
   Eps[k[i1_], k[i2_], k[i3_], k[i4_]] :> Signature[{i1, i2, i3, i4}] * Eps@@(k /@ Sort[{i1, i2, i3, i4}]),
   Pair[k[i_Integer], k[i_Integer]] :> mOfLeg[i]^2
};
result = result //. momReplaceRules;

(* We have eliminated one momenta (k[4] in this case).
   Out of 5-1 momenta one can construct only 6 pair.
   We chose: S, T, U, T15, T25 *)
toMandelstam = {
   Pair[k[1], k[5]] -> -(T15 - mOfLeg[1]^2 - mOfLeg[5]^2)/2,
   Pair[k[2], k[5]] -> -(T25 - mOfLeg[2]^2 - mOfLeg[5]^2)/2,
   Pair[k[1], k[2]] ->  (S   - mOfLeg[1]^2 - mOfLeg[2]^2)/2,
   Pair[k[1], k[3]] -> -(T   - mOfLeg[1]^2 - mOfLeg[3]^2)/2,
   Pair[k[2], k[3]] -> -(U   - mOfLeg[2]^2 - mOfLeg[3]^2)/2,
   Pair[k[3], k[5]] ->  (S35 - mOfLeg[3]^2 - mOfLeg[5]^2)/2
};
result = result /. toMandelstam /. MassFu[i_ /; i<3]|MassFd[_] ->0;
result = result /. Den[x_, y_] :> 1/(x-y);

Power[g3, n_] ^:= (alphas*4*Pi)^(n/2);
Conjugate[alphas] ^= alphas;

(* For a 2->3 process there are 5 independent Mandelstam variables.
   For example, one can choose set {S, T, T15, T25, S35} (in FC notation).
   The final expression seems actually shorter after substituting U *)
result = result /. U -> mOfLeg[4]^2 + 2*mOfLeg[3]^2 - S - T - S35 - T15 - T25;
result = result/(alphas*Pi)^3;

(* In FormCalc notation Eps represents -I*eps(....). With chiral couplings and
   D-dimensional traces (e.g. the gluino pair) Eps[k[1], k[2], k[3], k[5]]
   terms don't cancel here. They don't contribute to the soft limit, though:
   the Eps is linear in the soft momentum k[5], so these terms are suppressed
   by at least one power of E5 against the eikonal 1/E5^2 and vanish for
   dS -> 0. Drop them. *)
If[!FreeQ[result, _Eps],
   If[!FreeQ[Cases[result, _Eps, Infinity], k[i_ /; i != 1 && i != 2 && i != 3 && i != 5]],
      Print["Error: Eps tensors with unexpected momenta"]; Quit[1]
   ];
   Print["Dropping Eps tensors (no contribution in the soft limit)"];
   result = result /. _Eps -> 0
];

(* Apparently helicity is averaged, colour and polarization is summed.
   So for gu->sqsq*u we have a factor of
   colour: 1/(3*8)
   polarization: 1/2
   helicity: 2 *)
colAverage =
   Switch[processNr,
      1, 1/9,
      2, 1/8^2,
      3, 1/3^2,
      4, 1/9,
      5, 1/9,
      6, 1/9,
      7, 1/8^2,
      9|10|11|12|13|14, 1/8*1/3,
      15, 1/9,
      16, 1/8^2,
      _, Print["Unknown color/polarization/helicity average"]; Quit[1]
   ];
polAverage =
   Switch[processNr,
      1, 1,
      2, 1/2^2,
      3, 1,
      4, 1,
      5, 1,
      6, 1,
      7, 1/2^2,
      9|10|11|12|13|14, 1/2,
      15, 1,
      16, 1/2^2,
      _, Print["Unknown color average"]; Quit[1]
   ];
helSum =
   Switch[processNr,
      1|2|3|4|5|6|7, 1,
      9|10|11|12|13|14, 2,
      (* FormCalc averages over the helicities of all external fermions:
         sum over those of the outgoing gluinos *)
      15|16, 4,
      _, Print["Unknown helicity sum"]; Quit[1]
   ];

result = result*colAverage*helSum*polAverage;

Needs["MultivariateApart`", FileNameJoin[{ParentDirectory @ DirectoryName @ $InputFileName, "MultivariateApart.wl"}]];
softLimit = processNr == 15 || processNr == 16 ||
   (Length[$ScriptCommandLine] == 5 && $ScriptCommandLine[[5]] == "SoftLimit");
If[softLimit,
   (* the eikonal part: the coefficient of lam^-2 for k[5] -> lam*k[5], i.e.
      S35 - m3^2, T15 and T25 -> lam*(...) *)
   Print["Keeping the leading term in the soft limit"];
   With[{m3 = mOfLeg[3]},
      result = (SeriesCoefficient[# /. {S35 -> lam*S35p + m3^2, T15 -> lam*T15, T25 -> lam*T25}, {lam, 0, -2}]&) /@
         If[Head[result] === Plus, result, {result}];
      result = Plus @@ Flatten[{result}] /. S35p -> S35 - m3^2
   ]
];
result = MultivariateApart[result /. MassSu[_]|MassSd[_]->MassSq];
Put[result, FileNameJoin[{DirectoryName @ $InputFileName, "soft_mes", ToLowerCase[model], procName <> If[softLimit, "_lead", ""] <> "_for_soft.m"}]];
