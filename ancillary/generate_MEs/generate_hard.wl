<<FeynArts`
<<FormCalc`

(* the model files are in ../models; first in the path, since FeynArts has an MSSM.mod of its own *)
PrependTo[$ModelPath, FileNameJoin[{ParentDirectory @ DirectoryName @ $InputFileName, "models"}]];

If[Length[$ScriptCommandLine] =!= 4,
   Print["Need exactly 3 arguments. Got ", $ScriptCommandLine];
   Quit[1]
];

model = $ScriptCommandLine[[2]];
processNr = ToExpression[$ScriptCommandLine[[3]]];
(* NoDR: all diagrams
   DR:   diagram removal, without the diagrams with an s-channel resonance (the
         gluino in squark pair production, the squark otherwise)
   DS:   diagram subtraction, writes two kinds of functions (see below)
   DRgl, DSgl: the same with the gluino as the resonance, for squark-gluino
         production with a gluino heavier than the squarks *)
scheme = $ScriptCommandLine[[4]];
If[!MemberQ[{"NoDR", "DR", "DS", "DRgl", "DSgl"}, scheme],
   Print["The 3rd argument must be NoDR, DR, DS, DRgl or DSgl"]; Quit[1]
];
diagRemoval = StringStartsQ[scheme, "DR"];
diagSubtraction = StringStartsQ[scheme, "DS"];

Switch[model,
   (* exclude W, Z, gamma *)
   "MSSM"|"MRSSM"|"Sgluons", SetOptions[InsertFields, Model -> model, InsertionLevel -> {Particles}, ExcludeParticles -> {V[n_ /; n != 5]}],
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
      process = {F[3, {1}], F[4, {1}]} -> {S[13, {1}], S[14, {4}], V[5]};
      procName = "ud_suLsdRg";,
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
   17,
      process = {V[5], F[3, {1}]} -> {F[15], -F[15], F[3, {1}]};
      procName = "gu_glglbaru";,
   18,
      process = {V[5], -F[3, {1}]} -> {F[15], -F[15], -F[3, {1}]};
      procName = "gubar_glglbarubar";,
   (* squark + gluino; ug -> suR gl has the same matrix elements *)
   19,
      process = {F[3, {1}], V[5]} -> {S[13, {1}], -F[15], V[5]};
      procName = "ug_suLglbarg";,
   20,
      process = {V[5], V[5]} -> {S[13, {1}], -F[15], -F[3, {1}]};
      procName = "gg_suLglbarubar";,
   21,
      process = {F[3, {1}], -F[3, {1}]} -> {S[13, {1}], -F[15], -F[3, {1}]};
      procName = "uubar_suLglbarubar";,
   22,
      process = {F[4, {1}], -F[4, {1}]} -> {S[13, {1}], -F[15], -F[3, {1}]};
      procName = "ddbar_suLglbarubar";,
   23,
      process = {F[3, {1}], F[3, {1}]} -> {S[13, {1}], -F[15], F[3, {1}]};
      procName = "uu_suLglbaru";,
   24,
      process = {F[3, {1}], F[4, {1}]} -> {S[13, {1}], -F[15], F[4, {1}]};
      procName = "ud_suLglbard";,
   25,
      process = {F[3, {1}], -F[4, {1}]} -> {S[13, {1}], -F[15], -F[4, {1}]};
      procName = "udbar_suLglbardbar";,
   (* sgluon pair in the simplified model (S[25] = real colour-octet scalar O) *)
   26,
      process = {F[3, {1}], -F[3, {1}]} -> {S[25], S[25], V[5]};
      procName = "uubar_OOg";,
   27,
      process = {V[5], V[5]} -> {S[25], S[25], V[5]};
      procName = "gg_OOg";,
   28,
      process = {V[5], F[3, {1}]} -> {S[25], S[25], F[3, {1}]};
      procName = "gu_OOu";,
   29,
      process = {V[5], -F[3, {1}]} -> {S[25], S[25], -F[3, {1}]};
      procName = "gubar_OOubar";,
   (* squark + antisquark of another flavour; g u -> suL sdL* d has an on-shell
      gluino in s45 (u g -> suL gl, gl -> sdL* d) *)
   30,
      process = {F[3, {1}], -F[4, {1}]} -> {S[13, {1}], -S[14, {1}], V[5]};
      procName = "udbar_suLsdLdaggerg";,
   31,
      process = {V[5], F[3, {1}]} -> {S[13, {1}], -S[14, {1}], F[4, {1}]};
      procName = "gu_suLsdLdaggerd";,
   (* MSSM only: squark pairs with a chirality flip along a quark line (the
      Majorana gluino mass), forbidden by R-symmetry in the MRSSM *)
   32,
      process = {F[3, {1}], -F[3, {1}]} -> {S[13, {1}], -S[13, {4}], V[5]};
      procName = "uubar_suLsuRdaggerg";,
   33,
      process = {F[3, {1}], -F[4, {1}]} -> {S[13, {1}], -S[14, {4}], V[5]};
      procName = "udbar_suLsdRdaggerg";,
   34,
      process = {F[3, {1}], F[3, {1}]} -> {S[13, {1}], S[13, {1}], V[5]};
      procName = "uu_suLsuLg";,
   35,
      process = {F[3, {1}], F[4, {1}]} -> {S[13, {1}], S[14, {1}], V[5]};
      procName = "ud_suLsdLg";,
   36,
      process = {V[5], F[3, {1}]} -> {S[13, {1}], -S[13, {4}], F[3, {1}]};
      procName = "gu_suLsuRdaggeru";,
   37,
      process = {V[5], F[3, {1}]} -> {S[13, {1}], -S[14, {4}], F[4, {1}]};
      procName = "gu_suLsdRdaggerd";,
   38,
      process = {V[5], F[3, {1}]} -> {S[13, {1}], S[13, {1}], -F[3, {1}]};
      procName = "gu_suLsuLubar";,
   39,
      process = {V[5], F[3, {1}]} -> {S[13, {1}], S[14, {1}], -F[4, {1}]};
      procName = "gu_suLsdLdbar";,
   (* in both models *)
   40,
      process = {V[5], F[3, {1}]} -> {S[13, {1}], S[14, {4}], -F[4, {1}]};
      procName = "gu_suLsdRdbar";,
   _, Print["Unknown process ", processNr]; Quit[1]
];
If[model =!= "MSSM" && 32 <= processNr <= 39,
   Print["Process ", processNr, " exists only in the MSSM"]; Quit[1]
];

(* squark + gluino in the MSSM: the Majorana gluino is its own antiparticle,
   u g -> suL gl g etc. (procName without "bar" for the gluino) *)
If[model === "MSSM" && 15 <= processNr <= 25,
   process = process /. -F[15] -> F[15];
   procName = StringReplace[procName, "glbar" -> "gl"]
];
(* sgluon pair in the MRSSM: the pseudoscalar sigma_O = S[26] *)
If[model === "MRSSM" && 26 <= processNr <= 29,
   process = process /. S[25] -> S[26];
   procName = StringReplace[procName, "OO" -> "sigmaOsigmaO"]
];

gluinoQ[f_] := MatchQ[f, F[15, ___] | -F[15, ___]];
gluinoPair = gluinoQ[process[[2, 1]]];
hasGluino = AnyTrue[List @@ process[[2]], gluinoQ];
squarkGluino = hasGluino && !gluinoPair;
If[StringEndsQ[scheme, "gl"] && !squarkGluino,
   Print["The schemes DRgl and DSgl are only for squark-gluino production"]; Quit[1]
];
(* the particle whose propagator can go on shell in the real emission (DR and
   DS): the gluino in squark production, the squarks in gluino production, and
   either in squark-gluino production *)
{resonantField, resMass, resWidth} =
   If[gluinoPair || (squarkGluino && !StringEndsQ[scheme, "gl"]),
      {S[13], MassSq, WidthSq}, {F[15], MassGlu, WidthGlu}];
(* masses of the final-state particles 3 and 4 *)
{mass3, mass4} = Which[gluinoQ[#], MassGlu, MatchQ[#, S[25, ___]], MassO, MatchQ[#, S[26, ___]], MasssigmaO, True, MassSq]& /@ (List @@ process[[2]])[[{1, 2}]];
(* identical particles in the final state (the sgluon pair) *)
finalStateSymmetry = If[process[[2, 1]] === process[[2, 2]], 1/2, 1];

(* For gg->gluino gluino* g, FormCalc's TermCollect (pulling common factors
   out of the sums read back from FORM) cycles in its //. and hits the
   iteration limit, after which the generation doesn't finish in hours.
   TermCollect only rearranges the expression, so switch it off. *)
If[hasGluino,
   Unprotect[TermCollect];
   ClearAll[TermCollect];
   TermCollect[x_, ___] := x
];

top = CreateTopologies[0, 2 -> 3];
ins = InsertFields[top, process];
(* diagram removal *)
If[diagRemoval,
   (* a squark resonance can be a down-type squark too (u d -> suL gluino d: d-squark -> gluino d) *)
   resonantFields = If[resonantField === S[13], {S[13], S[14]}, {resonantField}];
   noResonanceQ[d__] := And @@ (Not[SChannelQ[#][d]] && Not[SChannelQ[-#][d]] & /@ resonantFields);
   ins = DiagramSelect[ins, noResonanceQ];
];

Neglect[MassFu[1]]=0;
Neglect[MassFu[2]]=0;
Neglect[MassFd[_]]=0;

mOfLeg[i_Integer] := TheMass[Flatten[List@@process][[i]]];
Square[mOfLeg[3]];
Square[mOfLeg[4]];

SetOptions[CalcFeynAmp, FermionChains->Chiral];
If[diagRemoval,
   SetOptions[PolarizationSum, GaugeTerms->True],
   SetOptions[PolarizationSum, GaugeTerms->Off]
];

(* For gg->suLsuL*g with Transverse->False FormCalc crashes because the
   expression is larger than a hardcoded maximal size. One needs to edit file
   ReadForm.tm in FormCalc directory and change TERMBUF to lets say 6000000 *)
amp =
   If[diagRemoval,
      CalcFeynAmp[CreateFeynAmp[ins], Invariants->False, Normalized->True, Transverse->True],
      CalcFeynAmp[CreateFeynAmp[ins], Invariants->False, Normalized->False, Transverse->False]
   ];
result = PolarizationSum[amp] //. Dispatch[Abbr[]] //. Dispatch[Subexpr[]];

(* With the polarization sums -g^{mu nu} (GaugeTerms->Off) the unphysical
   polarizations of two or more external gluons don't cancel: subtract the
   processes with each pair of gluons replaced by a ghost and an antighost (the
   ghost number is conserved: opposite ghosts for two incoming legs, the same
   ghost for an incoming and an outgoing leg) *)
If[Count[Flatten[List@@process], V[5]] >= 2 && !diagRemoval,
   f[proc_] := Module[{ins, amp},
      ins = InsertFields[top, proc];
      amp = CalcFeynAmp[CreateFeynAmp[ins], Invariants->False, Normalized->False, Transverse->False];
      PolarizationSum[amp] //. Dispatch[Abbr[]] //. Dispatch[Subexpr[]]
   ];
   Module[{legs = Flatten[List @@ process], gluonLegs, withGhosts},
      gluonLegs = Flatten[Position[legs, V[5]]];
      withGhosts[{i_, j_}, g_] := Module[{l = legs},
         l[[i]] = g;
         l[[j]] = If[(i <= 2) === (j <= 2), -g, g];
         l[[{1, 2}]] -> l[[{3, 4, 5}]]];
      ghostProcesses = Flatten[Table[withGhosts[ij, g], {ij, Subsets[gluonLegs, {2}]}, {g, {U[5], -U[5]}}]];
   ];
   Print["Ghost processes: ", ghostProcesses];
   result -= Plus@@(f /@ ghostProcesses)
];

momReplaceRules = {
   Pair[k[i_Integer], k[j_Integer]] /; j<i :> Pair[k[j], k[i]],
   Pair[k[i_Integer], k[4]] /; i<4 :> Pair[k[i], k[1]] + Pair[k[i], k[2]] - Pair[k[i], k[3]] - Pair[k[i], k[5]],
   Pair[k[4], k[5]] -> Pair[k[1], k[5]] + Pair[k[2], k[5]] - Pair[k[3], k[5]] - Pair[k[5], k[5]],
   Eps[k[i1_], k[i2_], k[i3_], k[4]] :> Eps[k[i1], k[i2], k[i3], k[1]] + Eps[k[i1], k[i2], k[i3], k[2]] - Eps[k[i1], k[i2], k[i3], k[3]] - Eps[k[i1], k[i2], k[i3], k[5]],
   Eps[k[i1_], k[i2_], k[4], k[5]] :> Eps[k[i1], k[i2], k[1], k[5]] + Eps[k[i1], k[i2], k[2], k[5]] - Eps[k[i1], k[i2], k[3], k[5]],
   Eps[k[i1_], k[i2_], k[i3_], k[i4_]] /; !OrderedQ[{i1,i2,i3,i4}] || !DuplicateFreeQ[{i1,i2,i3,i4}] :> Signature[{i1, i2, i3, i4}] * Eps@@(k /@ Sort[{i1, i2, i3, i4}]),
   Pair[k[i_Integer], k[i_Integer]] :> mOfLeg[i]^2
};
(* the gauge vectors of the physical polarization sums (diagram removal): the
   momentum of the other incoming parton *)
If[diagRemoval,
   result = result /. eta[1] -> k[2] /. eta[2] -> k[1]
];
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

(* Diagram subtraction (DS).
   The squared amplitude of all diagrams contains the gluino propagators that
   can go on shell, x_ij = 1/(s_ij - MassGlu^2) with s_ij = (k[i] + k[j])^2,
   at most as x_ij^2 (from |M_res,ij|^2), x_ij (interference with the other
   diagrams) and x_35 x_45 (interference of the two resonant amplitudes).
   With the width in the propagator, 1/(s_ij - MassGlu^2 + I MassGlu WidthGlu),
      x_ij^2    -> 1/((s_ij - MassGlu^2)^2 + MassGlu^2 WidthGlu^2) = BWij
      x_ij      -> Re[propagator] = (s_ij - MassGlu^2) BWij        = RePij
      x_35 x_45 -> Re[propagator_35 Conjugate[propagator_45]]     = X3545
   which is exact except for terms with a single Eps tensor times WidthGlu.
   These are odd under a reflection of the final state and vanish after the
   integration over the azimuth, so they are dropped (the Eps tensor terms
   vanish anyway in the squared amplitude without width).
   The subtraction term of resonance ij needs |M_res,ij|^2 (s_ij - MassGlu^2)^2,
   i.e. the coefficient of x_ij^2, at the momenta reshuffled on shell, where
   it is gauge invariant. *)
If[diagSubtraction,
   Module[{sqRule, uRule, sOf, sameQ, dens, vars, coefs, allowed, replacement},
      (* the squark propagators with the common mass MassSq; also in the
         invariants below, where a final-state squark (leg 3 in squark-gluino
         production) brings its own mass *)
      sqRule = If[resMass === MassSq, MassSu[_]|MassSd[_] -> MassSq, {}];
      result = result /. sqRule;
      uRule = U -> (mOfLeg[4]^2 + 2*mOfLeg[3]^2 - S - T - S35 - T15 - T25 /. sqRule);
      sOf[i_, j_] := ((mOfLeg[i]^2 + mOfLeg[j]^2 + 2 Pair[k[i], k[j]] //. momReplaceRules) /. toMandelstam) /. MassFu[n_ /; n<3]|MassFd[_] -> 0 /. sqRule;
      sameQ[a_, ij_] := PossibleZeroQ[Expand[(a - sOf @@ ij) /. uRule]];
      dens = Union[Cases[result, Den[_, resMass^2], Infinity]];
      resonances = Select[{{3, 5}, {4, 5}}, Function[ij, AnyTrue[dens, sameQ[#[[1]], ij]&]]];
      Print["Resonant ", resMass, " propagators in s_ij for ij = ", resonances];
      If[resonances === {}, Print["Error: no resonant propagator"]; Quit[1]];
      result = result /. Den[a_, resMass^2] :> Module[{ij = Select[resonances, sameQ[a, #]&]},
         If[ij === {}, Den[a, resMass^2], xRes @@ First[ij]]];
      result = result /. Eps[__] -> 0;
      vars = xRes @@@ resonances;
      coefs = CoefficientRules[result, vars];
      allowed = If[Length[vars] == 1, {{0}, {1}, {2}}, {{0, 0}, {1, 0}, {2, 0}, {0, 1}, {0, 2}, {1, 1}}];
      If[!SubsetQ[allowed, First /@ coefs],
         Print["Error: unexpected powers of the resonant propagators: ", First /@ coefs]; Quit[1]
      ];
      replacement[{i_, j_}, 1] := ToExpression["ReP" <> ToString[i] <> ToString[j]];
      replacement[{i_, j_}, 2] := ToExpression["BW" <> ToString[i] <> ToString[j]];
      replacement[_, 0] := 1;
      result = Total[Function[rule,
         rule[[2]]*If[rule[[1]] === {1, 1}, X3545, Times @@ MapThread[replacement, {resonances, rule[[1]]}]]] /@ coefs];
      subtractionTerms = Table[
         Total[Cases[coefs, (e_ -> c_) /; e === 2*UnitVector[Length[vars], n] :> c]],
         {n, Length[vars]}];
   ];
];

result = result /. Den[x_, y_] :> 1/(x-y);

Power[g3, n_] ^:= (alphas*4*Pi)^(n/2);
Conjugate[alphas] ^= alphas;

postprocess[expr_] := Module[{r = expr /. Den[x_, y_] :> 1/(x-y)},
   r = r /. U -> mOfLeg[4]^2 + 2*mOfLeg[3]^2 - S - T - S35 - T15 - T25;
   r/(alphas*Pi)^3
];

(* For a 2->3 process there are 5 independent Mandelstam variables.
   For example, one can choose set {S, T, T15, T25, S35} (in FC notation).
   The final expression seems actually shorter after substituting U *)
result = postprocess[result];
If[diagSubtraction, subtractionTerms = postprocess /@ subtractionTerms];

(* In FormCalc notation Eps represents -I*eps(....) meaning that Eps is complex
   Since squared 2->3 ME is real, terms with a single Eps have to vanish *)
(* With k[4] eliminated, every Eps is +-Eps[k[1], k[2], k[3], k[5]]: drop the odd
   part in Eps (exact, as the squared ME is real) after checking numerically that
   it vanishes. Simplify of the whole expression can take hours (gg -> sq gl qbar
   with all diagrams). *)
epsOrdered = Eps[k[1], k[2], k[3], k[5]];
If[!FreeQ[result, _Eps] &&
      AllTrue[Union[Cases[result, _Eps, Infinity]], Sort[List @@ #] === List @@ epsOrdered &],
   Module[{z, r, maxPow, coef, even, odd, point, num, oddN, evenN, gramEntry, gramDet},
      (* z counts the powers of Eps[k[1], k[2], k[3], k[5]]; Collect expands only
         the terms with z *)
      r = Collect[result /. Eps[a__] :> Signature[{a}] z, z];
      maxPow = Exponent[r, z];
      coef = Table[Coefficient[r, z, n], {n, 0, maxPow}];
      (* FormCalc's Eps is -I eps(...), and eps(a, b, c, d)^2 = -det of the Gram
         matrix of a, b, c, d (metric +---): Eps^2 = det G *)
      gramEntry[i_, j_] := Pair[k[Min[i, j]], k[Max[i, j]]] //. momReplaceRules /. toMandelstam /.
         MassFu[n_ /; n<3]|MassFd[_] -> 0;
      gramDet = Det[Table[gramEntry[i, j], {i, {1, 2, 3, 5}}, {j, {1, 2, 3, 5}}]];
      even = Sum[coef[[n + 1]] gramDet^(n/2), {n, 0, maxPow, 2}];
      odd = Sum[coef[[n + 1]], {n, 1, maxPow, 2}];
      point = {S -> 113/7, T -> -23/11, T15 -> -17/13, T25 -> -29/17, S35 -> 41/19,
         MassGlu -> 5/3, MassSq -> 7/4, MassO -> 13/5, MasssigmaO -> 13/5, alphas -> 1/9, Dminus4 -> 0};
      num = N[# /. Den[x_, y_] :> 1/(x - y) /. MassSu[_]|MassSd[_] -> MassSq /. point, 50] &;
      oddN = num[odd]; evenN = num[even];
      (* TrueQ: a symbol without a value must fail the check *)
      If[!TrueQ[Abs[oddN] <= 10^-30 Abs[evenN] && evenN != 0],
         Print["Error: the odd part in Eps doesn't vanish: ", oddN, " vs ", evenN]; Quit[1]];
      Print["Eps tensors: odd part (up to power ", maxPow, ") vanishes numerically, dropped"];
      result = even
   ]
];
If[!FreeQ[result, _Eps],
   Print["Trying to simplify Eps tensors..."];
   result =
      Simplify[
         result,
         ComplexityFunction -> (100*Count[#, _Eps, {0, Infinity}] + LeafCount[#])&,
         TimeConstraint->Infinity
   ];
   If[!FreeQ[result, _Eps],
      Print[result];
      If[FreeQ[result, _Complex], Print["The amplitude is strictly real"]];
      Print["Error: Eps tensor doesn't vanish!"];
      Quit[1],
      Print["Eps tensors vanished"]
   ];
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
      9|10|11|12|13|14|17|18|19, 1/8*1/3,
      15|21|22|23|24|25|26, 1/9,
      16|20|27, 1/8^2,
      28|29, 1/8*1/3,
      30|32|33|34|35, 1/9,
      31|36|37|38|39|40, 1/8*1/3,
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
      9|10|11|12|13|14|17|18|19, 1/2,
      15|21|22|23|24|25|26, 1,
      16|20|27, 1/2^2,
      28|29, 1/2,
      30|32|33|34|35, 1,
      31|36|37|38|39|40, 1/2,
      _, Print["Unknown color average"]; Quit[1]
   ];
helSum =
   Switch[processNr,
      1|2|3|4|5|6|7, 1,
      9|10|11|12|13|14, 2,
      (* outgoing gluinos (and quark) *)
      15|16, 4,
      17|18, 8,
      (* outgoing gluino (and quark) *)
      19, 2,
      20|21|22|23|24|25, 4,
      (* sgluon pair (and outgoing quark) *)
      26|27, 1,
      28|29, 2,
      (* squark + antisquark (and outgoing quark) *)
      30|32|33|34|35, 1,
      31|36|37|38|39|40, 2,
      _, Print["Unknown helicity sum"]; Quit[1]
   ];

result = result*colAverage*helSum*polAverage*finalStateSymmetry;

Needs["MultivariateApart`", FileNameJoin[{ParentDirectory @ DirectoryName @ $InputFileName, "MultivariateApart.wl"}]];
result = result /. MassSu[_]|MassSd[_]->MassSq;
(* MultivariateApart first applies Together to the whole expression. For the
   gluino pair (gg -> gluino gluino* g: 84100 terms, LeafCount 3*10^7) that
   doesn't finish in hours, so expand the sums without denominators, take
   Together term by term and skip that step: the same partial fractions in about
   2 minutes. The terms must be simple rational functions, so if this fails, fall back to
   the default. *)
termwiseApart[expr_] := Module[{terms, res},
   terms = Expand[expr, x_ /; !FreeQ[x, Plus] && FreeQ[x, Power[_, _?Negative]]];
   terms = If[Head[terms] === Plus, Plus @@ (Together /@ List @@ terms), Together[terms]];
   res = Quiet[Check[MultivariateApart[terms, PreTransformation -> Identity, PartitionSize -> 1000], $Failed]];
   If[res === $Failed,
      Print["MultivariateApart term by term failed, using the default"];
      MultivariateApart[expr],
      res
   ]
];
(* Partial fractions or not. FormCalc's form, a sum of products of propagators, is
   accurate near the soft and collinear cuts; the partial fractions cancel there between
   terms, and lose all digits for a soft parton when an internal line goes on shell as
   E5 -> 0 (e.g. the gluino in g g -> suL glbar ubar for m_gluino = m_squark: relative
   error 3e2 at E5 = 1e-9 sqrt(s)/2, the end of the hard region without a Born). Both are
   optimised by optimize_hard.py (FORM), after which the partial fractions can be much
   faster. They are kept for the files below: those where FormCalc's form is less
   accurate, or no more than 10 times as accurate and more than 2 times slower (checked
   against float128 at generic, soft (x = 1e-9..1e-2), collinear and threshold points for
   m_gluino/m_squark = 1000/1500 and 1500/1500 (DR, DS: 1000/1500 only, as they are used only
   for unequal masses), 2026-12-25). For a new process, compare the two:
   RSYM_PARTIAL_FRACTIONS=all or none in the environment overrides the list. *)
keepPartialFractions = {
   "mrssm_ddbar_suLglbarubar_hard-DS", "mrssm_ddbar_suLglbarubar_hard-DSgl", "mrssm_ddbar_suLsuLdaggerg_hard",
   "mrssm_gd_suLsuLdaggerd_hard", "mrssm_gg_glglbarg_hard", "mrssm_gg_sigmaOsigmaOg_hard",
   "mrssm_gg_suLglbarubar_hard-DS", "mrssm_gg_suLglbarubar_hard-DSgl", "mrssm_gg_suLsuLdaggerg_hard",
   "mrssm_gubar_suLsuLdaggerubar_hard-DR", "mrssm_gubar_suLsuLdaggerubar_hard-DS", "mrssm_gu_glglbaru_hard-DR",
   "mrssm_gu_glglbaru_hard-DS", "mrssm_gu_suLsdLdaggerd_hard-DR", "mrssm_gu_suLsuLdaggeru_hard-DR",
   "mrssm_gu_suLsuLdaggeru_hard-DS", "mrssm_gu_suLsuRubar_hard-DR", "mrssm_gu_suLsuRubar_hard-DS",
   "mrssm_udbar_suLglbardbar_hard", "mrssm_udbar_suLglbardbar_hard-DR", "mrssm_udbar_suLglbardbar_hard-DS",
   "mrssm_ud_suLglbard_hard", "mrssm_ud_suLglbard_hard-DR", "mrssm_ud_suLglbard_hard-DS",
   "mrssm_ug_suLglbarg_hard", "mrssm_uubar_suLglbarubar_hard-DR", "mrssm_uubar_suLglbarubar_hard-DRgl",
   "mrssm_uubar_suLglbarubar_hard-DS", "mrssm_uubar_suLglbarubar_hard-DSgl", "mssm_ddbar_suLglubar_hard-DS",
   "mssm_ddbar_suLglubar_hard-DSgl", "mssm_ddbar_suLsuLdaggerg_hard", "mssm_gd_suLsuLdaggerd_hard",
   "mssm_gg_glglg_hard", "mssm_gg_suLglubar_hard-DS", "mssm_gg_suLglubar_hard-DSgl",
   "mssm_gg_suLsuLdaggerg_hard", "mssm_gubar_glglubar_hard-DR", "mssm_gubar_suLsuLdaggerubar_hard-DR",
   "mssm_gubar_suLsuLdaggerubar_hard-DS", "mssm_gu_glglu_hard-DR", "mssm_gu_suLsdLdaggerd_hard-DR",
   "mssm_gu_suLsdRdbar_hard-DR", "mssm_gu_suLsuLdaggeru_hard-DR", "mssm_gu_suLsuLdaggeru_hard-DS",
   "mssm_gu_suLsuRubar_hard-DR", "mssm_gu_suLsuRubar_hard-DS", "mssm_udbar_suLgldbar_hard-DR",
   "mssm_udbar_suLgldbar_hard-DS", "mssm_ud_suLgld_hard-DR", "mssm_ud_suLgld_hard-DS",
   "mssm_ug_suLglg_hard", "mssm_uubar_suLglubar_hard-DRgl", "mssm_uubar_suLglubar_hard-DS",
   "mssm_uubar_suLglubar_hard-DSgl", "mssm_uu_suLglu_hard-DS", "sgluons_gg_OOg_hard"
};
fileBase = ToLowerCase[model] <> "_" <> procName <> "_hard" <> If[scheme === "NoDR", "", "-" <> scheme];
partialFractionsQ = Switch[Environment["RSYM_PARTIAL_FRACTIONS"],
   "all", True,
   "none", False,
   $Failed, MemberQ[keepPartialFractions, fileBase],
   _, Print["RSYM_PARTIAL_FRACTIONS must be all or none"]; Quit[1]
];
Print[If[partialFractionsQ, "partial fractions (MultivariateApart)", "no partial fractions"], " for ", fileBase];
apart[expr_] := Which[!partialFractionsQ, expr, hasGluino, termwiseApart[expr], True, MultivariateApart[expr]];
result = apart[result];
If[diagSubtraction,
   (* with the same factors as the full ME: on shell, |M|^2 (s - m^2)^2 -> the subtraction term *)
subtractionTerms = (If[partialFractionsQ, MultivariateApart, Identity][#*colAverage*helSum*polAverage*finalStateSymmetry /. MassSu[_]|MassSd[_]->MassSq])& /@ subtractionTerms
];

Unprotect[Power];
Format[Power[x_, i_Integer], CForm] := Format["pow<" <> ToString[i] <> ">(" <> ToString@CForm[x] <> ")", OutputForm];
Format[Power[x_, i_Integer], CForm] := Format["pow<" <> ToString[i] <> ">(" <> ToString@CForm[x] <> ")", OutputForm];
squareAbbreviation = {MassGlu, MassSq, MassO, MassTop, MasssigmaO, MassphiO, mu};
(Format[Power[#, 2], CForm] := Format[ToString[#] <> "2", OutputForm])& /@ squareAbbreviation;
Format[Power[x_ /; MemberQ[squareAbbreviation, x], i_Integer /; EvenQ[i]], CForm] := Format["pow<" <> ToString[i/2] <> ">(" <> ToString@CForm[x^2] <> ")", OutputForm];
Protect[Power];

filePath = FileNameJoin[{"src", "models", model, fileBase <> ".cpp"}];
Print["Writing to " <> filePath];

(* the momenta are in the partonic centre-of-mass frame, with the incoming
   partons along the z axis *)
preamble[expr_] :=
"   const double k12 = p[0][0]*p[1][0]-p[0][3]*p[1][3];
   const double k13 = p[0][0]*p[2][0]-p[0][3]*p[2][3];
   const double S   = 2*k12;
   const double T   = pow<2>(" <> ToString[mass3] <> ") - 2*k13;\n" <>
   If[!FreeQ[expr, T15], "   const double T15 = -2*(p[0][0]*p[4][0]-p[0][3]*p[4][3]);\n", ""] <>
   If[!FreeQ[expr, T25], "   const double T25 = -2*(p[1][0]*p[4][0]-p[1][3]*p[4][3]);\n", ""] <>
   (* S35 also enters D35 of the Breit-Wigner factors (widthPreamble) *)
   If[!FreeQ[expr, S35 | BW35 | ReP35 | X3545],
"   const double k35 = p[2][0]*p[4][0]-p[2][1]*p[4][1]-p[2][2]*p[4][2]-p[2][3]*p[4][3];
   const double S35 = pow<2>(" <> ToString[mass3] <> ") + 2*k35;\n", ""] <>
   If[!FreeQ[expr, MassGlu^n_ /; EvenQ[n]], "   const double MassGlu2 = pow<2>(MassGlu);\n", ""] <>
   If[!FreeQ[expr, MassSq^n_ /; EvenQ[n]],  "   const double MassSq2 = pow<2>(MassSq);\n", ""] <>
   If[!FreeQ[expr, MassO^n_ /; EvenQ[n]],  "   const double MassO2 = pow<2>(MassO);\n", ""] <>
   If[!FreeQ[expr, MasssigmaO^n_ /; EvenQ[n]],  "   const double MasssigmaO2 = pow<2>(MasssigmaO);\n", ""];

(* Breit-Wigner factors of the DS functions, see above *)
widthPreamble[expr_] := StringJoin[
   If[!FreeQ[expr, BW45 | ReP45 | X3545],
"   const double k45 = p[3][0]*p[4][0]-p[3][1]*p[4][1]-p[3][2]*p[4][2]-p[3][3]*p[4][3];
   const double D45 = pow<2>(" <> ToString[mass4] <> ") + 2*k45 - pow<2>(" <> ToString[resMass] <> ");\n", ""],
   If[!FreeQ[expr, BW35 | ReP35 | X3545],
"   const double D35 = S35 - pow<2>(" <> ToString[resMass] <> ");\n", ""],
"   const double MG2 = pow<2>(" <> ToString[resMass] <> "*" <> ToString[resWidth] <> ");\n",
   If[!FreeQ[expr, BW35 | ReP35 | X3545], "   const double BW35 = 1./(pow<2>(D35) + MG2);\n", ""],
   If[!FreeQ[expr, BW45 | ReP45 | X3545], "   const double BW45 = 1./(pow<2>(D45) + MG2);\n", ""],
   If[!FreeQ[expr, ReP35], "   const double ReP35 = D35*BW35;\n", ""],
   If[!FreeQ[expr, ReP45], "   const double ReP45 = D45*BW45;\n", ""],
   If[!FreeQ[expr, X3545], "   const double X3545 = (D35*D45 + MG2)*BW35*BW45;\n", ""]
];

writeFunction[name_String, expr_, comment_String] :=
"// " <> comment <> "\n" <>
"double " <> model <> "::" <> name <> "(const double alphas, std::array<std::array<double, 4>, 5> const &p) const {\n" <>
   preamble[expr] <>
   If[FreeQ[expr, BW35 | BW45 | ReP35 | ReP45 | X3545], "", widthPreamble[expr]] <>
"   const double res = " <>
      (* Pi is left when MultivariateApart gave up (no cancellation against the
         overall 1/(alphas*Pi)^3) *)
      ToString@CForm[expr /. Pi -> pi] <> ";\n" <>
"   return pow<3>(alphas*pi)*res;\n}\n";

baseName = "matrixHard_" <> procName <> If[scheme === "NoDR", "", "_" <> scheme];

(* write final expression to a file *)
WriteString[
   filePath,
   If[diagSubtraction,
      StringRiffle[
         Join[
            {writeFunction[baseName, result,
               "|M|^2 of all diagrams, with the width in the propagators that can go on shell (see generate_hard.wl)"]},
            MapThread[
               writeFunction[baseName <> "_res" <> ToString[#1[[1]]] <> ToString[#1[[2]]], #2,
                  "|M_res|^2 (s_" <> ToString[#1[[1]]] <> ToString[#1[[2]]] <> " - " <> ToString[resMass] <> "^2)^2 of the diagrams with an s-channel " <> ToString[resMass] <> " in s_" <>
                  ToString[#1[[1]]] <> ToString[#1[[2]]] <> ", for the DS subtraction term at on-shell momenta"]&,
               {resonances, subtractionTerms}]
         ],
         "\n"
      ],
      writeFunction[baseName, result, "generated by ancillary/generate_MEs/generate_hard.wl"]
   ]
];
