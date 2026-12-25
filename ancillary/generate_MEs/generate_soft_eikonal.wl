(* The soft (eikonal) limit of a 2->3 real emission from colour-correlated 2->2 Born
   matrix elements,

      |M_{n+1}|^2 -> -g^2 Sum_{k,l} (p_k.p_l)/((p_k.p5)(p_l.p5)) <M|T_k.T_l|M>,

   in the same output format as generate_soft2.wl with SoftLimit (the leading term
   in the soft limit, in S, T, S35, T15, T25 and Dminus4), so that
   partial_fraction_soft.wl and integrate_soft.wl can be applied to it unchanged.
   This avoids the 2->3 helicity matrix elements, which for gg -> glglbar g in D
   dimensions need more than 20 GB.

   Usage: wolframscript -file generate_soft_eikonal.wl MRSSM <processNr>
   with the process numbers of generate_hard.wl (15 uubar_glglbarg, 16 gg_glglbarg, 19 ug_suLglbarg;
   5 and 7 for squarks).
   Writes soft_mes/<model>/<procName>_eik_for_soft.m.

   The Born is computed as in generate_virt.wl (D-dimensional fermion traces,
   4-dimensional polarization sums of the incoming gluons with gauge terms), the
   colour sums (ColourME) are replaced by colour-correlated ones, computed
   numerically from the SU(3) generators. The generators of each leg are chosen
   such that colour is conserved, Sum_k T_k = 0, which is checked. *)

<<FeynArts.m;
<<FormCalc.m;

(* the model files are in ../models; first in the path, since FeynArts has an MSSM.mod of its own *)
PrependTo[$ModelPath, FileNameJoin[{ParentDirectory @ DirectoryName @ $InputFileName, "models"}]];

If[Length[$ScriptCommandLine] != 3,
   Print["Usage: wolframscript -file generate_soft_eikonal.wl <model> <processNr>"];
   Quit[1]
];
model = $ScriptCommandLine[[2]];
processNr = ToExpression[$ScriptCommandLine[[3]]];

SetOptions[InsertFields, Model -> model, ExcludeParticles -> {V[n_ /; n != 5]}];

Switch[processNr,
   (* squark pairs, for validation against generate_soft2.wl *)
   5,
      process = {F[3, {1}], -F[3, {1}]} -> {S[13, {1}], -S[13, {1}]};
      procName = "uubar_suLsuLdaggerg",
   7,
      process = {V[5], V[5]} -> {S[13, {1}], -S[13, {1}]};
      procName = "gg_suLsuLdaggerg",
   (* further squark pairs, numbered as in generate_hard.wl *)
   3,
      process = {F[3, {1}], F[3, {1}]} -> {S[13, {1}], S[13, {4}]};
      procName = "uu_suLsuRg",
   4,
      process = {F[3, {1}], F[4, {1}]} -> {S[13, {1}], S[14, {4}]};
      procName = "ud_suLsdRg",
   6,
      process = {F[4, {1}], -F[4, {1}]} -> {S[13, {1}], -S[13, {1}]};
      procName = "ddbar_suLsuLdaggerg",
   (* MSSM only: chirality flips by the Majorana gluino mass *)
   32,
      process = {F[3, {1}], -F[3, {1}]} -> {S[13, {1}], -S[13, {4}]};
      procName = "uubar_suLsuRdaggerg",
   33,
      process = {F[3, {1}], -F[4, {1}]} -> {S[13, {1}], -S[14, {4}]};
      procName = "udbar_suLsdRdaggerg",
   34,
      process = {F[3, {1}], F[3, {1}]} -> {S[13, {1}], S[13, {1}]};
      procName = "uu_suLsuLg",
   35,
      process = {F[3, {1}], F[4, {1}]} -> {S[13, {1}], S[14, {1}]};
      procName = "ud_suLsdLg",
   15,
      process = {F[3, {1}], -F[3, {1}]} -> {F[15], -F[15]};
      procName = "uubar_glglbarg",
   16,
      process = {V[5], V[5]} -> {F[15], -F[15]};
      procName = "gg_glglbarg",
   19,
      process = {F[3, {1}], V[5]} -> {S[13, {1}], -F[15]};
      procName = "ug_suLglbarg",
   (* sgluon pair in the simplified model (S[25] = real colour-octet scalar O) *)
   26,
      process = {F[3, {1}], -F[3, {1}]} -> {S[25], S[25]};
      procName = "uubar_OOg",
   27,
      process = {V[5], V[5]} -> {S[25], S[25]};
      procName = "gg_OOg",
   (* squark + antisquark of another flavour *)
   28,
      process = {F[3, {1}], -F[4, {1}]} -> {S[13, {1}], -S[14, {1}]};
      procName = "udbar_suLsdLdaggerg",
   _, Print["Unknown process ", processNr]; Quit[1]
];

If[model =!= "MSSM" && MemberQ[{32, 33, 34, 35}, processNr],
   Print["Process ", processNr, " exists only in the MSSM"]; Quit[1]
];
(* gluino pairs and squark + gluino in the MSSM: the Majorana gluino is its own
   antiparticle, g g -> gl gl, u g -> suL gl (fileName without "bar") *)
If[model === "MSSM" && MemberQ[{15, 16, 19}, processNr],
   process = process /. -F[15] -> F[15];
   procName = StringReplace[procName, "glbar" -> "gl"]
];
(* sgluon pair in the MRSSM: the pseudoscalar sigma_O = S[26] *)
If[model === "MRSSM" && MemberQ[{26, 27}, processNr],
   process = process /. S[25] -> S[26];
   procName = StringReplace[procName, "OO" -> "sigmaOsigmaO"]
];

(* averaging factors as in generate_soft2.wl *)
colAverage = Switch[processNr, 3|4|5|6|15|26|28|32|33|34|35, 1/9, 7|16|27, 1/8^2, 19, 1/(3*8)];
polAverage = Switch[processNr, 3|4|5|6|15|26|28|32|33|34|35, 1, 7|16|27, 1/2^2, 19, 1/2];
(* identical particles in the final state (the sgluon pair) *)
finalStateSymmetry = If[process[[2, 1]] === process[[2, 2]], 1/2, 1];
(* FormCalc averages over the helicities of all external fermions: sum over
   those of the outgoing gluinos *)
helSum = 2^Count[List @@ process[[2]], F[15] | -F[15]];

Neglect[MassFu[1]] = 0;
Neglect[MassFu[2]] = 0;
Neglect[MassFd[_]] = 0;

SetOptions[CalcFeynAmp, FermionChains->VA, Dimension->0, FermionOrder->None];
SetOptions[HelicityME, Dimension->0];
SetOptions[PolarizationSum, Dimension->4, GaugeTerms->True];

born = CalcFeynAmp[CreateFeynAmp[InsertFields[CreateTopologies[0, 2->2], process]]];
_Hel = 0;
born2 = SquaredME[born];
born2 = PolarizationSum[born2[[1]] /. born2[[2]] /. HelicityME[born]];

(* ---- colour ---- *)
legs = Flatten[List @@ process];
(* the colour index FeynArts gives each leg, and its dimension *)
adjointQ[f_] := MatchQ[f, V[5] | F[15] | -F[15] | S[25] | S[26]];
colIndex[i_] := If[adjointQ[legs[[i]]],
   ToExpression["Glu" <> ToString[i]], ToExpression["Col" <> ToString[i]]];
colDim[i_] := If[adjointQ[legs[[i]]], 8, 3];

lambda = {
   {{0,1,0},{1,0,0},{0,0,0}}, {{0,-I,0},{I,0,0},{0,0,0}}, {{1,0,0},{0,-1,0},{0,0,0}},
   {{0,0,1},{0,0,0},{1,0,0}}, {{0,0,-I},{0,0,0},{I,0,0}}, {{0,0,0},{0,0,1},{0,1,0}},
   {{0,0,0},{0,0,-I},{0,I,0}}, {{1,0,0},{0,1,0},{0,0,-2}}/Sqrt[3]};
tF = lambda/2;
fABC = Table[-2 I Tr[(tF[[a]].tF[[b]] - tF[[b]].tF[[a]]).tF[[c]]], {a, 8}, {b, 8}, {c, 8}];
(* generators in the adjoint, (F^b)_{a a'} = -I f^{b a a'} *)
tA = Table[-I fABC[[b]], {b, 8}];

(* numerical values of FeynArts/FormCalc colour objects with numerical indices *)
colourValue[expr_] := expr /. {
   (* SUNT[a1, ..., an, i, j] = (T^a1 ... T^an)_ij, with i = j = 0 the trace *)
   SUNT[i_Integer, j_Integer] :> KroneckerDelta[i, j],
   SUNT[as__Integer, 0, 0] :> Tr[Dot @@ tF[[{as}]]],
   SUNT[as__Integer, i_Integer, j_Integer] :> (Dot @@ tF[[{as}]])[[i, j]],
   SUNF[a_Integer, b_Integer, c_Integer] :> fABC[[a, b, c]],
   SUNF[a_Integer, b_Integer, c_Integer, d_Integer] :> Sum[fABC[[a, b, e]] fABC[[e, c, d]], {e, 8}],
   IndexDelta[i_Integer, j_Integer] :> KroneckerDelta[i, j]};

sunSymbols = Union[Cases[born2, Mat[s_, _] :> s, Infinity], Cases[born2, Mat[_, s_] :> s, Infinity]];
sunSymbols = Select[sunSymbols, StringMatchQ[ToString[#], "SUN" ~~ __]&];
Print["colour structures: ", sunSymbols, " = ", sunSymbols /. Abbr[]];

tensor[s_] := tensor[s] = Module[{e = s //. Abbr[], t},
   t = Table[colourValue[e /. Thread[(colIndex /@ Range[4]) -> {i1, i2, i3, i4}]],
      {i1, colDim[1]}, {i2, colDim[2]}, {i3, colDim[3]}, {i4, colDim[4]}];
   If[!ArrayQ[t, 4, NumericQ], Print["Error: unknown colour object in ", e]; Quit[1]];
   t];

(* apply the matrix m to the colour index of leg n of the tensor t *)
swap[n_] := If[n == 1, Range[4], Permute[Range[4], Cycles[{{1, n}}]]];
applyOp[t_, n_, m_] := Transpose[m . Transpose[t, swap[n]], swap[n]];

(* generators of the fundamental legs: T or -T^T, chosen by colour conservation *)
fundLegs = Select[Range[4], colDim[#] == 3&];
gen[n_, sign_] := If[colDim[n] == 8, tA, If[sign == 1, tF, -Transpose /@ tF]];
conservedQ[signs_] := And @@ Flatten @ Table[
   Chop[N[Total[Abs[Flatten[Sum[applyOp[tensor[s], n, gen[n, signs[[n]]][[b]]], {n, 4}]]]]]] == 0,
   {s, sunSymbols}, {b, 8}];
signChoices = Select[Tuples[{1, -1}, 4], Function[sg, And @@ (sg[[#]] == 1& /@ Complement[Range[4], fundLegs])]];
signChoices = Select[signChoices, conservedQ];
If[signChoices === {}, Print["Error: no choice of generators conserves colour"]; Quit[1]];
signs = First[signChoices];
Print["generators per leg (1: T, -1: -T^T, adjoint legs 1): ", signs];

(* <SUNi| T_k.T_l |SUNj> summed over all colours *)
corrMat[n_, l_][si_, sj_] := Sum[
   Total[Flatten[applyOp[applyOp[tensor[si], l, gen[l, signs[[l]]][[b]]], n, gen[n, signs[[n]]][[b]]]
      * Conjugate[tensor[sj]]]], {b, 8}];
corrRules[n_, l_] := Flatten @ Table[Mat[si, sj] -> Simplify[corrMat[n, l][si, sj]], {si, sunSymbols}, {sj, sunSymbols}];

(* check: the plain colour sums agree with FormCalc's ColourME *)
plainRules = Flatten @ Table[Mat[si, sj] -> Simplify[Total[Flatten[tensor[si] Conjugate[tensor[sj]]]]], {si, sunSymbols}, {sj, sunSymbols}];
If[Sort[plainRules] =!= Sort[Select[ColourME[born], MemberQ[sunSymbols, #[[1, 1]]]&]],
   Print["Error: colour sums differ from ColourME: ", plainRules, " vs ", ColourME[born]]; Quit[1]
];

(* ---- kinematics: 2->2 Born at the momenta of the soft limit ---- *)
mOf[i_] := TheMass[legs[[i]]] /. MassFu[_]|MassFd[_] -> 0 /. MassSu[_]|MassSd[_] -> MassSq;
m3 = mOf[3]; m4 = mOf[4];
bornPair = {
   Pair[k[1], k[1]] -> 0, Pair[k[2], k[2]] -> 0,
   Pair[k[3], k[3]] -> m3^2, Pair[k[4], k[4]] -> m4^2,
   Pair[k[1], k[2]] -> S/2,
   Pair[k[1], k[3]] -> (m3^2 - T)/2, Pair[k[2], k[4]] -> (m4^2 - T)/2,
   Pair[k[2], k[3]] -> (m3^2 - U)/2, Pair[k[1], k[4]] -> (m4^2 - U)/2,
   Pair[k[3], k[4]] -> (S - m3^2 - m4^2)/2};
toBornInvariants[e_] := e /. eta[1] -> k[2] /. eta[2] -> k[1] /.
   Pair[k[i_], k[j_]] /; i > j :> Pair[k[j], k[i]] /. bornPair /.
   (* four momenta of a 2->2 process are linearly dependent *)
   Eps[k[_], k[_], k[_], k[_]] -> 0 /.
   Den[x_, y_] :> 1/(x - y) /. MassSu[_]|MassSd[_] -> MassSq /.
   (* Neglect doesn't remove the quark masses from the amplitude *)
   MassFu[_]|MassFd[_] -> 0 /.
   U -> m3^2 + m4^2 - S - T;

(* p_k.p5 in the variables of generate_soft2.wl *)
(* with the factors 1/2 outside the sums: integrate_soft.wl matches the
   denominators literally, e.g. (S35p + T15 + T25)^-1 *)
dotSoft = {-T15/2, -T25/2, (S35 - m3^2)/2, -(T15 + T25 + S35 - m3^2)/2};
dotBorn[i_, j_] := toBornInvariants[Pair[k[Min[i, j]], k[Max[i, j]]]];

bornIdentity = toBornInvariants[ExpandSums[born2 /. ColourME[born] //. Dispatch[SubExpr[]] //. Dispatch[Abbr[]]]];
If[!FreeQ[bornIdentity, eta | Pair | Eps | MassFu | MassFd], Print["Error: Born not reduced to invariants"]; Quit[1]];

bornCorr[i_, j_] := bornCorr[i, j] =
   toBornInvariants[ExpandSums[born2 /. corrRules[i, j] /. ColourME[born] //. Dispatch[SubExpr[]] //. Dispatch[Abbr[]]]];

(* checks: T_k.T_k = C_k and Sum_l T_k.T_l = 0 *)
casimir[i_] := If[colDim[i] == 8, 3, 4/3];
numPoint = {S -> 7^2, T -> -11, MassGlu -> 3, MassSq -> 4, MassO -> 3, MasssigmaO -> 3, Dminus4 -> 1/7};
Do[
   (* TrueQ: a symbol left in the expression must fail the check *)
   If[!TrueQ[Chop[N[(bornCorr[i, i] - casimir[i] bornIdentity) /. numPoint, 30]] == 0],
      Print["Error: T_", i, "^2 != C_", i]; Quit[1]];
   If[!TrueQ[Chop[N[Sum[bornCorr[i, j], {j, 4}] /. numPoint, 30]] == 0],
      Print["Error: colour not conserved for leg ", i]; Quit[1]],
   {i, 4}];
Print["Colour-correlated Borns: Casimirs and colour conservation OK"];

Power[g3, n_] ^:= (alphas*4*Pi)^(n/2);
Conjugate[alphas] ^= alphas;

result = -4 Pi alphas Sum[
   bornCorr[i, j] dotBorn[i, j]/(dotSoft[[i]] dotSoft[[j]]),
   {i, 4}, {j, 4}];
result = result/(alphas*Pi)^3*colAverage*polAverage*helSum*finalStateSymmetry;
(* the couplings enter only as (4 Pi alphas)^3/(alphas Pi)^3: cancel them *)
result = result /. alphas -> 1/Pi;
If[!FreeQ[result, alphas | Pi], Print["Error: alphas or Pi left"]; Quit[1]];
result = Collect[result, {T15, T25, S35}, Simplify];

Put[result, FileNameJoin[{DirectoryName @ $InputFileName, "soft_mes", ToLowerCase[model], procName <> "_eik_for_soft.m"}]];
Print["written ", procName <> "_eik_for_soft.m"];
