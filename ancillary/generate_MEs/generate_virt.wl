<<FeynArts.m;
<<FormCalc.m;

(* default is 1 for one-loop which is fine for UV divergences but not for IR
   ones *)
$Dminus4MaxPower = 2;

(* topologies *)
treeTop = CreateTopologies[0, 2->2];
virtTop = CreateTopologies[1, 2->2, ExcludeTopologies->{Tadpoles,   WFCorrections}];
ctTop = CreateCTTopologies[1, 2->2, ExcludeTopologies->{TadpoleCTs, WFCorrectionCTs}];

(* process *)
model = $ScriptCommandLine[[2]];
processNr = ToExpression[$ScriptCommandLine[[3]]];

SetOptions[InsertFields, Model -> model <> "EWSB_myRenConst", ExcludeParticles -> {V[n_ /; n != 5]}];

Switch[processNr,
   3, process = {F[3, {1}], F[3, {1}]} ->  {S[13, {1}], S[13, {4}]}; fileName = "uu_suLsuR",
   5, process = {F[3, {1}], -F[3, {1}]} -> {S[13,{1}], -S[13,{1}]};  fileName = "uubar_suLsuLdagger",
   6, process = {F[4, {1}], -F[4, {1}]} -> {S[13,{1}], -S[13,{1}]};  fileName = "ddbar_suLsuLdagger",
   7, process = {V[5], V[5]} -> {S[13,{1}], -S[13,{1}]}; fileName = "gg_suLsuLdagger",
   8, process = {-F[3, {1}], -F[3, {1}]} ->  {-S[13, {1}], -S[13, {4}]}; fileName = "ubarubar_suLdaggersuRdagger",
   9, process = {F[3, {1}], F[4, {1}]} ->  {S[13, {1}], S[14, {4}]}; fileName = "ud_suLsdR",
   (* Dirac gluino pair *)
   10, process = {F[3, {1}], -F[3, {1}]} -> {F[15], -F[15]}; fileName = "uubar_glglbar",
   11, process = {V[5], V[5]} -> {F[15], -F[15]}; fileName = "gg_glglbar",
   (* squark gluino *)
   12, process = {F[3, {1}], V[5]} -> {S[13, {1}], -F[15]}; fileName = "ug_suLglbar",
   13, process = {F[3, {1}], V[5]} -> {S[13, {4}], F[15]}; fileName = "ug_suRgl",
   (* sgluon pair in the simplified model (S[25] = real colour-octet scalar O) *)
   14, process = {F[3, {1}], -F[3, {1}]} -> {S[25], S[25]}; fileName = "uubar_OO",
   15, process = {V[5], V[5]} -> {S[25], S[25]}; fileName = "gg_OO",
   (* squark + antisquark of another flavour: u dbar -> suL conj(sdL); suR conj(sdR)
      has the same matrix element, R-symmetry forbids suL conj(sdR) *)
   16, process = {F[3, {1}], -F[4, {1}]} -> {S[13, {1}], -S[14, {1}]}; fileName = "udbar_suLsdLdagger",
   (* MSSM only: the Majorana gluino flips the squark chirality along a quark
      line (amplitudes proportional to MassGlu), which R-symmetry forbids in
      the MRSSM *)
   17, process = {F[3, {1}], -F[3, {1}]} -> {S[13, {1}], -S[13, {4}]}; fileName = "uubar_suLsuRdagger",
   18, process = {F[3, {1}], -F[4, {1}]} -> {S[13, {1}], -S[14, {4}]}; fileName = "udbar_suLsdRdagger",
   19, process = {F[3, {1}], F[3, {1}]} -> {S[13, {1}], S[13, {1}]}; fileName = "uu_suLsuL",
   20, process = {F[3, {1}], F[4, {1}]} -> {S[13, {1}], S[14, {1}]}; fileName = "ud_suLsdL",
   _, Print["Unknown process ", processNr]
];

(* sgluon pair in the MRSSM: the pseudoscalar sgluon sigma_O = S[26] (mass
   MasssigmaO), the phenomenologically relevant one *)
If[model === "MRSSM" && MemberQ[{14, 15}, processNr],
   process = process /. S[25] -> S[26];
   fileName = StringReplace[fileName, "OO" -> "sigmaOsigmaO"]
];

If[model =!= "MSSM" && MemberQ[{17, 18, 19, 20}, processNr],
   Print["Process ", processNr, " exists only in the MSSM"]; Quit[1]
];

(* squark + gluino and gluino pairs in the MSSM: the Majorana gluino is its own
   antiparticle, u g -> suL gl, g g -> gl gl (fileName without "bar") *)
If[model === "MSSM" && MemberQ[{10, 11, 12}, processNr],
   process = process /. -F[15] -> F[15];
   fileName = StringReplace[fileName, "glbar" -> "gl"]
];

colPolAverage =
   Switch[processNr,
      1, 1/9,
      2, 1/8^2 1/2^2,
      3|5|6|8|9|10|14|16|17|18|19|20, 1/3^2,
      (* 7, 1/8^2*1/(Dminus4+2)^2, *)
      7|11|15, 1/8^2*1/2^2,
      (* the quark helicity is averaged by FormCalc *)
      12|13, 1/(3*8)*1/2,
      _, Print["Unknown color/polarization averaging factor"]; Quit[1]
   ];

finalStateSymmetry =
   Switch[processNr,
      1|2, 1/2,
      3|4|5|6|7|8|9|12|13|16|17|18|20, 1,
      (* Dirac gluinos aren't identical, Majorana gluinos are *)
      10|11, If[model === "MSSM", 1/2, 1],
      (* identical sgluons and squarks *)
      14|15|19, 1/2,
      _, Print["Unknown final state symmetry factor"]; Quit[1]
   ];

Neglect[MassFu[1]] = 0;
Neglect[MassFu[2]] = 0;
Neglect[MassFd[_]] = 0;
Neglect[g1] = 0;
Neglect[g2] = 0;
Neglect[Yu[__]] = 0;
Neglect[Yd[__]] = 0;

(* masses of the final-state particles 3 and 4 *)
massOf[f_] := Which[
   MatchQ[f, F[15, ___] | -F[15, ___]], MassGlu,
   MatchQ[f, S[25, ___]] && model === "Sgluons", MassO,
   MatchQ[f, S[25, ___]], MassphiO,
   MatchQ[f, S[26, ___]], MasssigmaO,
   True, MassSq];
{mass3, mass4} = massOf /@ List @@ process[[2]];
(* FormCalc averages over the helicities of all external fermions: sum over
   those of the outgoing gluinos *)
helSum = 2^Count[{mass3, mass4}, MassGlu];
(* U in terms of S and T, for the C++ code and the assumptions *)
uOfST = mass3^2 + mass4^2 - S - T;
uOfSTC = ToString[mass3] <> "2 + " <> ToString[mass4] <> "2 - S - T";

(* insertions *)
bornIns = InsertFields[treeTop, process];
ctIns = InsertFields[ctTop, process];
virtIns = InsertFields[virtTop, process];

(* keep O(eps) terms from everything *)
SetOptions[CalcFeynAmp, FermionChains->VA, Dimension->0, FermionOrder->None];
SetOptions[HelicityME, Dimension->0];
SetOptions[PolarizationSum, Dimension->4, GaugeTerms->True];

(* amplitudes *)
born = CalcFeynAmp[CreateFeynAmp[bornIns]];
virt = CalcFeynAmp[CreateFeynAmp[virtIns]];
counter = CalcFeynAmp[CreateFeynAmp[ctIns]];

mandelstamReplaceRule = U -> Plus@@(Power[TheMass[#], 2]& /@ process[[2]]) - S - T
momReplaceRules = {
   Pair[eta[i_Integer], k[4]] :> Pair[eta[i], k[1]] + Pair[eta[i], k[2]] - Pair[eta[i], k[3]],
   Eps[k[i1_], k[i2_], k[i3_], k[4]] :> Eps[k[i1], k[i2], k[i3], k[1]] + Eps[k[i1], k[i2], k[i3], k[2]] - Eps[k[i1], k[i2], k[i3], k[3]],
   Eps[k[i1_], k[i2_], k[i3_], k[i4_]] :> Signature[{i1, i2, i3, i4}] * Eps@@(k /@ Sort[{i1, i2, i3, i4}])
};

_Hel=0;

(* the gauge vectors of the external gluons, eta[1] -> k[2] and eta[2] -> k[1],
   and the products of the 2->2 momenta in S, T, U *)
gaugeVectorRules = {eta[1] -> k[2], eta[2] -> k[1]};
bornPairRules = {
   Pair[k[i_], k[j_]] /; i>j :> Pair[k[j], k[i]],
   Pair[k[2], k[2]]|Pair[k[1],k[1]] -> 0,
   Pair[k[1], k[3]] -> -1/2*(T - TheMass[process[[2,1]]]^2),
   Pair[k[2], k[3]] -> -1/2*(U - TheMass[process[[2,1]]]^2),
   Pair[k[1], k[2]] -> S/2,
   Pair[k[1], k[4]] -> -1/2*(U - TheMass[process[[2,2]]]^2),
   Pair[k[2], k[4]] -> -1/2*(T - TheMass[process[[2,2]]]^2)};

Print["Born..."];
colour   = ColourME[born];
helicity = HelicityME[born];
born2    = SquaredME[born];
(* needed for hard-colinear counterterm *)
born2 =
   FullSimplify[
      FullSimplify[PolarizationSum[born2[[1]] /. born2[[2]] /. helicity] /. colour //. Dispatch[SubExpr[]] //. Dispatch[Abbr[]] //. momReplaceRules /. Den[x_,y_]:>1/(x-y) /.
         MassFu[1|2]|MassFd[_] -> 0 /. gaugeVectorRules //. momReplaceRules //. bornPairRules, Assumptions-> U==Plus@@(Power[TheMass[#], 2]& /@ process[[2]]) - S - T]
   ];

Print["Un-renormalized virtuals..."];
(* the same argument order as SquaredME[born, virt]: HelicityME[virt, born] misses the
   products with Born chains that don't occur in the loop amplitude (not the case for
   the full virtual, but for subsets of diagrams) *)
colour                 = ColourME[born, virt];
helicity               = HelicityME[born, virt];
unrenormalizedVirtBorn = SquaredME[born, virt];
unrenormalizedVirtBorn = PolarizationSum[unrenormalizedVirtBorn[[1]] /. unrenormalizedVirtBorn[[2]] /. helicity] /. colour //. Dispatch[SubExpr[]] //. Dispatch[Abbr[]];

Print["CTs..."];
colour   = ColourME[born, counter];
helicity = HelicityME[born, counter];
ctBorn   = SquaredME[born, counter];
ctBorn   = PolarizationSum[ctBorn[[1]] /. ctBorn[[2]] /. helicity] /. colour //. Dispatch[SubExpr[]] //. Dispatch[Abbr[]];

renConstSubs = CalcRenConst[ctBorn] /. (RenConstList[RenConst][x__] :> x);
ctBorn = ctBorn //. renConstSubs;

total = ExpandSums[2*(unrenormalizedVirtBorn + ctBorn)];
(* renormalization constants with a summed index (e.g. the squark mass in
   t-channel squark propagators) appear with a value only after ExpandSums *)
total = ExpandSums[total //. renConstSubs];

total = total /. MassFu[1|2]|MassFd[_]|Yu[_,_]|Yd[_,_]|g1|g2 ->0 /. Den[x_,y_]:>1/(x-y) /. MDO->MassGlu //. momReplaceRules;

If[!FreeQ[total, _eta],
   WriteString["stdout", "Checking gauge invariance... "];
   (* 7 is *probably* to complicated to prove cancellation or eta terms *)
   If[MemberQ[{7, 11, 12, 13, 15}, processNr],
      total = total /. gaugeVectorRules //. momReplaceRules //. bornPairRules;
   ];
   (*
   total =
      Simplify[
         total,
         ComplexityFunction -> Count[#, _eta, {0, Infinity}] + LeafCount[#]&,
         Assumptions -> U == Plus@@(Power[TheMass[#], 2]& /@ process[[2]]) - S - T,
         TimeConstraint->Infinity
      ];
      *)

   If[!FreeQ[total, _eta],
      Print["fail"],
      Print["ok"]
   ];
];

(* after the gauge vectors are replaced: for gg -> gluino pair the eta terms
   of the UV-divergent part (Eps tensors from the chiral traces) cancel only
   then *)
WriteString["stdout", "Checking UV finitenes... "];
uvDiv =
   FullSimplify[
      UVDivergentPart[total /. Dminus4->0 /. mandelstamReplaceRule]
   ];
If[uvDiv =!= 0,
   Print["fail\n", uvDiv];
   Quit[1];,
   WriteString["stdout", "ok\n"];
];

If[!FreeQ[result, _Eps],
   Print["Trying to simplify Eps tensors..."];
   result =
      Simplify[
         result,
         ComplexityFunction -> (100*Count[#, _Eps, {0, Infinity}] + LeafCount[#])&,
         TimeConstraint->Infinity
   ];
];

(* symmetry factors *)
total = total*colPolAverage*finalStateSymmetry*helSum;

(* WRITING RESULTS TO FILES *)

Unprotect[Power];
Format[Power[x_, i_Integer], CForm] := Format["pow<" <> ToString[i] <> ">(" <> ToString@CForm[x] <> ")", OutputForm];
Format[Power[x_, i_Integer], CForm] := Format["pow<" <> ToString[i] <> ">(" <> ToString@CForm[x] <> ")", OutputForm];
squareAbbreviation = {MassGlu, MassSq, MassO, MassTop, MasssigmaO, MassphiO, mu};
(Format[Power[#, 2], CForm] := Format[ToString[#] <> "2", OutputForm])& /@ squareAbbreviation;
Format[Power[mu, -2], CForm] := Format["1/mu2", OutputForm];
Format[Power[x_ /; MemberQ[squareAbbreviation, x], i_Integer /; EvenQ[i]], CForm] := Format["pow<" <> ToString[i/2] <> ">(" <> ToString@CForm[x^2] <> ")", OutputForm];
Protect[Power];

Power[g3, n_] ^:= (alphas*4*Pi)^(n/2);
Conjugate[alphas] ^= alphas;

abbrFinalStateMasses = {TheMass[process[[2,1]]]->mass3, TheMass[process[[2,2]]]->mass4};
mandelstamReplaceRule = mandelstamReplaceRule /. abbrFinalStateMasses;
(* t-channel squarks (gluino pair production) come with sums over the generations *)
born2 = ExpandSums[born2] /. abbrFinalStateMasses /. MassSu[_]|MassSd[_]->MassSq /. MDO->MassGlu;
(*
flux = 1/(2*S);
phaseSpaceDminus4pow0 = 1/(8*S*Pi);
*)
(*phaseSpaceDminus4pow1 = Pi^(-Dminus4/2)/2^Dminus4 *1/Gamma[1 + Dminus4/2]*((T*U-TheMass[process[[2,1]]]^2*TheMass[process[[2,2]]]^2)/S)^(Dminus4/2)*)
phaseSpaceDminus4pow1 = 1;

born2=born2*phaseSpaceDminus4pow1*colPolAverage*finalStateSymmetry*helSum;
dDimBorn = FullSimplify@Series[born2, {Dminus4, 0, 2}];

total = phaseSpaceDminus4pow1*total /. abbrFinalStateMasses /. MassSu[_]|MassSd[_]->MassSq /. MassFu[3] -> MassTop /. MDO -> MassGlu;

(* Re will not simplify expressions like
   Re[1/(-MassGlu^2 + T)] unless it knows that T!=MassGlu^2 *)
totalRef =
   Refine[
      Re[total],
      Assumptions->And@@(Element[#, Reals]& /@ {S,T,U,Dminus4,MassGlu,MassSq,MassO,MassTop,FiniteGs,alphas,Divergence})&& And@@(#>0& /@ {MassSq, MassO, MasssigmaO, MassphiO, MassTop, MassGlu, mu})&&T!=MassGlu^2&&U!=MassGlu^2&&S>0&&Dminus4!=-2&&S!=MassphiO^2&&T!=MassSq^2&&U!=MassSq^2&&T*U>mass3^2*mass4^2
   ];

Print["Expanding B*V to order Dminus4^", $Dminus4MaxPower];
(* Include Dminus4 offset of 2-body phase space.
   4d phase space will be included in the integration routine *)
(* Refine leaves Re around sums of loop functions with Dminus4-dependent
   coefficients (g g -> O O): Collect can't see the loop functions inside, and
   Series of such Re[...] ran for hours. Everything but the loop functions is
   real, so distribute Re over sums and real factors. *)
realFactorQ[x_] := FreeQ[x, _A0|_B0i|_C0i|_D0i|Complex];
totalRef = totalRef //. {
   Re[x_Plus] :> (Re /@ x),
   Re[x_Times] :> With[{r = Select[x, realFactorQ]}, r*Re[x/r] /; r =!= 1],
   Re[x_?realFactorQ] :> x};

(* The loop functions don't depend on Dminus4: expand only their coefficients.
   With a gluino or a sgluon in the final state FullSimplify of the whole
   expression doesn't finish in many hours (more mass scales), so simplify
   the coefficient of each loop function here, with a time limit. The
   TimeConstraint of Simplify limits each transformation, not the call: on a
   large coefficient (u g -> suL gl in the MSSM) it ran for hours, so limit the
   wall-clock time with TimeConstrained and keep the coefficient unsimplified
   when it runs out (a dot is printed for each). Collecting the result once more
   didn't finish for u g -> suL gl in the MSSM, so it's done only here. *)
virtLoopFunction = (Re|Im)[_A0|_B0i|_C0i|_D0i] | _A0 | _B0i | _C0i | _D0i;
(* also in the MSSM: the FullSimplify of the whole virtual of u u -> suL suR
   didn't finish in more than an hour (MRSSM: minutes) *)
simplifyCoefficientsQ = model === "MSSM" || MemberQ[{mass3, mass4}, MassGlu | MassO | MasssigmaO];
simplifyCoefficient[c_] :=
   TimeConstrained[Simplify[c, Assumptions -> U == uOfST, TimeConstraint -> 5], 5,
      WriteString["stdout", "."]; c];
virtCoefficients = Table[
   Module[{t0 = AbsoluteTime[], res},
      res = Collect[totalRef, virtLoopFunction,
         If[simplifyCoefficientsQ, simplifyCoefficient, Identity][SeriesCoefficient[#, {Dminus4, 0, n}]]&];
      Print["  Dminus4^", n, ": ", Round[AbsoluteTime[] - t0], " s"];
      res],
   {n, 0, $Dminus4MaxPower}];
If[virtCoefficients[[3]] =!= 0,
   Print["INFO: There are O(Dminus4^2) terms"]
];

Print["Simplifying final expression..."];

(* WRITE BORN ME TO ORD(eps^2) *)
filePathBorn = FileNameJoin[{"src", "models", model, ToLowerCase[model] <> "_" <> fileName <> "_born_matrix.cpp"}];
Print["Writing ME to " <> filePathBorn];
WriteString[
   OpenWrite[filePathBorn, CharacterEncoding -> "UTF8"],
"double " <> model <> "::matrixTree_" <> fileName <> "(const double alphas, const double S, const double T, const int Dminus4SeriesCoeff) const {\n" <>
   If[!FreeQ[dDimBorn, MassGlu^n_ /; EvenQ[n]] || (MemberQ[{mass3, mass4}, MassGlu] && !FreeQ[dDimBorn, U]), "   const double MassGlu2 = pow<2>(MassGlu);\n", ""] <>
   If[!FreeQ[dDimBorn, MassSq^n_ /; EvenQ[n]] || (MemberQ[{mass3, mass4}, MassSq] && !FreeQ[dDimBorn, U]),  "   const double MassSq2 = pow<2>(MassSq);\n", ""] <>
   If[!FreeQ[dDimBorn, MassO^n_ /; EvenQ[n]] || (MemberQ[{mass3, mass4}, MassO] && !FreeQ[dDimBorn, U]),  "   const double MassO2 = pow<2>(MassO);\n", ""] <>
   If[!FreeQ[dDimBorn, MassTop^n_ /; EvenQ[n]],  "   const double MassTop2 = pow<2>(MassTop);\n", ""] <>
   If[!FreeQ[dDimBorn, MasssigmaO^n_ /; EvenQ[n]] || (MemberQ[{mass3, mass4}, MasssigmaO] && !FreeQ[dDimBorn, U]),  "   const double MasssigmaO2 = pow<2>(MasssigmaO);\n", ""] <>
   If[!FreeQ[dDimBorn, MassphiO^n_ /; EvenQ[n]],  "   const double MassphiO2 = pow<2>(MassphiO);\n", ""] <>
   If[!FreeQ[dDimBorn, U],  "   const double U = " <> uOfSTC <> ";\n", ""] <>
"   double res = 0.;
   if (Dminus4SeriesCoeff == 0) {
      res = " <> StringReplace[ToString[CForm[If[FreeQ[born2, Dminus4], born2, SeriesCoefficient[dDimBorn, 0]]]], {"Power"->"pow", "Log"->"log", "Pi"->"pi", "EulerGamma"->"euler"}] <> ";\n" <>
"   }
   else if (Dminus4SeriesCoeff == 1) {
      res = " <> StringReplace[ToString[CForm[If[FreeQ[born2, Dminus4], 0, SeriesCoefficient[dDimBorn, 1]]]], {"Power"->"pow", "Log"->"log", "Pi"->"pi", "EulerGamma"->"euler"}] <> ";\n" <>
"   }
   else if (Dminus4SeriesCoeff == 2) {
      res = " <> StringReplace[ToString[CForm[If[FreeQ[born2, Dminus4], 0, SeriesCoefficient[dDimBorn, 2]]]], {"Power"->"pow", "Log"->"log", "Pi"->"pi", "EulerGamma"->"euler"}] <> ";\n" <>
"   }
   if(std::isinf(res)) {
      const double beta = std::abs(1 - pow<2>(" <> ToString[mass3] <> " + " <> ToString[mass4] <> ")/S);
      if (beta < 1e-10) {
         spdlog::get(\"console\")->warn(\"Infinity in the 2->2 |ME|^2 at threshold (\[Beta] = {}). Returning 0.\", beta);
         return 0.;
      }
      else {
         spdlog::get(\"console\")->error(\"Infinity in the 2->2 |ME|^2 for \[Beta] = {}\", beta);
         return res;
      }
   }
   else {
      return res;
   }\n}\n"
];

simplifyVirt[expr_] :=
   If[simplifyCoefficientsQ,
      expr,
      FullSimplify[expr, Assumptions -> U == uOfST, TimeConstraint -> Infinity]
   ];

(* WRITE VIRT ME TO ORD(eps^2) *)
Print["Dminus4^0"];
total0 =
   simplifyVirt[virtCoefficients[[1]]];
Print["Dminus4^1"];
totalDm4 =
   simplifyVirt[virtCoefficients[[2]]];
Print["Dminus4^2"];
totalDm4Sq =
   simplifyVirt[virtCoefficients[[3]]];

filePath = FileNameJoin[{"src", "models", model, ToLowerCase[model] <> "_" <> fileName <> "_virt_matrix.cpp"}];
Print["Writing ME to " <> filePath];
WriteString[
   filePath,
"double " <> model <> "::matrixVirt_" <> fileName <> "(const double alphas, const double S, const double T,
   const double FiniteGs, const int Dminus4SeriesCoeff, const int lambda, const double mu) const {\n" <>
   If[!FreeQ[total, MassGlu^2] || MemberQ[{mass3, mass4}, MassGlu], "   const double MassGlu2 = pow<2>(MassGlu);\n", ""] <>
   If[!FreeQ[total, MassSq^2] || MemberQ[{mass3, mass4}, MassSq],  "   const double MassSq2 = pow<2>(MassSq);\n", ""] <>
   If[!FreeQ[total, MassTop^2],  "   const double MassTop2 = pow<2>(MassTop);\n", ""] <>
   If[!FreeQ[total, MasssigmaO^2] || MemberQ[{mass3, mass4}, MasssigmaO],  "   const double MasssigmaO2 = pow<2>(MasssigmaO);\n", ""] <>
   If[!FreeQ[total, MassphiO^2],  "   const double MassphiO2 = pow<2>(MassphiO);\n", ""] <>
   If[!FreeQ[total, MassO^2] || MemberQ[{mass3, mass4}, MassO],  "   const double MassO2 = pow<2>(MassO);\n", ""] <>
"   const double mu2 = pow<2>(mu);
   const double U = " <> uOfSTC <> ";
   setmudim(mu2);
   setlambda(lambda);\n" <>
   If[!FreeQ[total0, Divergence] || !FreeQ[totalDm4, Divergence], "   const double Divergence = 1 ? lambda == -1 : 0;\n", ""] <>
"   if (Dminus4SeriesCoeff == 0) {
      return " <> StringReplace[ToString[CForm[total0 /. Pi->pi]], {"Power"->"pow", "Log"->"log", "EulerGamma"->"euler"}] <> ";\n" <>
"   }
   else if (Dminus4SeriesCoeff == 1) {
      return " <> StringReplace[ToString[CForm[totalDm4 /. Pi->pi]], {"Power"->"pow", "Log"->"log", "EulerGamma"->"euler"}] <> ";\n" <>
"   }
   else if (Dminus4SeriesCoeff == 2) {
      return " <> StringReplace[ToString[CForm[totalDm4Sq /. Pi->pi]], {"Power"->"pow", "Log"->"log", "EulerGamma"->"euler"}] <> ";\n" <>
"   }
   throw std::invalid_argument(\"matrixVirt_" <> fileName <> ": Dminus4SeriesCoeff must be 0, 1 or 2\");\n}\n"
];

(* VALIDATION *)

Install[FileNameJoin[{$HomeDirectory, "HEP-software/LoopTools-2.16/bin/LoopTools"}]];

numerics = {
  MassSu[_] -> 1500, MassSd[_] -> 1500, MassSq -> 1500,
  MassGlu -> 1000, MDO -> 1000,
  S -> 6000^2, T -> -22208172,
  mu->1500,
  MassTop->172,
  MassO->1000,
  MasssigmaO->5000,
  MassphiO->Sqrt[5000^2 + 4*1000^2]
};
(* sgluon pair: light enough for S = 6000^2 *)
If[MemberQ[{mass3, mass4}, MasssigmaO],
   numerics = numerics /. {(MasssigmaO -> _) -> (MasssigmaO -> 1000), (MassphiO -> _) -> (MassphiO -> Sqrt[1000^2 + 4*1000^2])}
];

Block[{U = uOfST},
normalization = born2*alphas/(2*Pi) /. numerics /. FiniteGs|Dminus4->0;

SetMudim[1500^2];
SetUVDiv[1];
SetLambda[-2];
Print["tree: ", N[born2 /. FiniteGs|Dminus4->0 /. numerics] /. alphas->0.1184];
dpole = Simplify[total0/normalization /. numerics /. Divergence|FiniteGs->0];
Print["double pole: ", dpole];
dtospole = totalDm4*(-2)/normalization /. numerics /. FiniteGs|Divergence->0;

SetLambda[-1];
spole = Expand[(total0/normalization /. numerics /. FiniteGs->0 /. Divergence->1) + dtospole];
Print["single pole: ", spole];
stofinite = Expand[totalDm4/normalization /. numerics /. FiniteGs -> 0 /. Divergence->1]*(-2);

SetLambda[0];
finite = Expand[(total0/normalization /. numerics /. FiniteGs -> 1 /. Divergence->0) + dpole*Pi^2/6*0 + stofinite];
Print["finite: ", finite];
];
