<<FeynArts`
<<FormCalc`

If[Length[$ScriptCommandLine] =!= 4,
   Print["Need exactly 3 arguments. Got ", $ScriptCommandLine];
   Quit[1]
];

model = $ScriptCommandLine[[2]];
processNr = ToExpression[$ScriptCommandLine[[3]]];
(* NoDR: all diagrams
   DR:   diagram removal, without the diagrams with an s-channel gluino
   DS:   diagram subtraction, writes two kinds of functions (see below) *)
scheme = $ScriptCommandLine[[4]];
If[!MemberQ[{"NoDR", "DR", "DS"}, scheme],
   Print["The 3rd argument must be NoDR, DR or DS"]; Quit[1]
];
diagRemoval = scheme === "DR";
diagSubtraction = scheme === "DS";

Switch[model,
   (* exclude W, Z, gamma *)
   "MSSM"|"MRSSM", SetOptions[InsertFields, Model -> model <> "EWSB_myRenConst", InsertionLevel -> {Particles}, ExcludeParticles -> {V[n_ /; n != 5]}],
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
   17,
      process = {V[5], F[3, {1}]} -> {F[15], -F[15], F[3, {1}]};
      procName = "gu_glglbaru";,
   18,
      process = {V[5], -F[3, {1}]} -> {F[15], -F[15], -F[3, {1}]};
      procName = "gubar_glglbarubar";,
   _, Print["Unknown process ", processNr]; Quit[1]
];

(* the particle whose propagator can go on shell in the real emission (DR and
   DS): the gluino in squark production, the squarks in gluino production *)
gluinoPair = MatchQ[process[[2, 1]], F[15, ___]];
{resonantField, resMass, resWidth} =
   If[gluinoPair, {S[13], MassSq, WidthSq}, {F[15], MassGlu, WidthGlu}];
finalMass = If[gluinoPair, MassGlu, MassSq];

(* For gg->gluino gluino* g, FormCalc's TermCollect (pulling common factors
   out of the sums read back from FORM) cycles in its //. and hits the
   iteration limit, after which the generation doesn't finish in hours.
   TermCollect only rearranges the expression, so switch it off. *)
If[gluinoPair,
   Unprotect[TermCollect];
   ClearAll[TermCollect];
   TermCollect[x_, ___] := x
];

top = CreateTopologies[0, 2 -> 3];
ins = InsertFields[top, process];
(* diagram removal *)
If[diagRemoval,
   ins = DiagramSelect[ins, (Not[SChannelQ[resonantField][##]] && Not[SChannelQ[-resonantField][##]])&];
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

momReplaceRules = {
   Pair[k[i_Integer], k[j_Integer]] /; j<i :> Pair[k[j], k[i]],
   Pair[k[i_Integer], k[4]] /; i<4 :> Pair[k[i], k[1]] + Pair[k[i], k[2]] - Pair[k[i], k[3]] - Pair[k[i], k[5]],
   Pair[k[4], k[5]] -> Pair[k[1], k[5]] + Pair[k[2], k[5]] - Pair[k[3], k[5]] - Pair[k[5], k[5]],
   Eps[k[i1_], k[i2_], k[i3_], k[4]] :> Eps[k[i1], k[i2], k[i3], k[1]] + Eps[k[i1], k[i2], k[i3], k[2]] - Eps[k[i1], k[i2], k[i3], k[3]] - Eps[k[i1], k[i2], k[i3], k[5]],
   Eps[k[i1_], k[i2_], k[4], k[5]] :> Eps[k[i1], k[i2], k[1], k[5]] + Eps[k[i1], k[i2], k[2], k[5]] - Eps[k[i1], k[i2], k[3], k[5]],
   Eps[k[i1_], k[i2_], k[i3_], k[i4_]] /; !OrderedQ[{i1,i2,i3,i4}] || !DuplicateFreeQ[{i1,i2,i3,i4}] :> Signature[{i1, i2, i3, i4}] * Eps@@(k /@ Sort[{i1, i2, i3, i4}]),
   Pair[k[i_Integer], k[i_Integer]] :> mOfLeg[i]^2
};
If[diagRemoval,
   result = result /. eta[1] -> k[2]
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
   Module[{uRule, sOf, sameQ, dens, vars, coefs, allowed, replacement},
      If[gluinoPair, result = result /. MassSu[_]|MassSd[_] -> MassSq];
      uRule = U -> mOfLeg[4]^2 + 2*mOfLeg[3]^2 - S - T - S35 - T15 - T25;
      sOf[i_, j_] := ((mOfLeg[i]^2 + mOfLeg[j]^2 + 2 Pair[k[i], k[j]] //. momReplaceRules) /. toMandelstam) /. MassFu[n_ /; n<3]|MassFd[_] -> 0;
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
      9|10|11|12|13|14|17|18, 1/8*1/3,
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
      9|10|11|12|13|14|17|18, 1/2,
      15, 1,
      16, 1/2^2,
      _, Print["Unknown color average"]; Quit[1]
   ];
helSum =
   Switch[processNr,
      1|2|3|4|5|6|7, 1,
      9|10|11|12|13|14, 2,
      (* outgoing gluinos (and quark) *)
      15|16, 4,
      17|18, 8,
      _, Print["Unknown helicity sum"]; Quit[1]
   ];

result = result*colAverage*helSum*polAverage;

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
result = If[gluinoPair, termwiseApart[result], MultivariateApart[result]];
If[diagSubtraction,
   subtractionTerms = MultivariateApart[#*colAverage*helSum*polAverage /. MassSu[_]|MassSd[_]->MassSq]& /@ subtractionTerms
];

Unprotect[Power];
Format[Power[x_, i_Integer], CForm] := Format["pow<" <> ToString[i] <> ">(" <> ToString@CForm[x] <> ")", OutputForm];
Format[Power[x_, i_Integer], CForm] := Format["pow<" <> ToString[i] <> ">(" <> ToString@CForm[x] <> ")", OutputForm];
squareAbbreviation = {MassGlu, MassSq, MassTop, MasssigmaO, MassphiO, mu};
(Format[Power[#, 2], CForm] := Format[ToString[#] <> "2", OutputForm])& /@ squareAbbreviation;
Format[Power[x_ /; MemberQ[squareAbbreviation, x], i_Integer /; EvenQ[i]], CForm] := Format["pow<" <> ToString[i/2] <> ">(" <> ToString@CForm[x^2] <> ")", OutputForm];
Protect[Power];

suffix = Switch[scheme, "DR", "-DR", "DS", "-DS", _, ""];
filePath = FileNameJoin[{"src", "models", model, ToLowerCase[model] <> "_" <> procName <> "_hard" <> suffix <> ".cpp"}];
Print["Writing to " <> filePath];

(* the momenta are in the partonic centre-of-mass frame, with the incoming
   partons along the z axis *)
preamble[expr_] :=
"   const double k12 = p[0][0]*p[1][0]-p[0][3]*p[1][3];
   const double k13 = p[0][0]*p[2][0]-p[0][3]*p[2][3];
   const double k35 = p[2][0]*p[4][0]-p[2][1]*p[4][1]-p[2][2]*p[4][2]-p[2][3]*p[4][3];
   const double T15 = -2*(p[0][0]*p[4][0]-p[0][3]*p[4][3]);
   const double T25 = -2*(p[1][0]*p[4][0]-p[1][3]*p[4][3]);
   const double S   = 2*k12;
   const double T   = pow<2>(" <> ToString[finalMass] <> ") - 2*k13;
   const double S35 = pow<2>(" <> ToString[finalMass] <> ") + 2*k35;\n" <>
   If[!FreeQ[expr, MassGlu^2], "   const double MassGlu2 = pow<2>(MassGlu);\n", ""] <>
   If[!FreeQ[expr, MassSq^2],  "   const double MassSq2 = pow<2>(MassSq);\n", ""];

(* Breit-Wigner factors of the DS functions, see above *)
widthPreamble[expr_] := StringJoin[
   If[!FreeQ[expr, BW45 | ReP45 | X3545],
"   const double k45 = p[3][0]*p[4][0]-p[3][1]*p[4][1]-p[3][2]*p[4][2]-p[3][3]*p[4][3];
   const double D45 = pow<2>(" <> ToString[finalMass] <> ") + 2*k45 - pow<2>(" <> ToString[resMass] <> ");\n", ""],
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

baseName = "matrixHard_" <> procName <> Switch[scheme, "DR", "_DR", "DS", "_DS", _, ""];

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
