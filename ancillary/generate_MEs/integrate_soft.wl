expr = Get[$ScriptCommandLine[[2]]];
(* masses of the final-state particles 3 and 4, from the file name: gluino
   pairs (glglbar), squark + gluino (gl), squark pairs *)
{mass3, mass4} = Which[
   StringContainsQ[$ScriptCommandLine[[2]], "_glgl"], {MassGlu, MassGlu},
   StringContainsQ[$ScriptCommandLine[[2]], "_OO"], {MassO, MassO},
   StringContainsQ[$ScriptCommandLine[[2]], "_sigmaOsigmaO"], {MasssigmaO, MasssigmaO},
   StringContainsQ[Last@StringSplit[$ScriptCommandLine[[2]], "/"], "gl"], {MassSq, MassGlu},
   True, {MassSq, MassSq}];
equalMasses = mass3 === mass4;

(* energies and velocities of particles 3 and 4 in the partonic CMS, with beta =
   lambda^(1/2)(S, mass3^2, mass4^2)/S; for equal masses E3 = E4 = Sqrt[S]/2 and
   beta3 = beta4 = beta *)
E3 = (S + mass3^2 - mass4^2)/(2 Sqrt[S]);
E4 = (S + mass4^2 - mass3^2)/(2 Sqrt[S]);
beta3 = beta S/(S + mass3^2 - mass4^2);
beta4 = beta S/(S + mass4^2 - mass3^2);
logBeta[b_] := Log[(1 + b)/(1 - b)];

findPower[expr_]:=Module[{nom, denom, x},
   {nom, denom} = NumeratorDenominator[expr] /. -S35p - T15 - T25 -> -x /. S35p + T15 + T25 -> x /. S35p -> x /. T15 -> x /. T25 ->x;
   If[FreeQ[#, x], 0, (List@@Series[#, {x,0,0}])[[-3]]]& /@ {nom, denom}
];

expr = If[findPower[#][[1]] == 0 && findPower[#][[2]]==2, #, 0]& /@ expr;

$Assumptions = eps<0 && beta>=0 && beta<=1 && dS>0 && th>=0 && th<=Pi && S>0 && mu2>0;
processNr = 7;
(* DoubleEnergyIntegral has 1/eps pole,
   SingleEnergyIntegral does not *)
DoubleEnergyIntegral =
   1/Pi*(4/S)^-eps*Integrate[
      E5^(1-2*eps)/E5^2,
      {E5, 0, dS Sqrt[S]/2}
   ];

I11n = Pi/(
   a (A + B)) (-(1/eps) +
     Log[(A + B)^2/(
      A^2 - B^2 -
       CCC^2)] - eps (Log[(A - Sqrt[B^2 + CCC^2])/(A + B)]^2 -
        1/2 Log[(A + Sqrt[B^2 + CCC^2])/(A - Sqrt[B^2 + CCC^2])]^2 +
        2 PolyLog[
          2, -((B + Sqrt[B^2 + CCC^2])/(A - Sqrt[B^2 + CCC^2]))] -
        2 PolyLog[2, (B - Sqrt[B^2 + CCC^2])/(A + B)]));

flux = 1/(2*S);
bornPS = 2^(2*eps)/(16*Pi) * ((4*Pi)/S)^eps * beta^(1-2*eps) * Sin[th]^(1-2*eps)/Gamma[1 - eps];
threeBody = ((4*Pi*mu2)/S)^eps*Gamma[1 - eps]/Gamma[1 - 2 eps];

prefactor = (
    (flux * bornPS * threeBody /. eps->0)*0+
     (* flux*(beta/(16*Pi)*Sin[th])* *) (mu2/S)^eps *
        1/(2*(2*Pi)^2) *
        (* final state symmetry factor *)
        Switch[processNr, 1, 1/2, 2, 1/2, 3, 1, 4, 1, 5, 1, 6, 1, 7, 1]
)

(* angular integrals. Each depends on the energies and velocities of the massive
   particles it contains only; the equal-mass expressions (the references below)
   are generalised accordingly. The O(eps) angular integrals all come with the
   same normalisation, (1/2) Int log(1 - c^2) f(c) dc - log(2) Int f(c) dc
   (checked numerically for the entries of Eqs. 3.14 and 3.15), which gives the
   massive-massive integral for different velocities. *)
softMassive[m_, b_] := 1/(2*m^2) (-1/(2*eps) + Log[dS] - 1/(2*b)*logBeta[b]);
softG[b_] := -PolyLog[2, (2*b)/(1+b)] - 1/4*logBeta[b]^2;
(* 1/((p3.p5)(p4.p5)) *)
softMassiveMassive = 1/(4*E3*E4*(beta3 + beta4))*(
   (-1/(2 eps) + Log[dS])*(logBeta[beta3] + logBeta[beta4]) + softG[beta3] + softG[beta4]);
replaceAngularIntegrals = {
   (* this substitutions don't have in general beta->1 limit *)
   (* Eq. 3.14 *)
   (-S35p - T15 - T25)^-2|(S35p + T15 + T25)^-2 -> softMassive[mass4, beta4],
   S35p^-2 -> softMassive[mass3, beta3],
   (* Eq. 3.15 *)
   (-S35p - T15 - T25)^-1 S35p^-1 -> softMassiveMassive,
   (S35p + T15 + T25)^-1 S35p^-1 -> -softMassiveMassive,
   (* Eq. 3.76 *)
   T15^-1 T25^-1 ->
      1/(2*S)*(1/eps^2 - 2/eps*Log[dS] + 2*Log[dS]^2),

   (* my own derivations *)
   (* massless-massive: 2 p_i.p5 = 2 E5 E_i (1 - beta_i cos), so 1/S -> 1/(2 Sqrt[S] E_i) *)
   S35p^-1 T15^-1 ->
      DoubleEnergyIntegral/(-2 Sqrt[S] E3)*I11n /. a -> 1 /. A -> 1 /. B -> -Cos[th] beta3 /. CCC -> -Sin[th] beta3,
   (-S35p - T15 - T25)^-1 T15^-1 -> DoubleEnergyIntegral/(-2 Sqrt[S] E4)*I11n /. a -> 1 /. A -> 1 /. B -> Cos[th] beta4 /. CCC -> Sin[th] beta4,
   (S35p + T15 + T25)^-1 T15^-1 -> -DoubleEnergyIntegral/(-2 Sqrt[S] E4)*I11n /. a -> 1 /. A -> 1 /. B -> Cos[th] beta4 /. CCC -> Sin[th] beta4,
   (* is there really a t/
      u symmetry and does it work like I do it below? *)

   S35p^-1 T25^-1 ->
      DoubleEnergyIntegral/(-2 Sqrt[S] E3)*I11n /. a -> 1 /. A -> 1 /. B ->  Cos[th] beta3 /. CCC ->  Sin[th] beta3,
   (-S35p - T15 - T25)^-1 T25^-1 ->
      DoubleEnergyIntegral/(-2 Sqrt[S] E4)*I11n /. a -> 1 /. A -> 1 /. B -> -Cos[th] beta4 /. CCC -> -Sin[th] beta4,
   T25^-1 * (S35p + T15 + T25)^-1  ->
      -DoubleEnergyIntegral/(-2 Sqrt[S] E4)*I11n /. a -> 1 /. A -> 1 /. B -> -Cos[th] beta4 /. CCC -> -Sin[th] beta4,

   (* this integrals are only needed for gg initial state *)
   T15^-2 ->
        -DoubleEnergyIntegral/S * Pi * (1 - eps)*0,
   T25^-2 ->
        -DoubleEnergyIntegral/S * Pi * (1 - eps)*0
};

expr = expr /. replaceAngularIntegrals;
(* every soft denominator, i.e. one that vanishes for k5 -> 0, must have been replaced by its
   integral; others, such as S + T15 + T25 in the output of generate_soft.wl, are regular *)
With[{softDen = Union[Cases[expr, Power[x_, n_?Negative] /;
         !FreeQ[x, T15|T25|S35p] && PossibleZeroQ[x /. T15|T25|S35p -> 0] :> x^n, {0, Infinity}]]},
   If[softDen =!= {},
      Print["Error: soft denominators without an angular integral: ", InputForm[softDen]];
      Quit[1]
   ]
];
expr = expr /. T15|T25|S35p->0;

expr = expr /.
   U -> mass3^2 + mass4^2 - S - T /.
   T -> -(S/2) (1 + mass3^2/S - mass4^2/S - beta*Cos[th]) + mass3^2;
(* for equal masses beta = Sqrt[1 - 4 m^2/S]: eliminate the mass *)
If[equalMasses, expr = expr /. mass3 -> Sqrt[S - b^2*S]/2];

(* O(eps^0) term *)
resAllOrd = Series[prefactor*expr /. Dminus4 -> -2*eps, {eps, 0, 0}];

replace = {Pi->pi, Sqrt[x_]->sqrt[x], ArcTanh[x_]:>atanh[x], Log[x_]:>log[x]};

Needs["Developer`"];
resAllOrd = PolyLogSimplify[resAllOrd];
(* FullSimplify can run for hours and use > 20 GB on larger expressions (gluino pairs, or
   the soft limit of squark pairs), so give it 10 minutes and otherwise simplify the
   coefficients of the logarithms and dilogarithms of each order in eps separately *)
simplifyCoefficients[e_] := Collect[e, _Log | _PolyLog, Simplify[#, TimeConstraint -> 10]&];
resAllOrd = TimeConstrained[FullSimplify[resAllOrd], 600,
   Print["FullSimplify took more than 10 minutes, simplifying the coefficients of the logarithms instead"];
   If[Head[resAllOrd] === SeriesData,
      ReplacePart[resAllOrd, 3 -> (simplifyCoefficients /@ resAllOrd[[3]])],
      simplifyCoefficients[resAllOrd]]];

Unprotect[Power];
Format[Power[x_, i_Integer], CForm] := Format["pow<" <> ToString[i] <> ">(" <> ToString@CForm[x] <> ")", OutputForm];
Format[Power[x_, i_Integer], CForm] := Format["pow<" <> ToString[i] <> ">(" <> ToString@CForm[x] <> ")", OutputForm];
squareAbbreviation = {MassGlu, MassSq, MassO, MassTop, MasssigmaO, MassphiO, mu};
(Format[Power[#, 2], CForm] := Format[ToString[#] <> "2", OutputForm])& /@ squareAbbreviation;
Format[Power[x_ /; MemberQ[squareAbbreviation, x], i_Integer /; EvenQ[i]], CForm] := Format["pow<" <> ToString[i/2] <> ">(" <> ToString@CForm[x^2] <> ")", OutputForm];
Protect[Power];

(* the model from the directory of the input, soft_mes/<model>/ *)
model = FileNameTake[DirectoryName[$ScriptCommandLine[[2]]]] /.
   {"mssm" -> "MSSM", "mrssm" -> "MRSSM", "sgluons" -> "Sgluons"};
If[!MemberQ[{"MSSM", "MRSSM", "Sgluons"}, model], Print["Unknown model ", model]; Quit[1]];
tempName=Last@StringSplit[$ScriptCommandLine[[2]], "/"];
tempName=StringSplit[tempName, "_"];
fileName=tempName[[1]] <> "_" <> tempName[[2]];

(* write final expression to a file *)
For[i=-2, i<=0, i++,
   suffix=Switch[i, -2, "dp", -1, "sp", 0, "finite"];
   resOrd = SeriesCoefficient[resAllOrd, i];
WriteString[
   FileNameJoin[{"src", "models", model, ToLowerCase[model] <> "_" <> fileName <> "_soft_" <> suffix <> ".cpp"}],
"double " <> model <> "::matrixSoft_" <> fileName <> "_" <> suffix <> "(const double alphas, const double S, const double th" <> If[i==-2, "", ", const double dS, const double mu"] <> ") const {\n" <>
   If[!FreeQ[resOrd, beta],
      If[equalMasses,
         "   const double b = std::sqrt(1. - 4.*pow<2>(" <> ToString[mass3] <> ")/S);\n",
         "   const double b = std::sqrt(pow<2>(S - pow<2>(" <> ToString[mass3] <> ") - pow<2>(" <> ToString[mass4] <> ")) - 4.*pow<2>(" <> ToString[mass3] <> "*" <> ToString[mass4] <> "))/S;\n"],
      ""] <>
   If[!FreeQ[resOrd, Log[dS]], "   const double lndS = std::log(dS);\n", ""] <>
   If[!FreeQ[resOrd, Cos[th]], "   const double cth = std::cos(th);\n" , ""] <>
   If[!FreeQ[resOrd, Sin[th]], "   const double sth = std::sin(th);\n" , ""] <>
   If[!FreeQ[resOrd, MassGlu^n_ /; EvenQ[n]], "   const double MassGlu2 = pow<2>(MassGlu);\n", ""] <>
   If[!FreeQ[resOrd, MassTop^2],  "   const double MassTop2 = pow<2>(MassTop);\n", ""] <>
   If[!FreeQ[resOrd, MasssigmaO^2],  "   const double MasssigmaO2 = pow<2>(MasssigmaO);\n", ""] <>
   If[!FreeQ[resOrd, mu2],  "   const double mu2 = pow<2>(mu);\n", ""] <>
   If[!FreeQ[resOrd, alphas3],  "   const double alphas3 = pow<3>(alphas);\n", ""] <>
   If[!FreeQ[resOrd, MassSq^n_ /; EvenQ[n]],  "   const double MassSq2 = pow<2>(MassSq);\n", ""] <>
   If[!FreeQ[resOrd, MassO^n_ /; EvenQ[n]],  "   const double MassO2 = pow<2>(MassO);\n", ""] <>
   If[!FreeQ[resOrd, MasssigmaO^n_ /; EvenQ[n]],  "   const double MasssigmaO2 = pow<2>(MasssigmaO);\n", ""] <>
"   const double res = " <>
   StringReplace[
      ToString@CForm[
            SeriesCoefficient[resAllOrd, i] /.
               Log[dS] -> lndS /.
               PolyLog[2, x_] :> Li2[x] /.
               Cos[th] -> cth /. Sin[th] -> sth /. Sin -> sin /.
               beta->b /. Cos->cos //. replace
      ],
      {"Li2" -> "polylogarithm::Li2", "EulerGamma" -> "euler"}
   ] <> ";\n" <>
"   return pow<3>(alphas*pi)*res;\n}"
]
];
