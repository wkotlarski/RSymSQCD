(* ----------------------------------------------------------------------------- *) 
(* Sgluon simplified model: SM QCD + a real colour-octet scalar O = S[25] *)
(* derived from MRSSMEWSB_myRenConst.mod, created by SARAH version4.5.8  *) 
(* SARAH References: arXiv:0806.0538, 0909.2863, 1002.0840, 1207.0906, 1309.7223 *) 
(* (c) Florian Staub, 2013  *) 
(* ----------------------------------------------------------------------------- *) 
(* File created at 18:25 on 2.12.2015  *) 
(* ---------------------------------------------------------------------- *) 
 
 
IndexRange[  Index[Colour]  ] =NoUnfold[Range[3]]; 
IndexStyle[  Index[Colour, i_Integer ] ] := Greek[i];  
IndexRange[  Index[I3Gen]  ] =Range[3]; 
IndexStyle[  Index[I3Gen, i_Integer ] ] := Alph[ 8+i];  
IndexRange[  Index[Gluon]  ] =NoUnfold[Range[8]]; 
IndexStyle[  Index[Gluon, i_Integer ] ] := Alph[ 8+i];  

 
 
(* Definitions for trigonometric functions  
Sin[ThetaW]: STW
Sin[2*ThetaW]: S2TW
Cos[ThetaW]: CTW
Cos[2*ThetaW]: C2TW
*) 
 
Conjugate[STW] ^= STW
Conjugate[S2TW] ^= S2TW
Conjugate[CTW] ^= CTW
Conjugate[C2TW] ^= C2TW
 
 
Lam[a_,b_,c_]:=2*SUNT[a,b,c]; 
fSU3[a_,b_,c_]:=SUNF[a,b,c]; 
LambdaProd[a_,b_][c_,d_]:=4*SUNT[a,b,c,d]; 
 
 
M$ClassesDescription= {
S[25] == {SelfConjugate -> True,
Indices -> {Index[Gluon]},
Mass -> MassO,
PropagatorLabel->ComposedChar["O"],
PropagatorType -> ScalarDash,
PropagatorArrow -> None},

F[4] == {SelfConjugate -> False,
Indices -> {Index[I3Gen], Index[Colour]},
Mass -> MassFd,
PropagatorLabel->ComposedChar["d",Index[I3Gen]],
PropagatorType -> Straight,
PropagatorArrow -> Forward},

F[3] == {SelfConjugate -> False,
Indices -> {Index[I3Gen], Index[Colour]},
Mass -> MassFu,
PropagatorLabel->ComposedChar["u",Index[I3Gen]],
PropagatorType -> Straight,
PropagatorArrow -> Forward},

V[5] == {SelfConjugate -> True,
Indices -> {Index[Gluon]},
Mass -> 0,
PropagatorLabel->ComposedChar["g"],
PropagatorType -> Sine,
PropagatorArrow -> None},

U[5] == {SelfConjugate -> False,
Indices -> {Index[Gluon]},
Mass -> 0,
PropagatorLabel->ComposedChar["\\eta",Index[Gluon],"G"],
PropagatorType -> GhostDash,
PropagatorArrow -> Forward}
}

MassO[gen_, y_] = MassO
MassFd[gen_, y_] = MassFd[gen]
MassFu[gen_, y_] = MassFu[gen]
MassO[_] := MassO

GaugeXi[S[25,___]] = 1
GaugeXi[V[5,___]] = GaugeXi[G]

M$CouplingMatrices= {

C[V[5, {ct1}], V[5, {ct2}], V[5, {ct3}], V[5, {ct4}]] == 
  {{(-I)*g3^2*(SUNF[ct1, ct3, ct2, ct4] - SUNF[ct1, ct4, ct3, ct2]), 
    (-2*I)*(dZGG1 + dZgs1)*g3^2*(SUNF[ct1, ct3, ct2, ct4] - 
      SUNF[ct1, ct4, ct3, ct2])}, 
   {(-I)*g3^2*(SUNF[ct1, ct2, ct3, ct4] + SUNF[ct1, ct4, ct3, ct2]), 
    (-2*I)*(dZGG1 + dZgs1)*g3^2*(SUNF[ct1, ct2, ct3, ct4] + 
      SUNF[ct1, ct4, ct3, ct2])}, 
   {I*g3^2*(SUNF[ct1, ct2, ct3, ct4] + SUNF[ct1, ct3, ct2, ct4]), 
    (2*I)*(dZGG1 + dZgs1)*g3^2*(SUNF[ct1, ct2, ct3, ct4] + 
      SUNF[ct1, ct3, ct2, ct4])}},

C[V[5, {ct1}], V[5, {ct2}], V[5, {ct3}]] == 
  {{g3*SUNF[ct1, ct2, ct3], ((3*dZGG1 + 2*dZgs1)*g3*SUNF[ct1, ct2, ct3])/2}},

C[S[25, {ct1}], S[25, {ct2}], V[5, {ct3}], V[5, {ct4}]] == {{
I*g3^2*(SUNF[ct1, ct3, ct2, ct4] + SUNF[ct1, ct4, ct2, ct3])
,
I*(dZO1+dZGG1 +2*dZgs1)*g3^2*(SUNF[ct1, ct3, ct2, ct4] + SUNF[ct1, ct4, ct2, ct3])
}},

C[-F[4, {gt1, ct1}], F[4, {gt2, ct2}], V[5, {ct3}]] == {{(-I/2)*g3*IndexDelta[gt1, gt2]*Lam[ct3, ct1, ct2],(-I/2)*(dZFd1[gt1]/2+dZFd1[gt2]/2+dZGG1/2+dZgs1)*g3*IndexDelta[gt1, gt2]*Lam[ct3, ct1, ct2]}, 
{(-I/2)*g3*IndexDelta[gt1, gt2]*Lam[ct3, ct1, ct2],(-I/2)*(dZFd1[gt1]/2+dZFd1[gt2]/2+dZGG1/2+dZgs1)*g3*IndexDelta[gt1, gt2]*Lam[ct3, ct1, ct2]}},

C[-F[3, {gt1, ct1}], F[3, {gt2, ct2}], V[5, {ct3}]] == {{(-I/2)*g3*IndexDelta[gt1, gt2]*Lam[ct3, ct1, ct2],(-I/2)*(dZFu1[gt1]/2+dZFu1[gt2]/2+dZGG1/2+dZgs1)*g3*IndexDelta[gt1, gt2]*Lam[ct3, ct1, ct2]}, 
{(-I/2)*g3*IndexDelta[gt1, gt2]*Lam[ct3, ct1, ct2],(-I/2)*(dZFu1[gt1]/2+dZFu1[gt2]/2+dZGG1/2+dZgs1)*g3*IndexDelta[gt1, gt2]*Lam[ct3, ct1, ct2]}},

C[S[25, {ct1}], S[25, {ct2}], V[5, {ct3}]] == {{g3*fSU3[ct1, ct2, ct3],(dZgs1+dZGG1/2+dZO1)*g3*fSU3[ct1, ct2, ct3]}},

C[-U[5, {ct1}], U[5, {ct2}], V[5, {ct3}]] == g3*fSU3[ct1, ct2, ct3] * {{1, dZgs1 + dZGG1/2}, {0, 0}},

C[-F[3, {gt1, ct1}], F[3, {gt2, ct2}]] == {
{0, -(1/2) I (dZFu1[gt1] + dZFu1[gt2]) IndexDelta[ct1,ct2] IndexDelta[gt1,gt2]}, 
{0, 1/2 I (dZFu1[gt1] + dZFu1[gt2]) IndexDelta[ct1, ct2] IndexDelta[gt1,gt2]}, {0, 0}, {0, 0}},

C[-F[4, {gt1, ct1}], F[4, {gt2, ct2}]] == {
{0, -(1/2) I (dZFd1[gt1] + dZFd1[gt2]) IndexDelta[ct1,ct2] IndexDelta[gt1,gt2]}, 
{0, 1/2 I (dZFd1[gt1] + dZFd1[gt2]) IndexDelta[ct1, ct2] IndexDelta[gt1,gt2]}, {0, 0}, {0, 0}},

C[S[25, {ct1}], S[25,{ct2}]] == 
  {{0, (-I)*(dZO1)*
     IndexDelta[ct1, ct2]}, 
   {0, (-I/2)*IndexDelta[ct1, ct2]*
     (2*dMO21 + dZO1*
       TheMass[S[25, {ct1}]]^2 + dZO1*
       TheMass[S[25, {ct2}]]^2)}},

C[V[5, {ct1}], V[5, {ct2}]] == 
  {{0, I*dZGG1*IndexDelta[ct1, ct2]}, {0, 0}, 
   {0, (-I)*dZGG1*IndexDelta[ct1, ct2]}}
}

Conjugate[g3] ^= g3;
Conjugate[MassO] ^= MassO;
Conjugate[MassFu[i_]] ^= MassFu[i];
Conjugate[MassFd[i_]] ^= MassFd[i];

(* ------------------------ Renormalization constants ---------------------- *)
(* on-shell quark, gluon and sgluon fields, on-shell sgluon mass; the heavy
   particles (top quark, sgluon) are decoupled from the running of g_s as in
   MRSSMEWSB_myRenConst.mod *)

Clear[RenConst]

RenConst[dZFu1[gen_]] := FieldRC[F[3,{gen}]][[1]];
RenConst[dZFd1[gen_]] := FieldRC[F[4,{gen}]][[1]];
RenConst[dZO1] := FieldRC[S[25]];
RenConst[dMO21] := MassRC[S[25]];
RenConst[dZGG1] := FieldRC[V[5]];
(* the UV pole is the MSbar one of the full theory, -b0/2 with b0 = 11 - 2/3*6 - 1/2
   (6 quarks, one real adjoint scalar); it is absent in the MRSSM, where b0 = 0 *)
RenConst[dZgs1] := - g3*g3/(16*Pi*Pi)*(13/4*Divergence
                     + FiniteGs*(1/3*Log[(MassFu[3]/mu)^2] + 1/4*Log[(MassO/mu)^2]))
