#include "models/MSSM_channels.hpp"

#include <array>
#include <stdexcept>
#include <vector>

// The matrix elements are those of u, d and their squarks; quarks are massless
// and squarks degenerate, so they serve all flavours. Flavour weights {i, j, w}:
// the luminosity f_i f_j times w, which counts the chiralities, the two beam
// orderings where the entry stands for both, and the flavours with the same
// matrix element. Charge-conjugate channels with quarks in the initial state get
// their own entries (antiquark PDFs) with the same matrix element; gq and gqbar
// have the same integrated matrix element by CP (the final-state squarks swap,
// which the phase-space integral doesn't see for equal masses).

namespace {

using Flav = std::vector<std::array<int, 3>>;

constexpr int n_quarks = 5;

// q qbar (both beam orderings) for each quark flavour i, weight w(i)
template <class W>
Flav qqbar(W w) {
   Flav f;
   for (int i = 1; i <= n_quarks; ++i) {
      if (const int wi = w(i); wi > 0) {
         f.push_back({i, -i, 2*wi});
      }
   }
   return f;
}

// g q and g qbar (both beam orderings) for each quark flavour i, weight w(i)
template <class W>
Flav gq(W w) {
   Flav f;
   for (int i = 1; i <= n_quarks; ++i) {
      if (const int wi = w(i); wi > 0) {
         f.push_back({21, i, 2*wi});
         f.push_back({21, -i, 2*wi});
      }
   }
   return f;
}

std::vector<NLOChannel<MSSM>> squark_antisquark(int nsq) {
   auto in = [nsq](int i) { return i <= nsq; };
   // q_i qbar_j -> sq_i sq_j*, i != j: both beam orderings are separate entries
   // (q_j qbar_i gives sq_j sq_i*), the factor 2 counts LL* and RR* (or LR*, RL*)
   Flav qqpbar;
   for (int i = 1; i <= nsq; ++i) {
      for (int j = 1; j <= nsq; ++j) {
         if (i != j) {
            qqpbar.push_back({i, -j, 2*2});
         }
      }
   }
   const int n_other = nsq - 1; // squark flavours other than the one of a quark in F
   return {
      // q_i qbar_i -> sq_i sq_i*, LL* and RR* (t-channel gluino and s-channel
      // gluon)
      {"qqbar->sqsq*(+g)",
       qqbar([&](int i) { return in(i) ? 2 : 0; }),
       &MSSM::matrixTree_uubar_suLsuLdagger,
       &MSSM::matrixVirt_uubar_suLsuLdagger,
       &MSSM::matrixSoft_uubar_suLsuLdaggerg_finite,
       {{{SplittingKernel::Pqq, &MSSM::matrixTree_uubar_suLsuLdagger},
         {SplittingKernel::Pqq, &MSSM::matrixTree_uubar_suLsuLdagger}}},
       {&MSSM::matrixHard_uubar_suLsuLdaggerg}},
      // q_i qbar_i -> sq_iL sq_iR*, sq_iR sq_iL* (t-channel gluino, Majorana
      // mass insertion)
      {"qqbar->sqLsqR*(+g)",
       qqbar([&](int i) { return in(i) ? 2 : 0; }),
       &MSSM::matrixTree_uubar_suLsuRdagger,
       &MSSM::matrixVirt_uubar_suLsuRdagger,
       &MSSM::matrixSoft_uubar_suLsuRdaggerg_finite,
       {{{SplittingKernel::Pqq, &MSSM::matrixTree_uubar_suLsuRdagger},
         {SplittingKernel::Pqq, &MSSM::matrixTree_uubar_suLsuRdagger}}},
       {&MSSM::matrixHard_uubar_suLsuRdaggerg}},
      // q_i qbar_i -> sq_j sq_j*, j != i (s-channel gluon), LL* and RR*
      {"qqbar->sq'sq'*(+g)",
       qqbar([&](int i) { return 2 * (in(i) ? n_other : nsq); }),
       &MSSM::matrixTree_ddbar_suLsuLdagger,
       &MSSM::matrixVirt_ddbar_suLsuLdagger,
       &MSSM::matrixSoft_ddbar_suLsuLdaggerg_finite,
       {{{SplittingKernel::Pqq, &MSSM::matrixTree_ddbar_suLsuLdagger},
         {SplittingKernel::Pqq, &MSSM::matrixTree_ddbar_suLsuLdagger}}},
       {&MSSM::matrixHard_ddbar_suLsuLdaggerg}},
      // q_i qbar_j -> sq_i sq_j*, i != j (t-channel gluino), LL* and RR*
      {"qq'bar->sqsq'*(+g)",
       qqpbar,
       &MSSM::matrixTree_udbar_suLsdLdagger,
       &MSSM::matrixVirt_udbar_suLsdLdagger,
       &MSSM::matrixSoft_udbar_suLsdLdaggerg_finite,
       {{{SplittingKernel::Pqq, &MSSM::matrixTree_udbar_suLsdLdagger},
         {SplittingKernel::Pqq, &MSSM::matrixTree_udbar_suLsdLdagger}}},
       {&MSSM::matrixHard_udbar_suLsdLdaggerg}},
      // q_i qbar_j -> sq_iL sq_jR*, sq_iR sq_jL*, i != j
      {"qq'bar->sqLsq'R*(+g)",
       qqpbar,
       &MSSM::matrixTree_udbar_suLsdRdagger,
       &MSSM::matrixVirt_udbar_suLsdRdagger,
       &MSSM::matrixSoft_udbar_suLsdRdaggerg_finite,
       {{{SplittingKernel::Pqq, &MSSM::matrixTree_udbar_suLsdRdagger},
         {SplittingKernel::Pqq, &MSSM::matrixTree_udbar_suLsdRdagger}}},
       {&MSSM::matrixHard_udbar_suLsdRdaggerg}},
      // g g -> sq sq*, all flavours, L and R
      {"gg->sqsq*(+g)",
       {{21, 21, 2 * nsq}},
       &MSSM::matrixTree_gg_suLsuLdagger,
       &MSSM::matrixVirt_gg_suLsuLdagger,
       &MSSM::matrixSoft_gg_suLsuLdaggerg_finite,
       {{{SplittingKernel::Pgg, &MSSM::matrixTree_gg_suLsuLdagger},
         {SplittingKernel::Pgg, &MSSM::matrixTree_gg_suLsuLdagger}}},
       {&MSSM::matrixHard_gg_suLsuLdaggerg}},
      // g q_i -> sq_i sq_i* q_i, LL* and RR*: the gluon splits into the qbar_i
      // of
      // q_i qbar_i -> sq_i sq_i*, or q_i emits the gluon of g g -> sq_i sq_i*;
      // an
      // on-shell gluino in s45 (g u -> suL gl, gl -> suL* u)
      {"gq->sqsq*q",
       gq([&](int i) { return in(i) ? 2 : 0; }),
       nullptr,
       nullptr,
       nullptr,
       {{{SplittingKernel::Pqg, &MSSM::matrixTree_uubar_suLsuLdagger, true},
         {SplittingKernel::Pgq, &MSSM::matrixTree_gg_suLsuLdagger}}},
       {&MSSM::matrixHard_gu_suLsuLdaggeru,
        &MSSM::matrixHard_gu_suLsuLdaggeru_DR,
        &MSSM::matrixHard_gu_suLsuLdaggeru_DS, nullptr,
        &MSSM::matrixHard_gu_suLsuLdaggeru_DS_res45}},
      // g q_i -> sq_iL sq_iR* q_i and sq_iR sq_iL* q_i
      {"gq->sqLsqR*q",
       gq([&](int i) { return in(i) ? 2 : 0; }),
       nullptr,
       nullptr,
       nullptr,
       {{{SplittingKernel::Pqg, &MSSM::matrixTree_uubar_suLsuRdagger, true},
         {SplittingKernel::Pgq, nullptr}}},
       {&MSSM::matrixHard_gu_suLsuRdaggeru,
        &MSSM::matrixHard_gu_suLsuRdaggeru_DR,
        &MSSM::matrixHard_gu_suLsuRdaggeru_DS, nullptr,
        &MSSM::matrixHard_gu_suLsuRdaggeru_DS_res45}},
      // g q_i -> sq_j sq_j* q_i, j != i, LL* and RR*: from q_i qbar_i -> sq_j
      // sq_j*
      // and g g -> sq_j sq_j*
      {"gq->sq'sq'*q",
       gq([&](int i) { return 2 * (in(i) ? n_other : nsq); }),
       nullptr,
       nullptr,
       nullptr,
       {{{SplittingKernel::Pqg, &MSSM::matrixTree_ddbar_suLsuLdagger, true},
         {SplittingKernel::Pgq, &MSSM::matrixTree_gg_suLsuLdagger}}},
       {&MSSM::matrixHard_gd_suLsuLdaggerd}},
      // g q_i -> sq_i sq_j* q_j, j != i, LL* and RR*: the gluon splits into the
      // qbar_j of q_i qbar_j -> sq_i sq_j*; an on-shell gluino in s45
      {"gq->sqsq'*q'",
       gq([&](int i) { return in(i) ? 2 * n_other : 0; }),
       nullptr,
       nullptr,
       nullptr,
       {{{SplittingKernel::Pqg, &MSSM::matrixTree_udbar_suLsdLdagger, true},
         {SplittingKernel::Pgq, nullptr}}},
       {&MSSM::matrixHard_gu_suLsdLdaggerd,
        &MSSM::matrixHard_gu_suLsdLdaggerd_DR,
        &MSSM::matrixHard_gu_suLsdLdaggerd_DS, nullptr,
        &MSSM::matrixHard_gu_suLsdLdaggerd_DS_res45}},
      // g q_i -> sq_iL sq_jR* q_j and sq_iR sq_jL* q_j, j != i
      {"gq->sqLsq'R*q'",
       gq([&](int i) { return in(i) ? 2 * n_other : 0; }),
       nullptr,
       nullptr,
       nullptr,
       {{{SplittingKernel::Pqg, &MSSM::matrixTree_udbar_suLsdRdagger, true},
         {SplittingKernel::Pgq, nullptr}}},
       {&MSSM::matrixHard_gu_suLsdRdaggerd,
        &MSSM::matrixHard_gu_suLsdRdaggerd_DR,
        &MSSM::matrixHard_gu_suLsdRdaggerd_DS, nullptr,
        &MSSM::matrixHard_gu_suLsdRdaggerd_DS_res45}},
   };
}

std::vector<NLOChannel<MSSM>> squark_squark(int nsq) {
   // q_i q_i and qbar_i qbar_i (one beam ordering), weight w
   auto qq = [nsq](int w) {
      Flav f;
      for (int i = 1; i <= nsq; ++i) {
         f.push_back({i, i, w});
         f.push_back({-i, -i, w});
      }
      return f;
   };
   // q_i q_j, i != j: both beam orderings are separate entries, w counts the
   // chiralities (LL and RR, or LR and RL)
   Flav qqp;
   for (int i = 1; i <= nsq; ++i) {
      for (int j = 1; j <= nsq; ++j) {
         if (i != j) {
            qqp.push_back({i, j, 2});
            qqp.push_back({-i, -j, 2});
         }
      }
   }
   // g q_i (and g qbar_i) with a final-state squark of the flavour i
   auto gq_in = [nsq](int w) { return gq([nsq, w](int i) { return i <= nsq ? w : 0; }); };
   return {
      // q_i q_i -> sq_iL sq_iL and sq_iR sq_iR (identical squarks: 1/2 in the
      // ME)
      {"qq->sqsq(+g)",
       qq(2),
       &MSSM::matrixTree_uu_suLsuL,
       &MSSM::matrixVirt_uu_suLsuL,
       &MSSM::matrixSoft_uu_suLsuLg_finite,
       {{{SplittingKernel::Pqq, &MSSM::matrixTree_uu_suLsuL},
         {SplittingKernel::Pqq, &MSSM::matrixTree_uu_suLsuL}}},
       {&MSSM::matrixHard_uu_suLsuLg}},
      // q_i q_i -> sq_iL sq_iR
      {"qq->sqLsqR(+g)",
       qq(1),
       &MSSM::matrixTree_uu_suLsuR,
       &MSSM::matrixVirt_uu_suLsuR,
       &MSSM::matrixSoft_uu_suLsuRg_finite,
       {{{SplittingKernel::Pqq, &MSSM::matrixTree_uu_suLsuR},
         {SplittingKernel::Pqq, &MSSM::matrixTree_uu_suLsuR}}},
       {&MSSM::matrixHard_uu_suLsuRg}},
      // q_i q_j -> sq_iL sq_jL and sq_iR sq_jR, i != j
      {"qq'->sqsq'(+g)",
       qqp,
       &MSSM::matrixTree_ud_suLsdL,
       &MSSM::matrixVirt_ud_suLsdL,
       &MSSM::matrixSoft_ud_suLsdLg_finite,
       {{{SplittingKernel::Pqq, &MSSM::matrixTree_ud_suLsdL},
         {SplittingKernel::Pqq, &MSSM::matrixTree_ud_suLsdL}}},
       {&MSSM::matrixHard_ud_suLsdLg}},
      // q_i q_j -> sq_iL sq_jR and sq_iR sq_jL, i != j
      {"qq'->sqLsq'R(+g)",
       qqp,
       &MSSM::matrixTree_ud_suLsdR,
       &MSSM::matrixVirt_ud_suLsdR,
       &MSSM::matrixSoft_ud_suLsdRg_finite,
       {{{SplittingKernel::Pqq, &MSSM::matrixTree_ud_suLsdR},
         {SplittingKernel::Pqq, &MSSM::matrixTree_ud_suLsdR}}},
       {&MSSM::matrixHard_ud_suLsdRg}},
      // g q_i -> sq_i sq_i qbar_i, LL and RR: the gluon splits into the second
      // q_i of q_i q_i -> sq_i sq_i; on-shell gluinos in s35 and s45
      {"gq->sqsqqbar",
       gq_in(2),
       nullptr,
       nullptr,
       nullptr,
       {{{SplittingKernel::Pqg, &MSSM::matrixTree_uu_suLsuL},
         {SplittingKernel::Pgq, nullptr}}},
       {&MSSM::matrixHard_gu_suLsuLubar, &MSSM::matrixHard_gu_suLsuLubar_DR,
        &MSSM::matrixHard_gu_suLsuLubar_DS,
        &MSSM::matrixHard_gu_suLsuLubar_DS_res35,
        &MSSM::matrixHard_gu_suLsuLubar_DS_res45}},
      // g q_i -> sq_iL sq_iR qbar_i
      {"gq->sqLsqRqbar",
       gq_in(1),
       nullptr,
       nullptr,
       nullptr,
       {{{SplittingKernel::Pqg, &MSSM::matrixTree_uu_suLsuR},
         {SplittingKernel::Pgq, nullptr}}},
       {&MSSM::matrixHard_gu_suLsuRubar, &MSSM::matrixHard_gu_suLsuRubar_DR,
        &MSSM::matrixHard_gu_suLsuRubar_DS,
        &MSSM::matrixHard_gu_suLsuRubar_DS_res35,
        &MSSM::matrixHard_gu_suLsuRubar_DS_res45}},
      // g q_i -> sq_i sq_j qbar_j, j != i, LL and RR: the gluon splits into the
      // q_j of q_i q_j -> sq_i sq_j; an on-shell gluino in s45
      {"gq->sqsq'qbar'",
       gq_in(2 * (nsq - 1)),
       nullptr,
       nullptr,
       nullptr,
       {{{SplittingKernel::Pqg, &MSSM::matrixTree_ud_suLsdL, true},
         {SplittingKernel::Pgq, nullptr}}},
       {&MSSM::matrixHard_gu_suLsdLdbar, &MSSM::matrixHard_gu_suLsdLdbar_DR,
        &MSSM::matrixHard_gu_suLsdLdbar_DS, nullptr,
        &MSSM::matrixHard_gu_suLsdLdbar_DS_res45}},
      // g q_i -> sq_iL sq_jR qbar_j and sq_iR sq_jL qbar_j, j != i
      {"gq->sqLsq'Rqbar'",
       gq_in(2 * (nsq - 1)),
       nullptr,
       nullptr,
       nullptr,
       {{{SplittingKernel::Pqg, &MSSM::matrixTree_ud_suLsdR, true},
         {SplittingKernel::Pgq, nullptr}}},
       {&MSSM::matrixHard_gu_suLsdRdbar, &MSSM::matrixHard_gu_suLsdRdbar_DR,
        &MSSM::matrixHard_gu_suLsdRdbar_DS, nullptr,
        &MSSM::matrixHard_gu_suLsdRdbar_DS_res45}},
   };
}

// u-squark pairs from u u and g u only, without charge conjugation (as pp_suLsuR in the
// MRSSM): the channels of squark_squark restricted to these initial states;
// lr_only keeps suL suR only
std::vector<NLOChannel<MSSM>> up_squark_pair(bool lr_only) {
   std::vector<NLOChannel<MSSM>> result;
   for (auto ch : squark_squark(2)) {
      const bool lr = ch.name == "qq->sqLsqR(+g)" || ch.name == "gq->sqLsqRqbar";
      const bool same = ch.name == "qq->sqsq(+g)" || ch.name == "gq->sqsqqbar";
      if (!lr && (lr_only || !same)) {
         continue;
      }
      Flav f;
      for (auto const& w : ch.flav) {
         if ((w[0] == 2 || w[0] == 21) && w[1] == 2) {
            f.push_back(w);
         }
      }
      ch.flav = f;
      result.push_back(std::move(ch));
   }
   return result;
}

std::vector<NLOChannel<MSSM>> gluino_pair() {
   return {
      // q qbar -> gl gl (s-channel gluon, t- and u-channel squarks)
      {"qqbar->glgl(+g)",
       qqbar([](int) { return 1; }),
       &MSSM::matrixTree_uubar_glgl,
       &MSSM::matrixVirt_uubar_glgl,
       &MSSM::matrixSoft_uubar_glglg_finite,
       {{{SplittingKernel::Pqq, &MSSM::matrixTree_uubar_glgl},
         {SplittingKernel::Pqq, &MSSM::matrixTree_uubar_glgl}}},
       {&MSSM::matrixHard_uubar_glglg}},
      {"gg->glgl(+g)",
       {{21, 21, 1}},
       &MSSM::matrixTree_gg_glgl,
       &MSSM::matrixVirt_gg_glgl,
       &MSSM::matrixSoft_gg_glglg_finite,
       {{{SplittingKernel::Pgg, &MSSM::matrixTree_gg_glgl},
         {SplittingKernel::Pgg, &MSSM::matrixTree_gg_glgl}}},
       {&MSSM::matrixHard_gg_glglg}},
      // g q -> gl gl q: on-shell squarks in s35 and s45 (g q -> sq gl, sq -> gl
      // q)
      {"gq->glglq",
       gq([](int) { return 1; }),
       nullptr,
       nullptr,
       nullptr,
       {{{SplittingKernel::Pqg, &MSSM::matrixTree_uubar_glgl, true},
         {SplittingKernel::Pgq, &MSSM::matrixTree_gg_glgl}}},
       {&MSSM::matrixHard_gu_glglu, &MSSM::matrixHard_gu_glglu_DR,
        &MSSM::matrixHard_gu_glglu_DS, &MSSM::matrixHard_gu_glglu_DS_res35,
        &MSSM::matrixHard_gu_glglu_DS_res45}},
   };
}

// pp -> suL suL*: the channels of pp_suLsuLdagger in the MRSSM
std::vector<NLOChannel<MSSM>> suL_suLdagger() {
   auto not_u = [](int i) { return i == 2 ? 0 : 1; };
   return {
      {"uubar->suLsuL*(+g)",
       {{2, -2, 2}},
       &MSSM::matrixTree_uubar_suLsuLdagger,
       &MSSM::matrixVirt_uubar_suLsuLdagger,
       &MSSM::matrixSoft_uubar_suLsuLdaggerg_finite,
       {{{SplittingKernel::Pqq, &MSSM::matrixTree_uubar_suLsuLdagger},
         {SplittingKernel::Pqq, &MSSM::matrixTree_uubar_suLsuLdagger}}},
       {&MSSM::matrixHard_uubar_suLsuLdaggerg}},
      {"qqbar->suLsuL*(+g), q!=u",
       qqbar(not_u),
       &MSSM::matrixTree_ddbar_suLsuLdagger,
       &MSSM::matrixVirt_ddbar_suLsuLdagger,
       &MSSM::matrixSoft_ddbar_suLsuLdaggerg_finite,
       {{{SplittingKernel::Pqq, &MSSM::matrixTree_ddbar_suLsuLdagger},
         {SplittingKernel::Pqq, &MSSM::matrixTree_ddbar_suLsuLdagger}}},
       {&MSSM::matrixHard_ddbar_suLsuLdaggerg}},
      {"gg->suLsuL*(+g)",
       {{21, 21, 1}},
       &MSSM::matrixTree_gg_suLsuLdagger,
       &MSSM::matrixVirt_gg_suLsuLdagger,
       &MSSM::matrixSoft_gg_suLsuLdaggerg_finite,
       {{{SplittingKernel::Pgg, &MSSM::matrixTree_gg_suLsuLdagger},
         {SplittingKernel::Pgg, &MSSM::matrixTree_gg_suLsuLdagger}}},
       {&MSSM::matrixHard_gg_suLsuLdaggerg}},
      {"gq->suLsuL*q, q!=u",
       gq([&](int i) { return not_u(i); }),
       nullptr,
       nullptr,
       nullptr,
       {{{SplittingKernel::Pqg, &MSSM::matrixTree_ddbar_suLsuLdagger, true},
         {SplittingKernel::Pgq, &MSSM::matrixTree_gg_suLsuLdagger}}},
       {&MSSM::matrixHard_gd_suLsuLdaggerd}},
      {"gu->suLsuL*u",
       {{21, 2, 2}, {21, -2, 2}},
       nullptr,
       nullptr,
       nullptr,
       {{{SplittingKernel::Pqg, &MSSM::matrixTree_uubar_suLsuLdagger, true},
         {SplittingKernel::Pgq, &MSSM::matrixTree_gg_suLsuLdagger}}},
       {&MSSM::matrixHard_gu_suLsuLdaggeru,
        &MSSM::matrixHard_gu_suLsuLdaggeru_DR,
        &MSSM::matrixHard_gu_suLsuLdaggeru_DS, nullptr,
        &MSSM::matrixHard_gu_suLsuLdaggeru_DS_res45}},
   };
}

} // namespace

std::vector<NLOChannel<MSSM>> mssm_channels(MSSMPairProcess process, int n_squark_flavours)
{
   if (n_squark_flavours < 1 || n_squark_flavours > n_quarks) {
      throw std::invalid_argument("the number of squark flavours must be between 1 and 5");
   }
   switch (process) {
      case MSSMPairProcess::suLsuLdagger:
         return suL_suLdagger();
      case MSSMPairProcess::sqsqdagger:
         return squark_antisquark(n_squark_flavours);
      case MSSMPairProcess::sqsq:
         return squark_squark(n_squark_flavours);
      case MSSMPairProcess::suLsuR:
         return up_squark_pair(true);
      case MSSMPairProcess::susu:
         return up_squark_pair(false);
      case MSSMPairProcess::glgl:
         return gluino_pair();
   }
   throw std::invalid_argument("unknown MSSM process");
}

std::vector<NLOChannel<MSSM>> mssm_squark_gluino_lo() {
   // q g -> sq gl and the charge conjugate, L and R squarks, both beam
   // orderings
   Flav flav;
   for (int i = 1; i <= n_quarks; ++i) {
      flav.push_back({i, 21, 2 * 2});
      flav.push_back({-i, 21, 2 * 2});
   }
   return {{"qg->sqgl", flav, &MSSM::matrixTree_ug_suLgl}};
}

SquarkGluinoMEs<MSSM> mssm_squark_gluino_mes() {
   return {
      &MSSM::matrixTree_ug_suLgl,
      &MSSM::matrixVirt_ug_suLgl,
      &MSSM::matrixSoft_ug_suLglg_finite,
      &MSSM::matrixHard_ug_suLglg,
      {&MSSM::matrixHard_gg_suLglubar, nullptr,
       &MSSM::matrixHard_gg_suLglubar_DS,
       &MSSM::matrixHard_gg_suLglubar_DS_res45, nullptr,
       &MSSM::matrixHard_gg_suLglubar_DSgl,
       &MSSM::matrixHard_gg_suLglubar_DSgl_res35},
      {&MSSM::matrixHard_uubar_suLglubar, &MSSM::matrixHard_uubar_suLglubar_DR,
       &MSSM::matrixHard_uubar_suLglubar_DS,
       &MSSM::matrixHard_uubar_suLglubar_DS_res45,
       &MSSM::matrixHard_uubar_suLglubar_DRgl,
       &MSSM::matrixHard_uubar_suLglubar_DSgl,
       &MSSM::matrixHard_uubar_suLglubar_DSgl_res35},
      {&MSSM::matrixHard_ddbar_suLglubar, &MSSM::matrixHard_ddbar_suLglubar_DR,
       &MSSM::matrixHard_ddbar_suLglubar_DS,
       &MSSM::matrixHard_ddbar_suLglubar_DS_res45,
       &MSSM::matrixHard_ddbar_suLglubar_DRgl,
       &MSSM::matrixHard_ddbar_suLglubar_DSgl,
       &MSSM::matrixHard_ddbar_suLglubar_DSgl_res35},
      {&MSSM::matrixHard_uu_suLglu, &MSSM::matrixHard_uu_suLglu_DR,
       &MSSM::matrixHard_uu_suLglu_DS, &MSSM::matrixHard_uu_suLglu_DS_res45},
      {&MSSM::matrixHard_ud_suLgld, &MSSM::matrixHard_ud_suLgld_DR,
       &MSSM::matrixHard_ud_suLgld_DS, &MSSM::matrixHard_ud_suLgld_DS_res45},
      {&MSSM::matrixHard_udbar_suLgldbar, &MSSM::matrixHard_udbar_suLgldbar_DR,
       &MSSM::matrixHard_udbar_suLgldbar_DS,
       &MSSM::matrixHard_udbar_suLgldbar_DS_res45}};
}
