#include "models/MRSSM_channels.hpp"

#include <array>
#include <stdexcept>
#include <vector>

// The matrix elements are those of u, d and their squarks; quarks are massless
// and squarks degenerate, so they serve all flavours. Flavour weights {i, j,
// w}: the luminosity f_i f_j times w, which counts the chiralities, the two
// beam orderings where the entry stands for both, and the flavours with the
// same matrix element. With a Dirac gluino, q q -> squark pair gives only sqL
// sqR, and the t- and u-channel don't interfere for massless quarks: the uu ->
// suL suR matrix elements serve all q q' (VALIDATION.md). The final state has
// the squarks of the first nsq flavours d, u, s, c, b, the initial state all
// five quark flavours.

namespace {

using Flav = std::vector<std::array<int, 3>>;
using Channels = std::vector<NLOChannel<MRSSM>>;

constexpr int n_quarks = 5;

// q_i q_i (weight 1) and q_i q_j, j < i (weight 2: both beam orderings, and
// with sqL sqR' and sqR sqL') of the flavours 1 to nsq; with cc also the
// antiquarks
Flav qq(int nsq, bool cc) {
   Flav f;
   for (int i = 1; i <= nsq; ++i) {
      f.push_back({i, i, 1});
      if (cc) {
         f.push_back({-i, -i, 1});
      }
      for (int j = 1; j < i; ++j) {
         f.push_back({i, j, 2});
         if (cc) {
            f.push_back({-i, -j, 2});
         }
      }
   }
   return f;
}

// g q for the quarks (and antiquarks, alternating, if cc) of each flavour i,
// weight w(i)
template <class W> Flav gq(W w, bool cc) {
   Flav f;
   for (int i = 1; i <= n_quarks; ++i) {
      if (const int wi = w(i); wi > 0) {
         f.push_back({21, i, wi});
         if (cc) {
            f.push_back({21, -i, wi});
         }
      }
   }
   return f;
}

// q qbar for each quark flavour i, weight w(i) (with both beam orderings)
template <class W> Flav qqbar(W w) {
   Flav f;
   for (int i = 1; i <= n_quarks; ++i) {
      if (const int wi = w(i); wi > 0) {
         f.push_back({i, -i, wi});
      }
   }
   return f;
}

// q_i qbar_j -> sq_i sq_j*, i != j: t-channel gluino only (weight 2 for L/R, 2
// for the beams)
Flav qqpbar(int nsq) {
   Flav f;
   for (int i = 1; i <= nsq; ++i) {
      for (int j = 1; j <= nsq; ++j) {
         if (j != i) {
            f.push_back({i, -j, 2 * 2});
         }
      }
   }
   return f;
}

constexpr auto Pqq = SplittingKernel::Pqq;
constexpr auto Pgg = SplittingKernel::Pgg;
constexpr auto Pqg = SplittingKernel::Pqg;
constexpr auto Pgq = SplittingKernel::Pgq;

// q q -> sqL sqR (+g) with the uu -> suL suR matrix elements
NLOChannel<MRSSM> uu_suLsuR(std::string name, Flav flav, std::string option) {
   return {.name = std::move(name),
           .flav = std::move(flav),
           .born = &MRSSM::matrixTree_uu_suLsuR,
           .virt = &MRSSM::matrixVirt_uu_suLsuR,
           .soft = &MRSSM::matrixSoft_uu_suLsuRg_finite,
           .kernels = {{{Pqq, &MRSSM::matrixTree_uu_suLsuR},
                        {Pqq, &MRSSM::matrixTree_uu_suLsuR}}},
           .hard = {.no_dr = &MRSSM::matrixHard_uu_suLsuRg},
           .option = std::move(option)};
}

// g q -> sqL sqR qbar: the gluon splits into the quark of q q -> sqL sqR; an
// on-shell gluino in s35 or s45
NLOChannel<MRSSM> gu_suLsuRubar(std::string name, Flav flav,
                                std::string option) {
   return {.name = std::move(name),
           .flav = std::move(flav),
           .kernels = {{{Pqg, &MRSSM::matrixTree_uu_suLsuR}, {Pgq, nullptr}}},
           .hard = {.no_dr = &MRSSM::matrixHard_gu_suLsuRubar,
                    .dr = &MRSSM::matrixHard_gu_suLsuRubar_DR,
                    .ds = &MRSSM::matrixHard_gu_suLsuRubar_DS,
                    .ds_res35 = &MRSSM::matrixHard_gu_suLsuRubar_DS_res35,
                    .ds_res45 = &MRSSM::matrixHard_gu_suLsuRubar_DS_res45},
           .option = std::move(option)};
}

// q qbar -> squark antisquark (+g) with the u ubar -> suL suL* matrix elements
NLOChannel<MRSSM> uubar_suLsuLdagger(std::string name, Flav flav,
                                     std::string option = {}) {
   return {.name = std::move(name),
           .flav = std::move(flav),
           .born = &MRSSM::matrixTree_uubar_suLsuLdagger,
           .virt = &MRSSM::matrixVirt_uubar_suLsuLdagger,
           .soft = &MRSSM::matrixSoft_uubar_suLsuLdaggerg_finite,
           .kernels = {{{Pqq, &MRSSM::matrixTree_uubar_suLsuLdagger},
                        {Pqq, &MRSSM::matrixTree_uubar_suLsuLdagger}}},
           .hard = {.no_dr = &MRSSM::matrixHard_uubar_suLsuLdaggerg},
           .option = std::move(option)};
}

// q qbar -> sq' sq'* (+g), s-channel gluon only (d dbar -> suL suL*)
NLOChannel<MRSSM> ddbar_suLsuLdagger(std::string name, Flav flav,
                                     std::string option = {}) {
   return {.name = std::move(name),
           .flav = std::move(flav),
           .born = &MRSSM::matrixTree_ddbar_suLsuLdagger,
           .virt = &MRSSM::matrixVirt_ddbar_suLsuLdagger,
           .soft = &MRSSM::matrixSoft_ddbar_suLsuLdaggerg_finite,
           .kernels = {{{Pqq, &MRSSM::matrixTree_ddbar_suLsuLdagger},
                        {Pqq, &MRSSM::matrixTree_ddbar_suLsuLdagger}}},
           .hard = {.no_dr = &MRSSM::matrixHard_ddbar_suLsuLdaggerg},
           .option = std::move(option)};
}

NLOChannel<MRSSM> gg_suLsuLdagger(std::string name, Flav flav,
                                  std::string option = {}) {
   return {.name = std::move(name),
           .flav = std::move(flav),
           .born = &MRSSM::matrixTree_gg_suLsuLdagger,
           .virt = &MRSSM::matrixVirt_gg_suLsuLdagger,
           .soft = &MRSSM::matrixSoft_gg_suLsuLdaggerg_finite,
           .kernels = {{{Pgg, &MRSSM::matrixTree_gg_suLsuLdagger},
                        {Pgg, &MRSSM::matrixTree_gg_suLsuLdagger}}},
           .hard = {.no_dr = &MRSSM::matrixHard_gg_suLsuLdaggerg},
           .option = std::move(option)};
}

// g q -> sq' sq'* q (g d -> suL suL* d): the gluon splits into the antiquark of
// q qbar -> sq' sq'*, or the quark emits the gluon of g g -> sq' sq'*
NLOChannel<MRSSM> gd_suLsuLdaggerd(std::string name, Flav flav,
                                   HardME<MRSSM> hard,
                                   std::string option = {}) {
   return {.name = std::move(name),
           .flav = std::move(flav),
           .kernels = {{{Pqg, &MRSSM::matrixTree_ddbar_suLsuLdagger},
                        {Pgq, &MRSSM::matrixTree_gg_suLsuLdagger}}},
           .hard = {.no_dr = hard},
           .option = std::move(option)};
}

// g q -> sq sq* q (g u -> suL suL* u): from q qbar -> sq sq* and g g -> sq sq*,
// an on-shell gluino in s45 (g u -> suL gl, gl -> suL* u)
NLOChannel<MRSSM> gu_suLsuLdaggeru(std::string name, Flav flav,
                                   std::string option = {}) {
   return {.name = std::move(name),
           .flav = std::move(flav),
           .kernels = {{{Pqg, &MRSSM::matrixTree_uubar_suLsuLdagger},
                        {Pgq, &MRSSM::matrixTree_gg_suLsuLdagger}}},
           .hard = {.no_dr = &MRSSM::matrixHard_gu_suLsuLdaggeru,
                    .dr = &MRSSM::matrixHard_gu_suLsuLdaggeru_DR,
                    .ds = &MRSSM::matrixHard_gu_suLsuLdaggeru_DS,
                    .ds_res45 = &MRSSM::matrixHard_gu_suLsuLdaggeru_DS_res45},
           .option = std::move(option)};
}

Channels suLsuR(bool nlo) {
   const Flav uu{{2, 2, 1}};
   if (!nlo) {
      return {uu_suLsuR("uu->suLsuR", uu, "uu_suLsuR")};
   }
   return {uu_suLsuR("uu->suLsuR(+g)", uu, "uu_suLsuR"),
           gu_suLsuRubar("gu->suLsuRubar", {{21, 2, 2}}, "gu_suLsuRubar")};
}

Channels sqLsqR(bool nlo, bool cc, int nsq) {
   const std::string suffix = cc ? "+cc" : "";
   const std::string opt_suffix = cc ? "_cc" : "";
   if (!nlo) {
      return {uu_suLsuR("qq->sqLsqR" + suffix, qq(nsq, cc),
                        "qq_sqLsqR" + opt_suffix)};
   }
   return {
      uu_suLsuR("qq->sqLsqR(+g)" + suffix, qq(nsq, cc),
                "qq_sqLsqR" + opt_suffix),
      // nsq flavours of g -> q qbar times the two beam orderings, as for the
      // quarks of the +cc list (cc only adds the antiquark entries)
      gu_suLsuRubar("gq->sqLsqRqbar" + suffix,
                    gq([nsq](int i) { return i <= nsq ? 2 * nsq : 0; }, cc),
                    "gq_sqLsqRqbar" + opt_suffix)};
}

Channels suLsuLdagger(bool nlo) {
   const Flav uubar{{2, -2, 2}};
   const Flav ddbar{{1, -1, 2}, {3, -3, 2}, {4, -4, 2}, {5, -5, 2}};
   const Flav gg{{21, 21, 1}};
   if (!nlo) {
      return {uubar_suLsuLdagger("uubar->suLsuL*", uubar, "uubar_suLsuLdagger"),
              ddbar_suLsuLdagger("qqbar->suLsuL*, q!=u", ddbar,
                                 "ddbar_suLsuLdagger"),
              gg_suLsuLdagger("gg->suLsuL*", gg, "gg_suLsuLdagger")};
   }
   const NLOChannel<MRSSM> gubar{
      .name = "gubar->suLsuL*ubar",
      .flav = {{21, -2, 2}},
      .kernels = {{{Pqg, &MRSSM::matrixTree_uubar_suLsuLdagger},
                   {Pgq, &MRSSM::matrixTree_gg_suLsuLdagger}}},
      .hard = {.no_dr = &MRSSM::matrixHard_gubar_suLsuLdaggerubar,
               .dr = &MRSSM::matrixHard_gubar_suLsuLdaggerubar_DR,
               .ds = &MRSSM::matrixHard_gubar_suLsuLdaggerubar_DS,
               .ds_res35 = &MRSSM::matrixHard_gubar_suLsuLdaggerubar_DS_res35},
      .option = "gubar_suLsuLdaggerubar"};
   return {
      uubar_suLsuLdagger("uubar->suLsuL*(+g)", uubar, "uubar_suLsuLdagger"),
      ddbar_suLsuLdagger("qqbar->suLsuL*(+g), q!=u", ddbar,
                         "ddbar_suLsuLdagger"),
      gg_suLsuLdagger("gg->suLsuL*(+g)", gg, "gg_suLsuLdagger"),
      gd_suLsuLdaggerd("gq->suLsuL*q",
                       {{21, 1, 2}, {21, 3, 2}, {21, 4, 2}, {21, 5, 2}},
                       &MRSSM::matrixHard_gd_suLsuLdaggerd, "gq_suLsuLdaggerq"),
      gd_suLsuLdaggerd("gqbar->suLsuL*qbar",
                       {{21, -1, 2}, {21, -3, 2}, {21, -4, 2}, {21, -5, 2}},
                       &MRSSM::matrixHard_gdbar_suLsuLdaggerdbar,
                       "gqbar_suLsuLdaggerqbar"),
      gu_suLsuLdaggeru("gu->suLsuL*u", {{21, 2, 2}}, "gu_suLsuLdaggeru"),
      gubar};
}

Channels sqsqdagger(bool nlo, int nsq) {
   // all weights: 2 (pp symmetry) * 2 (L and R squarks) * number of flavours.
   // Squarks of the flavour of the incoming quark i
   auto same = [nsq](int i) { return i <= nsq ? 2 * 2 : 0; };
   // squark pairs of the other flavours
   auto other = [nsq](int i) { return 2 * 2 * (i <= nsq ? nsq - 1 : nsq); };
   // a squark of the flavour i and an antisquark of another one
   auto mixed = [nsq](int i) { return i <= nsq ? 2 * 2 * (nsq - 1) : 0; };
   // squark flavours * (L + R)
   const Flav gg{{21, 21, 2 * nsq}};
   if (!nlo) {
      return {
         uubar_suLsuLdagger("qqbar->sqsq*", qqbar(same), "qqbar_sqsqdagger"),
         {.name = "qq'bar->sqsq'*",
          .flav = qqpbar(nsq),
          .born = &MRSSM::matrixTree_udbar_suLsdLdagger,
          .option = "qqpbar_sqsqpdagger"},
         ddbar_suLsuLdagger("qqbar->sq'sq'*", qqbar(other),
                            "qqbar_sqpsqpdagger"),
         gg_suLsuLdagger("gg->sqsq*", gg, "gg_sqsqdagger")};
   }
   return {
      uubar_suLsuLdagger("qqbar->sqsq*(+g)", qqbar(same), "qqbar_sqsqdagger"),
      {.name = "qq'bar->sqsq'*(+g)",
       .flav = qqpbar(nsq),
       .born = &MRSSM::matrixTree_udbar_suLsdLdagger,
       .virt = &MRSSM::matrixVirt_udbar_suLsdLdagger,
       .soft = &MRSSM::matrixSoft_udbar_suLsdLdaggerg_finite,
       .kernels = {{{Pqq, &MRSSM::matrixTree_udbar_suLsdLdagger},
                    {Pqq, &MRSSM::matrixTree_udbar_suLsdLdagger}}},
       .hard = {.no_dr = &MRSSM::matrixHard_udbar_suLsdLdaggerg},
       .option = "qqpbar_sqsqpdagger"},
      ddbar_suLsuLdagger("qqbar->sq'sq'*(+g)", qqbar(other),
                         "qqbar_sqpsqpdagger"),
      gg_suLsuLdagger("gg->sqsq*(+g)", gg, "gg_sqsqdagger"),
      gd_suLsuLdaggerd("gq->sq'sq'*(+X)", gq(other, true),
                       &MRSSM::matrixHard_gd_suLsuLdaggerd, "gq_sqpsqpdaggerq"),
      gu_suLsuLdaggeru("gq->sqsq*(+X)", gq(same, true), "gq_sqsqdaggerq"),
      // g q -> sq sq'* q' (Born q qbar', the gluon splitting into q' qbar'):
      // g u -> suL sdL* d, an on-shell gluino in s45 (u g -> suL gl, gl -> sdL*
      // d)
      {.name = "gq->sqsq'*(+X)+h.c.",
       .flav = gq(mixed, true),
       .kernels = {{{Pqg, &MRSSM::matrixTree_udbar_suLsdLdagger},
                    {Pgq, nullptr}}},
       .hard = {.no_dr = &MRSSM::matrixHard_gu_suLsdLdaggerd,
                .dr = &MRSSM::matrixHard_gu_suLsdLdaggerd_DR,
                .ds = &MRSSM::matrixHard_gu_suLsdLdaggerd_DS,
                .ds_res45 = &MRSSM::matrixHard_gu_suLsdLdaggerd_DS_res45},
       .option = "gq_sqsqpdaggerqp"}};
}

// Dirac gluino pair: the uubar and gu matrix elements serve all flavours
Channels glglbar(bool nlo) {
   auto all = [](int) { return 2; }; // beam orderings
   if (!nlo) {
      return {{.name = "qqbar->glglbar",
               .flav = qqbar(all),
               .born = &MRSSM::matrixTree_uubar_glglbar,
               .option = "qqbar_glglbar"},
              {.name = "gg->glglbar",
               .flav = {{21, 21, 1}},
               .born = &MRSSM::matrixTree_gg_glglbar,
               .option = "gg_glglbar"}};
   }
   return {{.name = "qqbar->glglbar(+g)",
            .flav = qqbar(all),
            .born = &MRSSM::matrixTree_uubar_glglbar,
            .virt = &MRSSM::matrixVirt_uubar_glglbar,
            .soft = &MRSSM::matrixSoft_uubar_glglbarg_finite,
            .kernels = {{{Pqq, &MRSSM::matrixTree_uubar_glglbar},
                         {Pqq, &MRSSM::matrixTree_uubar_glglbar}}},
            .hard = {.no_dr = &MRSSM::matrixHard_uubar_glglbarg},
            .option = "qqbar_glglbar"},
           {.name = "gg->glglbar(+g)",
            .flav = {{21, 21, 1}},
            .born = &MRSSM::matrixTree_gg_glglbar,
            .virt = &MRSSM::matrixVirt_gg_glglbar,
            .soft = &MRSSM::matrixSoft_gg_glglbarg_finite,
            .kernels = {{{Pgg, &MRSSM::matrixTree_gg_glglbar},
                         {Pgg, &MRSSM::matrixTree_gg_glglbar}}},
            .hard = {.no_dr = &MRSSM::matrixHard_gg_glglbarg},
            .option = "gg_glglbar"},
           // g q and g qbar (the same ME by CP): the gluon splits into the
           // quark of q qbar -> gl glbar, or the quark emits the gluon of g g
           // -> gl glbar; on-shell squarks (g q -> sq glbar -> gl glbar q) if
           // heavier than the gluino
           {.name = "gq->glglbarq",
            .flav = gq(all, true),
            .kernels = {{{Pqg, &MRSSM::matrixTree_uubar_glglbar},
                         {Pgq, &MRSSM::matrixTree_gg_glglbar}}},
            .hard = {.no_dr = &MRSSM::matrixHard_gu_glglbaru,
                     .dr = &MRSSM::matrixHard_gu_glglbaru_DR,
                     .ds = &MRSSM::matrixHard_gu_glglbaru_DS,
                     .ds_res35 = &MRSSM::matrixHard_gu_glglbaru_DS_res35,
                     .ds_res45 = &MRSSM::matrixHard_gu_glglbaru_DS_res45},
            .option = "gq_glglbarq"}};
}

} // namespace

std::vector<NLOChannel<MRSSM>> mrssm_squark_gluino_lo(int n_squark_flavours) {
   // u g -> suL glbar serves suR gl and the charge conjugates; both beam
   // orderings
   Flav q, qbar;
   for (int i = 1; i <= n_squark_flavours; ++i) {
      q.push_back({i, 21, 2});
      qbar.push_back({-i, 21, 2});
   }
   auto ch = [](std::string name, Flav flav, std::string option) {
      return NLOChannel<MRSSM>{.name = std::move(name),
                               .flav = std::move(flav),
                               .born = &MRSSM::matrixTree_ug_suLglbar,
                               .option = std::move(option)};
   };
   return {ch("qg->sqLglbar", q, "qg_sqLglbar"), ch("qg->sqRgl", q, "qg_sqRgl"),
           ch("qbarg->sqLdaggergl", qbar, "qbarg_sqLdaggergl"),
           ch("qbarg->sqRdaggerglbar", qbar, "qbarg_sqRdaggerglbar")};
}

std::vector<NLOChannel<MRSSM>> mrssm_channels(MRSSMPairProcess p, bool nlo,
                                              int n_squark_flavours) {
   if (n_squark_flavours < 1 || n_squark_flavours > n_quarks) {
      throw std::invalid_argument(
         "the number of squark flavours must be between 1 and 5");
   }
   switch (p) {
   case MRSSMPairProcess::suLsuR:
      return suLsuR(nlo);
   case MRSSMPairProcess::sqLsqR:
      return sqLsqR(nlo, false, n_squark_flavours);
   case MRSSMPairProcess::sqLsqR_w_cc:
      return sqLsqR(nlo, true, n_squark_flavours);
   case MRSSMPairProcess::suLsuLdagger:
      return suLsuLdagger(nlo);
   case MRSSMPairProcess::sqsqdagger:
      return sqsqdagger(nlo, n_squark_flavours);
   case MRSSMPairProcess::glglbar:
      return glglbar(nlo);
   }
   throw std::logic_error("unknown MRSSM pair production process");
}
