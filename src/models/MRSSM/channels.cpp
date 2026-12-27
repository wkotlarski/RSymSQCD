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
// suL suR matrix elements serve all q q' (VALIDATION.md).

namespace {

using Flav = std::vector<std::array<int, 3>>;
using Channels = std::vector<NLOChannel<MRSSM>>;

// q_i q_i (weight 1) and q_i q_j, j < i (weight 2: both beam orderings, and
// with sqL sqR' and sqR sqL'); with cc also the antiquarks
Flav qq(bool cc) {
   Flav f;
   for (int i = 1; i <= 5; ++i) {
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

// g q for the quarks (and antiquarks, alternating, if cc) of flavours 1 to 5
Flav gq(int w, bool cc) {
   Flav f;
   for (int i = 1; i <= 5; ++i) {
      f.push_back({21, i, w});
      if (cc) {
         f.push_back({21, -i, w});
      }
   }
   return f;
}

// q qbar of flavours 1 to 5 (both beam orderings in w)
Flav qqbar(int w) {
   Flav f;
   for (int i = 1; i <= 5; ++i) {
      f.push_back({i, -i, w});
   }
   return f;
}

// q_i qbar_j, i != j: t-channel gluino only (weight 2 for L/R, 2 for the beams)
Flav qqpbar() {
   Flav f;
   for (int i = 1; i <= 5; ++i) {
      for (int j = 1; j <= 5; ++j) {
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
// q qbar -> sq' sq'*, or the quark emits the gluon of g g -> sq' sq'*. quark:
// whether hard is the matrix element for g q or for g qbar
NLOChannel<MRSSM> gd_suLsuLdaggerd(std::string name, Flav flav,
                                   HardME<MRSSM> hard, bool quark,
                                   std::string option = {}) {
   return {.name = std::move(name),
           .flav = std::move(flav),
           .kernels = {{{Pqg, &MRSSM::matrixTree_ddbar_suLsuLdagger, quark},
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
           .kernels = {{{Pqg, &MRSSM::matrixTree_uubar_suLsuLdagger, true},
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

Channels sqLsqR(bool nlo, bool cc) {
   const std::string suffix = cc ? "+cc" : "";
   const std::string opt_suffix = cc ? "_cc" : "";
   if (!nlo) {
      return {
         uu_suLsuR("qq->sqLsqR" + suffix, qq(cc), "qq_sqLsqR" + opt_suffix)};
   }
   return {
      uu_suLsuR("qq->sqLsqR(+g)" + suffix, qq(cc), "qq_sqLsqR" + opt_suffix),
      // 5 flavours of g -> q qbar times the two beam orderings, as for the
      // quarks of the +cc list (cc only adds the antiquark entries)
      gu_suLsuRubar("gq->sqLsqRqbar" + suffix, gq(2 * 5, cc),
                    "gq_sqLsqRqbar" + opt_suffix)};
}

Channels suLsuLdagger(bool nlo) {
   const Flav uubar{{2, -2, 2}};
   const Flav ddbar{{1, -1, 2}, {3, -3, 2}, {4, -4, 2}, {5, -5, 2}};
   const Flav gg{{21, 21, 1}};
   if (!nlo) {
      return {uubar_suLsuLdagger("uubar->suLsuL*", uubar, "uubar_suLsuLdagger"),
              ddbar_suLsuLdagger("ddbar->suLsuL*", ddbar, "ddbar_suLsuLdagger"),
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
      gd_suLsuLdaggerd(
         "gq->suLsuL*q", {{21, 1, 2}, {21, 3, 2}, {21, 4, 2}, {21, 5, 2}},
         &MRSSM::matrixHard_gd_suLsuLdaggerd, true, "gq_suLsuLdaggerq"),
      gd_suLsuLdaggerd("gqbar->suLsuL*qbar",
                       {{21, -1, 2}, {21, -3, 2}, {21, -4, 2}, {21, -5, 2}},
                       &MRSSM::matrixHard_gdbar_suLsuLdaggerdbar, false,
                       "gqbar_suLsuLdaggerqbar"),
      gu_suLsuLdaggeru("gu->suLsuL*u", {{21, 2, 2}}, "gu_suLsuLdaggeru"),
      gubar};
}

Channels sqsqdagger(bool nlo) {
   // 4 (squark flavours) * 2 (pp symmetry) * 2 (L and R squarks)
   const Flav qqbar_other = qqbar(2 * 4 * 2);
   // 5 squark flavours * (L + R)
   const Flav gg{{21, 21, 2 * 5}};
   if (!nlo) {
      return {uubar_suLsuLdagger("qqbar->sqsq*", qqbar(4), "qqbar_sqsqdagger"),
              {.name = "qq'bar->sqsq'*",
               .flav = qqpbar(),
               .born = &MRSSM::matrixTree_udbar_suLsdLdagger,
               .option = "qqpbar_sqsqpdagger"},
              ddbar_suLsuLdagger("ddbar->sq'sq'*", qqbar_other,
                                 "qqbar_sqpsqpdagger"),
              gg_suLsuLdagger("gg->sqsq*", gg, "gg_sqsqdagger")};
   }
   return {
      uubar_suLsuLdagger("qqbar->sqsq*(+g)", qqbar(4), "qqbar_sqsqdagger"),
      {.name = "qq'bar->sqsq'*(+g)",
       .flav = qqpbar(),
       .born = &MRSSM::matrixTree_udbar_suLsdLdagger,
       .virt = &MRSSM::matrixVirt_udbar_suLsdLdagger,
       .soft = &MRSSM::matrixSoft_udbar_suLsdLdaggerg_finite,
       .kernels = {{{Pqq, &MRSSM::matrixTree_udbar_suLsdLdagger},
                    {Pqq, &MRSSM::matrixTree_udbar_suLsdLdagger}}},
       .hard = {.no_dr = &MRSSM::matrixHard_udbar_suLsdLdaggerg},
       .option = "qqpbar_sqsqpdagger"},
      ddbar_suLsuLdagger("qqbar->sq'sq'*(+g)", qqbar_other,
                         "qqbar_sqpsqpdagger"),
      gg_suLsuLdagger("gg->sqsq*(+g)", gg, "gg_sqsqdagger"),
      // initial-state permutation x L+R squarks x 4 squark flavours
      gd_suLsuLdaggerd("gq->sq'sq'*(+X)", gq(2 * 2 * 4, true),
                       &MRSSM::matrixHard_gd_suLsuLdaggerd, true,
                       "gq_sqpsqpdaggerq"),
      gu_suLsuLdaggeru("gq->sqsq*(+X)", gq(2 * 2, true), "gq_sqsqdaggerq"),
      // g q -> sq sq'* q' (Born q qbar', the gluon splitting into q' qbar'):
      // g u -> suL sdL* d, an on-shell gluino in s45 (u g -> suL gl, gl -> sdL*
      // d); initial-state permutation x L+R squarks x 4 flavours of q'
      {.name = "gq->sqsq'*(+X)+h.c.",
       .flav = gq(2 * 2 * 4, true),
       .kernels = {{{Pqg, &MRSSM::matrixTree_udbar_suLsdLdagger, true},
                    {Pgq, nullptr}}},
       .hard = {.no_dr = &MRSSM::matrixHard_gu_suLsdLdaggerd,
                .dr = &MRSSM::matrixHard_gu_suLsdLdaggerd_DR,
                .ds = &MRSSM::matrixHard_gu_suLsdLdaggerd_DS,
                .ds_res45 = &MRSSM::matrixHard_gu_suLsdLdaggerd_DS_res45},
       .option = "gq_sqsqpdaggerqp"}};
}

// Dirac gluino pair: the uubar and gu matrix elements serve all flavours
Channels glglbar(bool nlo) {
   if (!nlo) {
      return {{.name = "qqbar->gluglubar",
               .flav = qqbar(2),
               .born = &MRSSM::matrixTree_uubar_glglbar,
               .option = "qqbar_glglbar"},
              {.name = "gg->gluglubar",
               .flav = {{21, 21, 1}},
               .born = &MRSSM::matrixTree_gg_glglbar,
               .option = "gg_glglbar"}};
   }
   return {{.name = "qqbar->glglbar(+g)",
            .flav = qqbar(2),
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
            .flav = gq(2, true),
            .kernels = {{{Pqg, &MRSSM::matrixTree_uubar_glglbar, true},
                         {Pgq, &MRSSM::matrixTree_gg_glglbar}}},
            .hard = {.no_dr = &MRSSM::matrixHard_gu_glglbaru,
                     .dr = &MRSSM::matrixHard_gu_glglbaru_DR,
                     .ds = &MRSSM::matrixHard_gu_glglbaru_DS,
                     .ds_res35 = &MRSSM::matrixHard_gu_glglbaru_DS_res35,
                     .ds_res45 = &MRSSM::matrixHard_gu_glglbaru_DS_res45},
            .option = "gq_glglbarq"}};
}

} // namespace

std::vector<NLOChannel<MRSSM>> mrssm_squark_gluino_lo() {
   // u g -> suL glbar serves suR gl and the charge conjugates; both beam
   // orderings
   Flav q, qbar;
   for (int i = 1; i <= 5; ++i) {
      q.push_back({i, 21, 2});
      qbar.push_back({-i, 21, 2});
   }
   auto ch = [](std::string name, Flav flav) {
      return NLOChannel<MRSSM>{.name = std::move(name),
                               .flav = std::move(flav),
                               .born = &MRSSM::matrixTree_ug_suLglbar};
   };
   return {ch("qg->sqLglbar", q), ch("qg->sqRgl", q),
           ch("qbarg->sqLdaggergl", qbar), ch("qbarg->sqRdaggerglbar", qbar)};
}

std::vector<NLOChannel<MRSSM>> mrssm_channels(MRSSMPairProcess p, bool nlo) {
   switch (p) {
   case MRSSMPairProcess::suLsuR:
      return suLsuR(nlo);
   case MRSSMPairProcess::sqLsqR:
      return sqLsqR(nlo, false);
   case MRSSMPairProcess::sqLsqR_w_cc:
      return sqLsqR(nlo, true);
   case MRSSMPairProcess::suLsuLdagger:
      return suLsuLdagger(nlo);
   case MRSSMPairProcess::sqsqdagger:
      return sqsqdagger(nlo);
   case MRSSMPairProcess::glglbar:
      return glglbar(nlo);
   }
   throw std::logic_error("unknown MRSSM pair production process");
}

SquarkGluinoMEs<MRSSM> mrssm_squark_gluino_mes() {
   return {
      .born = &MRSSM::matrixTree_ug_suLglbar,
      .virt = &MRSSM::matrixVirt_ug_suLglbar,
      .soft = &MRSSM::matrixSoft_ug_suLglbarg_finite,
      .hard_qg = &MRSSM::matrixHard_ug_suLglbarg,
      .gg = {.no_dr = &MRSSM::matrixHard_gg_suLglbarubar,
             .ds = &MRSSM::matrixHard_gg_suLglbarubar_DS,
             .ds_res45 = &MRSSM::matrixHard_gg_suLglbarubar_DS_res45,
             .ds_gl = &MRSSM::matrixHard_gg_suLglbarubar_DSgl,
             .ds_gl_res35 = &MRSSM::matrixHard_gg_suLglbarubar_DSgl_res35},
      .qqbar = {.no_dr = &MRSSM::matrixHard_uubar_suLglbarubar,
                .dr = &MRSSM::matrixHard_uubar_suLglbarubar_DR,
                .ds = &MRSSM::matrixHard_uubar_suLglbarubar_DS,
                .ds_res45 = &MRSSM::matrixHard_uubar_suLglbarubar_DS_res45,
                .dr_gl = &MRSSM::matrixHard_uubar_suLglbarubar_DRgl,
                .ds_gl = &MRSSM::matrixHard_uubar_suLglbarubar_DSgl,
                .ds_gl_res35 =
                   &MRSSM::matrixHard_uubar_suLglbarubar_DSgl_res35},
      .qpqpbar = {.no_dr = &MRSSM::matrixHard_ddbar_suLglbarubar,
                  .dr = &MRSSM::matrixHard_ddbar_suLglbarubar_DR,
                  .ds = &MRSSM::matrixHard_ddbar_suLglbarubar_DS,
                  .ds_res45 = &MRSSM::matrixHard_ddbar_suLglbarubar_DS_res45,
                  .dr_gl = &MRSSM::matrixHard_ddbar_suLglbarubar_DRgl,
                  .ds_gl = &MRSSM::matrixHard_ddbar_suLglbarubar_DSgl,
                  .ds_gl_res35 =
                     &MRSSM::matrixHard_ddbar_suLglbarubar_DSgl_res35},
      .qq = {.no_dr = &MRSSM::matrixHard_uu_suLglbaru,
             .dr = &MRSSM::matrixHard_uu_suLglbaru_DR,
             .ds = &MRSSM::matrixHard_uu_suLglbaru_DS,
             .ds_res45 = &MRSSM::matrixHard_uu_suLglbaru_DS_res45},
      .qqp = {.no_dr = &MRSSM::matrixHard_ud_suLglbard,
              .dr = &MRSSM::matrixHard_ud_suLglbard_DR,
              .ds = &MRSSM::matrixHard_ud_suLglbard_DS,
              .ds_res45 = &MRSSM::matrixHard_ud_suLglbard_DS_res45},
      .qqpbar = {.no_dr = &MRSSM::matrixHard_udbar_suLglbardbar,
                 .dr = &MRSSM::matrixHard_udbar_suLglbardbar_DR,
                 .ds = &MRSSM::matrixHard_udbar_suLglbardbar_DS,
                 .ds_res45 = &MRSSM::matrixHard_udbar_suLglbardbar_DS_res45}};
}
