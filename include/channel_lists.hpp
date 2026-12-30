#ifndef CHANNEL_LISTS_H_
#define CHANNEL_LISTS_H_

// Channel lists shared by models: squark + gluino at NLO (MRSSM, MSSM) and
// sgluon pairs at LO and NLO (the simplified model, sigma_O in the MRSSM). The
// models supply the matrix elements.

#include "nlo_channel.hpp"

#include <array>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// hard matrix elements of a squark-gluino channel in the schemes of
// generate_hard.wl: all diagrams, and DR/DS for an on-shell squark (in s45,
// decaying into the gluino p[3]) or an on-shell gluino (in s35, decaying into
// the squark p[2]); DS null if the channel has no such resonance, DR null if
// it isn't generated (gg: FORM fails in the physical polarization sums)
template <class Model> struct SquarkGluinoHard {
   HardME<Model> no_dr;
   HardME<Model> dr{}, ds{}, ds_res45{};
   HardME<Model> dr_gl{}, ds_gl{}, ds_gl_res35{};

   HardMEs<Model> mes() const {
      return {.no_dr = no_dr,
              .dr = dr,
              .ds = ds,
              .ds_res45 = ds_res45,
              .dr_gl = dr_gl,
              .ds_gl = ds_gl,
              .ds_gl_res35 = ds_gl_res35};
   }
};

// the matrix elements of squark + gluino production at NLO: those of
// u g -> suL glbar (MRSSM) or u g -> suL gl (MSSM) and of the channels without
// a Born
template <class Model> struct SquarkGluinoMEs {
   BornME<Model> born;
   VirtME<Model> virt;
   SoftME<Model> soft;
   HardME<Model> hard_qg;
   SquarkGluinoHard<Model> gg, qqbar, qpqpbar, qq, qqp, qqpbar;
};

// the hard matrix element and the diagram subtraction of a squark-gluino
// channel for the masses: the heavier of the squark and the gluino can be on
// shell, DS for a width >= 0
template <class Model, class Parameters>
std::pair<HardME<Model>, std::optional<DiagramSubtraction>>
squark_gluino_hard(Model const &model, Parameters const &params,
                   HardMEs<Model> const &h) {
   using Result = std::pair<HardME<Model>, std::optional<DiagramSubtraction>>;
   auto dr = [](HardME<Model> f) {
      if (!f) {
         throw std::runtime_error(
            "diagram removal isn't available for this channel: use "
            "scheme = DS (diagram subtraction)");
      }
      return Result{f, std::nullopt};
   };
   if (params.MassSq > params.MassGlu && h.ds) {
      if (params.WidthSq < 0) {
         return dr(h.dr);
      }
      return {h.ds, diagram_subtraction(model, params.MassSq, params.WidthSq,
                                        params.MassGlu, {{3, h.ds_res45}})};
   }
   if (params.MassGlu > params.MassSq && h.ds_gl) {
      if (params.WidthGlu < 0) {
         return dr(h.dr_gl);
      }
      return {h.ds_gl,
              diagram_subtraction(model, params.MassGlu, params.WidthGlu,
                                  params.MassSq, {{2, h.ds_gl_res35}})};
   }
   return {h.no_dr, std::nullopt};
}

// squark (particle 3) + gluino (particle 4) at NLO. The matrix elements are
// those of u g -> suL glbar (+X) (suL gl in the MSSM); u g -> suR gl has the
// same (factor 2 = nLR in the flavour weights). The charge-conjugate processes
// have the same matrix elements but antiquarks for quarks in the initial state:
// their own flavour entries, except for q qbar (and g g), where CP maps the
// conjugate onto the same initial state with the beams swapped. A factor 2 for
// the swapped beams where the two partons differ. The final state has the
// squarks of the first nsq flavours d, u, s, c, b, the initial state all five
// quark flavours.
template <class Model>
std::vector<NLOChannel<Model>>
squark_gluino_channels(SquarkGluinoMEs<Model> const &m, int nsq) {
   using Flav = std::vector<std::array<int, 3>>;
   constexpr int nLR = 2;
   constexpr auto Pqq = SplittingKernel::Pqq;
   constexpr auto Pgg = SplittingKernel::Pgg;
   constexpr auto Pqg = SplittingKernel::Pqg;
   constexpr auto Pgq = SplittingKernel::Pgq;
   Flav qg, qqbar, qpqpbar, qq, qqp, qqpbar;
   constexpr int n_quarks = 5;
   for (int i = 1; i <= n_quarks; ++i) {
      // a squark of one of the other flavours
      if (const int n_other = i <= nsq ? nsq - 1 : nsq; n_other > 0) {
         qpqpbar.push_back({i, -i, n_other * 2 * 2 * nLR});
      }
   }
   // the squark has the flavour i
   for (int i = 1; i <= nsq; ++i) {
      qg.push_back({i, 21, 2 * nLR});
      qg.push_back({-i, 21, 2 * nLR});
      qqbar.push_back({i, -i, 2 * 2 * nLR});
      qq.push_back({i, i, nLR});
      qq.push_back({-i, -i, nLR});
      for (int j = 1; j <= n_quarks; ++j) {
         if (i != j) {
            qqp.push_back({i, j, 2 * nLR});
            qqp.push_back({-i, -j, 2 * nLR});
            qqpbar.push_back({i, -j, 2 * nLR});
            qqpbar.push_back({-i, j, 2 * nLR});
         }
      }
   }
   // a channel without a Born, with the collinear splittings on its legs
   auto real = [&](std::string name, Flav flav,
                   std::optional<SplittingKernel> k1,
                   std::optional<SplittingKernel> k2,
                   SquarkGluinoHard<Model> const &hard, std::string option) {
      auto leg = [&](std::optional<SplittingKernel> k) {
         return k ? CollinearKernel<Model>{*k, m.born}
                  : CollinearKernel<Model>{Pqg, BornME<Model>{}};
      };
      return NLOChannel<Model>{.name = std::move(name),
                               .flav = std::move(flav),
                               .kernels = {{leg(k1), leg(k2)}},
                               .hard = hard.mes(),
                               .option = std::move(option)};
   };
   return {
      // q g -> sq gl (+g)
      {.name = "qg->sqgl(+g)",
       .flav = qg,
       .born = m.born,
       .virt = m.virt,
       .soft = m.soft,
       .kernels = {{{Pqq, m.born}, {Pgg, m.born}}},
       .hard = {.no_dr = m.hard_qg},
       .option = "qg_sqgl"},
      // g g -> sq gl qbar: either gluon splits into the quark of the Born
      real("gg->sqglqbar", {{21, 21, nsq * 2 * nLR}}, Pqg, Pqg, m.gg,
           "gg_sqglqbar"),
      // q qbar -> sq gl qbar (the squark of the flavour of q): the antiquark
      // emits the gluon of the Born
      real("qqbar->sqglqbar", qqbar, std::nullopt, Pgq, m.qqbar,
           "qqbar_sqglqbar"),
      // q' qbar' -> sq gl qbar with a squark of another flavour: no collinear
      // singularity
      real("q'q'bar->sqglqbar", qpqpbar, std::nullopt, std::nullopt, m.qpqpbar,
           "qpqpbar_sqglqbar"),
      // q q -> sq gl q: either quark emits the gluon of the Born
      real("qq->sqglq", qq, Pgq, Pgq, m.qq, "qq_sqglq"),
      // q q' -> sq gl q' and q qbar' -> sq gl qbar' (q != q', the squark of the
      // flavour of q): q' (qbar') emits the gluon of the Born
      real("qq'->sqglq'", qqp, std::nullopt, Pgq, m.qqp, "qqp_sqglqp"),
      real("qq'bar->sqglq'bar", qqpbar, std::nullopt, Pgq, m.qqpbar,
           "qqpbar_sqglqpbar"),
   };
}

// the matrix elements of sgluon pair production at NLO (the simplified model,
// and the pseudoscalar sgluon sigma_O in the MRSSM): q qbar and g g with a
// Born, g q and g qbar without; they contain the factor 1/2 of the identical
// sgluons
template <class Model> struct SgluonPairMEs {
   BornME<Model> born_qqbar;
   BornME<Model> born_gg;
   VirtME<Model> virt_qqbar{};
   VirtME<Model> virt_gg{};
   SoftME<Model> soft_qqbar{};
   SoftME<Model> soft_gg{};
   HardME<Model> hard_qqbar{}, hard_gg{}, hard_gq{}, hard_gqbar{};
};

// sgluon pair production at NLO (nlo) or LO (the Born channels, with their LO
// names)
template <class Model>
std::vector<NLOChannel<Model>>
sgluon_pair_channels(SgluonPairMEs<Model> const &m, bool nlo) {
   using Flav = std::vector<std::array<int, 3>>;
   constexpr auto Pqq = SplittingKernel::Pqq;
   constexpr auto Pgg = SplittingKernel::Pgg;
   constexpr auto Pqg = SplittingKernel::Pqg;
   constexpr auto Pgq = SplittingKernel::Pgq;
   Flav qqbar, gq, gqbar;
   for (int i : {1, 2, 3, 4, 5}) {
      qqbar.push_back({i, -i, 2});
      gq.push_back({21, i, 2});
      gqbar.push_back({21, -i, 2});
   }
   const Flav gg{{21, 21, 1}};
   if (!nlo) {
      return {
         {.name = "qqbar->OO",
          .flav = qqbar,
          .born = m.born_qqbar,
          .option = "qqbar_OO"},
         {.name = "gg->OO", .flav = gg, .born = m.born_gg, .option = "gg_OO"}};
   }
   // g q and g qbar: collinear q -> g from the gluon (Born q qbar) and g from
   // the quark (Born g g)
   const std::array<CollinearKernel<Model>, 2> gq_kernels{
      {{Pqg, m.born_qqbar}, {Pgq, m.born_gg}}};
   return {
      {.name = "qqbar->OO(+g)",
       .flav = qqbar,
       .born = m.born_qqbar,
       .virt = m.virt_qqbar,
       .soft = m.soft_qqbar,
       .kernels = {{{Pqq, m.born_qqbar}, {Pqq, m.born_qqbar}}},
       .hard = {.no_dr = m.hard_qqbar},
       .option = "qqbar_OO"},
      {.name = "gg->OO(+g)",
       .flav = gg,
       .born = m.born_gg,
       .virt = m.virt_gg,
       .soft = m.soft_gg,
       .kernels = {{{Pgg, m.born_gg}, {Pgg, m.born_gg}}},
       .hard = {.no_dr = m.hard_gg},
       .option = "gg_OO"},
      {.name = "gq->OOq",
       .flav = gq,
       .kernels = gq_kernels,
       .hard = {.no_dr = m.hard_gq},
       .option = "gq_OOq"},
      {.name = "gqbar->OOqbar",
       .flav = gqbar,
       .kernels = gq_kernels,
       .hard = {.no_dr = m.hard_gqbar},
       .option = "gqbar_OOqbar"},
   };
}

#endif // CHANNEL_LISTS_H_
