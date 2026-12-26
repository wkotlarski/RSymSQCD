#ifndef CHANNEL_LISTS_H_
#define CHANNEL_LISTS_H_

// Channel lists shared by models: squark + gluino at NLO (MRSSM, MSSM) and
// sgluon pairs at LO and NLO (the simplified model, sigma_O in the MRSSM). The
// models supply the matrix elements.

#include "constants.hpp"
#include "models/sgluon_pair_correlations.hpp"
#include "nlo_channel.hpp"

#include <array>
#include <functional>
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
      return {no_dr, dr, ds, nullptr, ds_res45, dr_gl, ds_gl, ds_gl_res35};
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
// the swapped beams where the two partons differ.
template <class Model>
std::vector<NLOChannel<Model>>
squark_gluino_channels(SquarkGluinoMEs<Model> const &m) {
   using Flav = std::vector<std::array<int, 3>>;
   constexpr int nLR = 2;
   constexpr auto Pqq = SplittingKernel::Pqq;
   constexpr auto Pgg = SplittingKernel::Pgg;
   constexpr auto Pqg = SplittingKernel::Pqg;
   constexpr auto Pgq = SplittingKernel::Pgq;
   Flav qg, qqbar, qpqpbar, qq, qqp, qqpbar;
   for (int i : {1, 2, 3, 4, 5}) {
      qg.push_back({i, 21, 2 * nLR});
      qg.push_back({-i, 21, 2 * nLR});
      qqbar.push_back({i, -i, 2 * 2 * nLR});
      // a squark of one of the 4 other flavours
      qpqpbar.push_back({i, -i, 4 * 2 * 2 * nLR});
      qq.push_back({i, i, nLR});
      qq.push_back({-i, -i, nLR});
   }
   for (int i : {1, 2, 3, 4, 5}) {
      for (int j : {1, 2, 3, 4, 5}) {
         if (i != j) {
            qqp.push_back({i, j, 2 * nLR});
            qqp.push_back({-i, -j, 2 * nLR});
         }
      }
   }
   for (int i : {1, 2, 3, 4, 5}) {
      for (int j : {1, 2, 3, 4, 5}) {
         if (i != j) {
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
      return NLOChannel<Model>{
         std::move(name), std::move(flav),      nullptr,    nullptr,
         nullptr,         {{leg(k1), leg(k2)}}, hard.mes(), std::move(option)};
   };
   return {
      // q g -> sq gl (+g)
      {"qg->sqgl(+g)",
       qg,
       m.born,
       m.virt,
       m.soft,
       {{{Pqq, m.born}, {Pgg, m.born}}},
       {m.hard_qg},
       "qg_sqgl"},
      // g g -> sq gl qbar: either gluon splits into the quark of the Born
      real("gg->sqglqbar", {{21, 21, 5 * 2 * nLR}}, Pqg, Pqg, m.gg,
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

/// a channel of sgluon pair production (mass m) for Catani-Seymour subtraction.
/// splittings: of the two incoming partons; a splitting into a gluon has the
/// Born g g behind it, one into a quark q qbar. virt: null for channels without
/// a Born
template <class Model>
DipoleProcess
sgluon_pair_dipoles(Model const &model, double m,
                    SgluonPairMEs<Model> const &mes,
                    std::array<catani_seymour::InitialSplitting, 2> splittings,
                    HardME<Model> real, VirtME<Model> virt) {
   using namespace catani_seymour;
   const double m2 = m * m;
   auto born = [&](bool gluons) {
      const ColouredParton in = gluons ? ColouredParton{PartonType::Gluon, CA}
                                       : ColouredParton{PartonType::Quark, CF};
      CorrelatedBorn b{
         {in, in},
         std::bind_front(gluons ? mes.born_gg : mes.born_qqbar, &model),
         {}};
      if (gluons) {
         b.correlators = [m2](double s, double T) {
            return sgluon_pair::gg_correlators(s, T, m2);
         };
         b.polarisation = [m2](auto const &p, int leg, auto const &e) {
            return sgluon_pair::gg_polarisation(p, leg, e, m2);
         };
      } else {
         b.correlators = [](double, double) {
            return sgluon_pair::qqbar_correlators();
         };
      }
      return b;
   };
   const ColouredParton O{PartonType::MassiveScalar, CA, m2};
   DipoleProcess p{{O, O}, {}, {}, std::bind_front(real, &model), {}};
   for (int leg : {0, 1}) {
      p.splittings[leg] = DipoleProcess::Splitting{
         splittings[leg], born(is_spin_correlated(splittings[leg]))};
   }
   if (virt) {
      p.virt = std::bind_front(virt, &model);
      p.born = p.splittings[0]->born;
   }
   return p;
}

// sgluon pair production at NLO (nlo) or LO (the Born channels, with their LO
// names)
template <class Model>
std::vector<NLOChannel<Model>>
sgluon_pair_channels(SgluonPairMEs<Model> const &m, bool nlo, double mass) {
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
      return {{"qqbar->OO",
               qqbar,
               m.born_qqbar,
               nullptr,
               nullptr,
               {},
               {},
               "qqbar_OO"},
              {"gg->OO", gg, m.born_gg, nullptr, nullptr, {}, {}, "gg_OO"}};
   }
   // g q and g qbar: collinear q -> g from the gluon (Born q qbar) and g from
   // the quark (Born g g)
   const std::array<CollinearKernel<Model>, 2> gq_kernels{
      {{Pqg, m.born_qqbar}, {Pgq, m.born_gg}}};
   using Splitting = catani_seymour::InitialSplitting;
   auto dipoles = [&](Splitting a, Splitting b, HardME<Model> real,
                      VirtME<Model> virt = nullptr) {
      return [=](Model const &model) {
         return sgluon_pair_dipoles(model, mass, m, {a, b}, real, virt);
      };
   };
   return {
      {"qqbar->OO(+g)",
       qqbar,
       m.born_qqbar,
       m.virt_qqbar,
       m.soft_qqbar,
       {{{Pqq, m.born_qqbar}, {Pqq, m.born_qqbar}}},
       {m.hard_qqbar},
       "qqbar_OO",
       dipoles(Splitting::QuarkToQuark, Splitting::QuarkToQuark, m.hard_qqbar,
               m.virt_qqbar)},
      {"gg->OO(+g)",
       gg,
       m.born_gg,
       m.virt_gg,
       m.soft_gg,
       {{{Pgg, m.born_gg}, {Pgg, m.born_gg}}},
       {m.hard_gg},
       "gg_OO",
       dipoles(Splitting::GluonToGluon, Splitting::GluonToGluon, m.hard_gg,
               m.virt_gg)},
      {"gq->OOq",
       gq,
       nullptr,
       nullptr,
       nullptr,
       gq_kernels,
       {m.hard_gq},
       "gq_OOq",
       dipoles(Splitting::GluonToQuark, Splitting::QuarkToGluon, m.hard_gq)},
      {"gqbar->OOqbar",
       gqbar,
       nullptr,
       nullptr,
       nullptr,
       gq_kernels,
       {m.hard_gqbar},
       "gqbar_OOqbar",
       dipoles(Splitting::GluonToQuark, Splitting::QuarkToGluon, m.hard_gqbar)},
   };
}

#endif // CHANNEL_LISTS_H_
