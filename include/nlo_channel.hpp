#ifndef NLO_CHANNEL_H_
#define NLO_CHANNEL_H_

// A partonic channel at LO or NLO as data: its flavour weights and matrix
// elements, and the function that integrates it. Processes then are lists of
// channels (see src/models/MSSM/channels.cpp).

#include "XSections/XSection.hpp"
#include "XSections/XSection_Dipoles.hpp"
#include "XSections/XSection_HnonC.hpp"
#include "XSections/XSection_SC.hpp"
#include "XSections/XSection_Tree.hpp"
#include "XSections/XSection_Virt.hpp"
#include "splitting_kernels.hpp"
#include "utils.hpp"

#include <array>
#include <cstddef>
#include <functional>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

template <class Model>
using BornME = double (Model::*)(double, double, double, int) const;
template <class Model>
using VirtME = double (Model::*)(double, double, double, double, int, int, double) const;
template <class Model>
using SoftME = double (Model::*)(double, double, double, double, double) const;
template <class Model>
using HardME = double (Model::*)(double, DiagramSubtraction::Momenta const&) const;
template <class Model>
using Resonances = std::vector<std::pair<int, HardME<Model>>>;

// diagram subtraction of an on-shell intermediate particle (mass, width) that
// decays into a final-state particle of mass final_mass and the emitted parton;
// none (DR) if it can't be on shell or the width is negative
template <class Model>
std::optional<DiagramSubtraction> diagram_subtraction(
   Model const& model, double mass, double width, double final_mass, Resonances<Model> const& resonances)
{
   if (mass <= final_mass || width < 0) {
      return std::nullopt;
   }
   DiagramSubtraction ds {mass, width, {}};
   for (auto const& [particle, numerator] : resonances) {
      ds.resonances.push_back(
         {particle, [&model, f = numerator](double alphas, DiagramSubtraction::Momenta const& p) {
             return (model.*f)(alphas, p);
          }});
   }
   return ds;
}

// the hard matrix elements of a channel: all diagrams (no_dr) and, if an
// intermediate particle can go on shell, diagram removal (dr) and subtraction
// (ds, with the numerators of the subtraction terms of the resonances in s35
// and s45). Squark + gluino has two possible resonances: dr, ds, ds_res45 for
// an on-shell squark (in s45), dr_gl, ds_gl, ds_gl_res35 for an on-shell gluino
// (in s35)
template <class Model>
struct HardMEs {
   HardME<Model> no_dr {};
   HardME<Model> dr {}, ds {}, ds_res35 {}, ds_res45 {};
   HardME<Model> dr_gl{}, ds_gl{}, ds_gl_res35{};
};

/// chooses the hard matrix element and the diagram subtraction of a channel
template <class Model>
using HardSelection =
   std::function<std::pair<HardME<Model>, std::optional<DiagramSubtraction>>(
      HardMEs<Model> const &)>;

// the intermediate particle that can go on shell in the real emission: its
// mass and width, and the mass of the final-state particle it decays into
struct Resonance {
   double mass;
   double width; ///< < 0: diagram removal
   double final_mass;
};

// collinear splitting of an initial-state parton and the Born it factorises
// onto (born == nullptr: no collinear singularity on that leg). A struct, not
// std::pair: g++ 16 rejects braced std::pair elements in the large channel
// initialiser lists ("~__pair_base() is private")
template <class Model> struct CollinearKernel {
   SplittingKernel kernel{};
   BornME<Model> born{};
   /// the splitting parton and the other one are the incoming partons of the
   /// Born matrix element in the opposite order, e.g. for g u -> ... u with
   /// g -> ubar and the Born u ubar -> .... Needed only for dipoles: the
   /// integral over the phase space doesn't depend on it
   bool swapped = false;
};

// a partonic channel: with a Born (born, virt, soft set) or real emission only
template <class Model>
struct NLOChannel {
   std::string name; ///< in the output
   std::vector<std::array<int, 3>> flav;
   BornME<Model> born {};
   VirtME<Model> virt {};
   SoftME<Model> soft {};
   /// collinear splittings of the two initial-state partons, each with the
   /// Born it factorises onto (none: no collinear singularity on that leg)
   std::array<CollinearKernel<Model>, 2> kernels{};
   HardMEs<Model> hard {};
   std::string option{}; ///< the name of --subprocess (empty: name)

   std::string const &subprocess() const {
      return option.empty() ? name : option;
   }
   /// with a soft or collinear part (S+HC); without, the channel is real
   /// emission only and finite
   bool has_soft_collinear() const {
      return born != nullptr || kernels[0].born || kernels[1].born;
   }
};

struct ChannelSettings {
   XSectionParameters const& parameters;
   double dS, dC;
   double dS0; ///< dS for parts that are regular for dS -> 0 (the threshold isn't allowed)
   int born_precision, virt_precision, sc_precision, hard_precision;
   int born_verbosity, virt_verbosity, sc_verbosity, hard_verbosity;
   bool enable_born, enable_virt, enable_sc, enable_hard;
   IRMethod ir_method = IRMethod::Slicing;
};

// the hard matrix element and the diagram subtraction of a channel: DR or DS
// if the resonance can be on shell (DS for a width >= 0). The limits of the
// cross section from both sides of mass = final_mass differ with DR; exactly
// there DR is used, as above it. DS has nothing to subtract there: all diagrams
template <class Model>
std::pair<HardME<Model>, std::optional<DiagramSubtraction>> select_hard(
   Model const& model, HardMEs<Model> const& h, Resonance const& res)
{
   const bool on_shell = res.mass > res.final_mass;
   const bool dr_at_threshold =
      res.mass == res.final_mass && res.width < 0 && h.dr;
   if (!h.ds || !(on_shell || dr_at_threshold)) {
      return {h.no_dr, std::nullopt};
   }
   if (res.width < 0) {
      if (!h.dr) {
         throw std::runtime_error(
            "diagram removal isn't available for this channel: use scheme = DS "
            "(diagram subtraction)");
      }
      return {h.dr, std::nullopt};
   }
   Resonances<Model> resonances;
   if (h.ds_res35) {
      resonances.push_back({2, h.ds_res35});
   }
   if (h.ds_res45) {
      resonances.push_back({3, h.ds_res45});
   }
   return {h.ds, diagram_subtraction(model, res.mass, res.width, res.final_mass, resonances)};
}

template <class Model>
DipoleProcess dipole_process(
   Model const &model, NLOChannel<Model> const &ch, double m3, double m4,
   std::pair<HardME<Model>, std::optional<DiagramSubtraction>> hard);

// integrates a channel with final-state masses m3 and m4: the Born only at LO,
// all parts at NLO; select_hard_me chooses the hard matrix element.
// accuracy_scale > 0: absolute accuracy of the hard part, in units of the
// relative one, for channels without a Born (see XSection_HnonC::integrate)
template <class Model>
ChannelResult integrate_channel(Model const &model, double m3, double m4,
                                HardSelection<Model> const &select_hard_me,
                                NLOChannel<Model> const &ch,
                                ChannelSettings const &s, bool nlo,
                                double accuracy_scale = 0.) {
   using Born = std::function<double(double, double, double, int)>;
   auto bind_born = [&model](BornME<Model> f) -> std::optional<Born> {
      if (!f) {
         return std::nullopt;
      }
      return Born(std::bind_front(f, &model));
   };
   ChannelResult chan;
   chan.channel_name = ch.name;
   const std::size_t n_variations = s.parameters.pdf_tables.size() - 1;
   chan.b_variations.assign(n_variations, 0.);
   chan.corrections_variations.assign(n_variations, 0.);
   auto add_corrections = [&chan](XSection const &part) {
      for (std::size_t k = 0; k < chan.corrections_variations.size(); ++k) {
         chan.corrections_variations[k] += part.variations()[k];
      }
   };
   if (ch.born && s.enable_born) {
      XSection_Tree tree(s.parameters, m3, m4, *bind_born(ch.born), ch.flav, s.born_precision, s.born_verbosity);
      chan.b = tree.integrate();
      chan.b_variations = tree.variations();
   }
   if (!nlo) {
      return chan;
   }
   if (s.ir_method == IRMethod::Dipoles) {
      // the parts of slicing have these counterparts: virtual + I, K + P, real
      // emission - dipoles
      chan.ir_method = s.ir_method;
      const DipoleProcess process =
         dipole_process(model, ch, m3, m4, select_hard_me(ch.hard));
      auto integrator = [&](int precision, int verbosity) {
         return XSection_Dipoles(s.parameters, m3, m4, process, ch.flav,
                                 precision, verbosity);
      };
      if (ch.born && s.enable_virt) {
         auto virt = integrator(s.virt_precision, s.virt_verbosity);
         chan.v = virt.integrate_virtual();
         add_corrections(virt);
      }
      if (s.enable_sc) {
         auto collinear = integrator(s.sc_precision, s.sc_verbosity);
         chan.s = collinear.integrate_collinear();
         add_corrections(collinear);
      }
      if (s.enable_hard) {
         // accuracy relative to the largest part of the channel, or for
         // channels without a Born to that of the total, if it is larger
         double reference = std::max(accuracy_scale, std::abs(chan.b[0]));
         for (auto const &part : {chan.v, chan.s}) {
            reference = std::max(reference, part ? std::abs((*part)[0]) : 0.);
         }
         auto real = integrator(s.hard_precision, s.hard_verbosity);
         chan.h = real.integrate_real(reference);
         add_corrections(real);
      }
      return chan;
   }
   if (ch.virt && s.enable_virt) {
      XSection_Virt virt(s.parameters, m3, m4, std::bind_front(ch.virt, &model),
                         ch.flav, s.virt_precision, s.virt_verbosity);
      chan.v = virt.integrate();
      add_corrections(virt);
   }
   // with a Born: soft and collinear; without: the collinear subtraction only
   // (a leg without a Born gets Pqg without a Born: XSection_SC integrates the
   // diagonal kernels Pqq and Pgg even then)
   const bool has_born = ch.born != nullptr;
   if (ch.has_soft_collinear() && s.enable_sc) {
      std::optional<std::function<double(double, double, double, double, double)>> soft;
      if (ch.soft) {
         soft = std::bind_front(ch.soft, &model);
      }
      auto kernel = [&](int leg) {
         auto const &[k, b, swapped] = ch.kernels[leg];
         return std::make_pair(b ? k : SplittingKernel::Pqg, bind_born(b));
      };
      XSection_SC sc(s.parameters, m3, m4, soft, has_born ? s.dS : 0., s.dC, ch.flav, {{kernel(0), kernel(1)}},
                     s.sc_precision, s.sc_verbosity);
      chan.s = sc.integrate();
      add_corrections(sc);
   }
   if (s.enable_hard) {
      auto [f, ds] = select_hard_me(ch.hard);
      XSection_HnonC hc(s.parameters, m3, m4, std::bind_front(f, &model),
                        has_born ? s.dS : s.dS0, s.dC, ch.flav,
                        s.hard_precision, s.hard_verbosity, ds);
      chan.h = hc.integrate(chan.s, accuracy_scale);
      add_corrections(hc);
   }
   return chan;
}

#include "correlated_borns.hpp" // dipole_process

#endif // NLO_CHANNEL_H_
