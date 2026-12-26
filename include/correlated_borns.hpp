#ifndef CORRELATED_BORNS_HPP
#define CORRELATED_BORNS_HPP

// The colour- and spin-correlated Borns of the models, for Catani-Seymour
// subtraction, and the dipoles of a channel put together from them

#include "nlo_channel.hpp"

#include "constants.hpp"

#include <array>
#include <optional>
#include <stdexcept>
#include <vector>

/// {B, B <T1.T2>, B <T1.T3>}: (alpha_s, s, T, order in Dminus4)
template <class Model>
using CorrelatedME = std::array<double, 3> (Model::*)(double, double, double,
                                                      int) const;
/// asymmetry of an incoming gluon: (s, T, leg)
template <class Model>
using PolarisationME = double (Model::*)(double, double, int) const;

/// external particles by their colour and spin
enum class ParticleKind { Quark, Gluon, Squark, Gluino, Sgluon };

/// the functions written by generate_soft_eikonal.wl for a Born
template <class Model> struct CorrelatedBornMEs {
   BornME<Model> born;
   CorrelatedME<Model> correlated;
   PolarisationME<Model> polarisation; ///< null without incoming gluons
   std::array<ParticleKind, 4> particles;
};

/// all Borns of a model (src/models/<Model>/correlated_borns.cpp)
template <class Model>
std::vector<CorrelatedBornMEs<Model>> const &correlated_borns();

template <class Model>
CorrelatedBornMEs<Model> const &find_correlated_born(BornME<Model> born) {
   for (auto const &b : correlated_borns<Model>()) {
      if (b.born == born) {
         return b;
      }
   }
   throw std::logic_error("a Born without colour correlations");
}

inline catani_seymour::ColouredParton coloured_parton(ParticleKind kind,
                                                      double mass) {
   using catani_seymour::PartonType;
   switch (kind) {
   case ParticleKind::Quark:
      return {PartonType::Quark, CF};
   case ParticleKind::Gluon:
      return {PartonType::Gluon, CA};
   case ParticleKind::Squark:
      return {PartonType::MassiveScalar, CF, mass * mass};
   case ParticleKind::Gluino:
      return {PartonType::MassiveFermion, CA, mass * mass};
   case ParticleKind::Sgluon:
      return {PartonType::MassiveScalar, CA, mass * mass};
   }
   throw std::logic_error("unknown kind of particle");
}

/// The correlated Born for final-state masses m3, m4. swapped: the incoming
/// partons are those of the matrix element in the opposite order
template <class Model>
CorrelatedBorn correlated_born(Model const &model,
                               CorrelatedBornMEs<Model> const &me, double m3,
                               double m4, bool swapped) {
   std::array<catani_seymour::ColouredParton, 4> partons{
      coloured_parton(me.particles[0], 0.),
      coloured_parton(me.particles[1], 0.),
      coloured_parton(me.particles[2], m3),
      coloured_parton(me.particles[3], m4)};
   const double sum_m2 = m3 * m3 + m4 * m4;
   const int first = swapped ? 1 : 0;
   CorrelatedBorn b;
   b.incoming = {partons[first], partons[1 - first]};
   b.correlators = [&model, f = me.correlated, sum_m2, first,
                    partons](double alphas, double s, double T, int order) {
      const auto [B, c12, c13] =
         (model.*f)(alphas, s, first == 0 ? T : sum_m2 - s - T, order);
      // sum_l T_k.T_l = 0 for each k, T_k.T_k = C_k
      const double C1 = partons[0].T2 * B, C2 = partons[1].T2 * B,
                   C3 = partons[2].T2 * B, C4 = partons[3].T2 * B;
      const double c14 = -C1 - c12 - c13;
      const double c34 = c12 + 0.5 * (C1 + C2 - C3 - C4);
      const double c23 = -C3 - c13 - c34;
      const double c24 = -C2 - c12 - c23;
      ColourCorrelators c{B, c12, c34, {}};
      c.initial_final[first] = {c13, c14};
      c.initial_final[1 - first] = {c23, c24};
      return c;
   };
   if (me.polarisation) {
      b.asymmetry = [&model, f = me.polarisation, sum_m2,
                     first](double s, double T, int leg) {
         return first == 0 ? (model.*f)(s, T, leg)
                           : (model.*f)(s, sum_m2 - s - T, 1 - leg);
      };
   }
   return b;
}

inline catani_seymour::InitialSplitting initial_splitting(SplittingKernel k) {
   using catani_seymour::InitialSplitting;
   switch (k) {
   case SplittingKernel::Pqq:
      return InitialSplitting::QuarkToQuark;
   case SplittingKernel::Pgg:
      return InitialSplitting::GluonToGluon;
   case SplittingKernel::Pqg:
      return InitialSplitting::GluonToQuark;
   case SplittingKernel::Pgq:
      return InitialSplitting::QuarkToGluon;
   }
   throw std::logic_error("unknown splitting");
}

/// the matrix elements and dipoles of a channel; hard: the real-emission
/// matrix element for the masses and the scheme (select_hard)
template <class Model>
DipoleProcess dipole_process(
   Model const &model, NLOChannel<Model> const &ch, double m3, double m4,
   std::pair<HardME<Model>, std::optional<DiagramSubtraction>> hard) {
   DipoleProcess p;
   p.real = std::bind_front(hard.first, &model);
   p.diagram_subtraction = std::move(hard.second);
   auto born = [&](BornME<Model> f, bool swapped) {
      auto const &me = find_correlated_born(f);
      p.final_state = {coloured_parton(me.particles[2], m3),
                       coloured_parton(me.particles[3], m4)};
      return correlated_born(model, me, m3, m4, swapped);
   };
   if (ch.born) {
      p.born = born(ch.born, false);
      p.virt = std::bind_front(ch.virt, &model);
   }
   for (int leg : {0, 1}) {
      if (auto const &k = ch.kernels[leg]; k.born) {
         p.splittings[leg] = DipoleProcess::Splitting{
            initial_splitting(k.kernel), born(k.born, k.swapped)};
      }
   }
   return p;
}

#endif // CORRELATED_BORNS_HPP
