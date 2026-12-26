#ifndef CATANI_SEYMOUR_DIPOLES_HPP
#define CATANI_SEYMOUR_DIPOLES_HPP

// Unintegrated Catani-Seymour dipoles in 4 dimensions, for the emission of a
// massless parton by massive or massless final-state and massless initial-state
// partons.
//
// [CS]   Catani, Seymour, hep-ph/9605323
// [CDST] Catani, Dittmaier, Seymour, Trocsanyi, hep-ph/0201036
//
// This module knows nothing about processes, models or the number of legs, and
// depends only on the C++17 standard library, so that other programs can use
// it. How RSymSQCD uses it: doc/catani_seymour.md.

#include <array>

namespace catani_seymour {

/// (E, px, py, pz); incoming momenta have positive energy, too
using Vec4 = std::array<double, 4>;

/// a parton: its momentum and squared mass. The mass is an input since p^2
/// loses digits for E >> m
struct Parton {
   Vec4 p;
   double m2{0.};
};

/// final-state emitter that radiates a gluon
enum class FinalEmitter {
   Fermion, ///< quark, gluino
   Scalar   ///< squark, sgluon
};

/// splitting of an incoming parton, a -> b + i, where b enters the Born
enum class InitialSplitting {
   QuarkToQuark, ///< q -> q g
   GluonToQuark, ///< g -> q qbar
   QuarkToGluon, ///< q -> g q
   GluonToGluon  ///< g -> g g
};

/// b is a gluon: the Born with a linearly polarised gluon is needed
constexpr bool is_spin_correlated(InitialSplitting s) {
   return s == InitialSplitting::QuarkToGluon ||
          s == InitialSplitting::GluonToGluon;
}

/// Colour factor of the splitting over T_b^2 (SU(3)). No factor for the change
/// of the parton entering the hard process is missing: the colour factors C_F
/// of q -> g q and T_R of g -> q qbar hold for a Born and a real emission that
/// are averaged over the colours of their own incoming partons
/// (T_R = C_F n_c(q)/n_c(g)), and the numbers of spin states are equal in 4
/// dimensions.
double colour_ratio(InitialSplitting);

/// A dipole at one phase-space point. With <T_k.T_l> the colour-correlated Born
/// at the mapped momenta, its contribution to the squared matrix element is
///
///    unpolarised <T_em.T_sp> + polarised <T_em.T_sp>(e),
///
/// with both matrix elements averaged over the spins and colours of their own
/// incoming partons (colour_ratio is included).
/// <...>(e) = 2 e_mu e_nu B^munu/(-g_munu B^munu) <...> is the Born with the
/// incoming gluon polarised along e, normalised such that its azimuthal average
/// is <...>.
struct Dipole {
   Vec4 emitter{}, spectator{}; ///< mapped momenta
   double x{1.}; ///< momentum fraction left to an incoming emitter or spectator
   double unpolarised{0.};
   double polarised{0.}; ///< 0 unless is_spin_correlated
   Vec4 e{};             ///< e^2 = -1, orthogonal to the emitter's momentum
};

// i: momentum of the emitted massless parton

/// The other momenta stay as they are.
Dipole final_final(double alphas, Vec4 const &i, Parton const &emitter,
                   Parton const &spectator, FinalEmitter);
/// The other momenta stay as they are.
Dipole final_initial(double alphas, Vec4 const &i, Parton const &emitter,
                     Vec4 const &spectator, FinalEmitter);
/// The other momenta stay as they are.
Dipole initial_final(double alphas, Vec4 const &i, Vec4 const &emitter,
                     Parton const &spectator, InitialSplitting);
/// All final-state momenta but i, also those of colourless particles, have to
/// be transformed with InitialInitialRecoil.
Dipole initial_initial(double alphas, Vec4 const &i, Vec4 const &emitter,
                       Vec4 const &spectator, InitialSplitting);

/// Lorentz transformation of the final state for initial_initial
class InitialInitialRecoil {
 public:
   InitialInitialRecoil(Vec4 const &i, Vec4 const &emitter,
                        Vec4 const &spectator);
   Vec4 operator()(Vec4 const &k) const;

 private:
   Vec4 before_, after_, sum_;
   double before2_, sum2_;
};

} // namespace catani_seymour

#endif // CATANI_SEYMOUR_DIPOLES_HPP
