#ifndef CATANI_SEYMOUR_INTEGRATED_HPP
#define CATANI_SEYMOUR_INTEGRATED_HPP

// Integrated Catani-Seymour dipoles: the insertion operators I, K and P in the
// MSbar scheme, for massless incoming partons and massive final-state emitters
// and spectators.
//
// [CS]   Catani, Seymour, hep-ph/9605323
// [CDST] Catani, Dittmaier, Seymour, Trocsanyi, hep-ph/0201036
//
// Like dipoles.hpp this depends only on the C++17 standard library.
//
// With <T_k.T_l> the colour-correlated Born and s_kl = 2 p_k.p_l > 0, a cross
// section gets, besides the virtual correction and the subtracted real
// emission,
//
// 1. on the Born phase space
//       -alpha_s/(2 pi) (4 pi)^eps/Gamma(1 - eps)
//          sum_{k != l} <T_k.T_l> I_term(k, l),
//    over all ordered pairs of partons, incoming ones included. The poles
//    multiply the O(eps) parts of the correlated Borns;
//
// 2. for each incoming parton a and each splitting a -> b + i, with b entering
//    the Born at the squared energy x s,
//       alpha_s/(2 pi) int_0^1 dx [ born(x) <1> + sum_l spectator_l(x)
//       <T_l.T_b> ]
//    where each term is a distribution in x, see XDistribution.

#include "catani_seymour/dipoles.hpp"

namespace catani_seymour {

/// coefficients of 1/eps^2, 1/eps and eps^0
struct Laurent {
   double double_pole{0.}, single_pole{0.}, finite{0.};
};

enum class PartonType {
   Quark,          ///< massless
   Gluon,          ///< with nf massless flavours; heavy ones aren't in g -> Q Q
   MassiveFermion, ///< quark, gluino
   MassiveScalar   ///< squark, sgluon
};

struct ColouredParton {
   PartonType type;
   double T2;     ///< Casimir: C_F or C_A
   double m2{0.}; ///< squared mass, > 0 for the massive types
   int nf{5};     ///< only for gluons
};

/// gamma_j and K_j of [CS], [CDST]
double gamma(ColouredParton const &);
double K_constant(ColouredParton const &);

/// term of the operator I with emitter j and spectator k. Only the sum of the
/// terms (j, k) and (k, j) is the integral of the two dipoles: a part that is
/// antisymmetric in j and k is left out, as in [CDST]
Laurent I_term(ColouredParton const &j, ColouredParton const &k, double s_jk,
               double mu2);

/// Pieces of a distribution in x. With F(x) the Born (or correlator),
/// integrated over the 2-body phase space at x s together with the piece in
/// question, the integral is
///    int_0^1 dx [ continuum(x) F(x) - plus(x) F(1) ] + delta F(1).
/// The invariants s_la in continuum(x) are those of the kinematics at x s, but
/// with the incoming momentum p_a before the splitting: s_la = 2 p_l.p_b/x. In
/// plus(x) and delta they are those at s.
///
/// K + P for one incoming parton a -> b + i
class CollinearRemainder {
 public:
   explicit CollinearRemainder(InitialSplitting, int nf = 5);

   // terms of <1>
   double born_continuum(double x) const;
   double born_plus(double x) const;
   double born_delta() const;

   // terms of <T_j.T_b>, j: massive final-state parton
   double final_continuum(double x, double s_ja, ColouredParton const &j,
                          double muF2) const;
   double final_plus(double x, double s_ja, ColouredParton const &j,
                     double muF2) const;
   double final_delta(double s_ja, ColouredParton const &j, double muF2) const;

   // terms of <T_c.T_b>, c: the other incoming parton
   double initial_continuum(double x, double s_ac, double muF2) const;
   double initial_plus(double x, double s_ac, double muF2) const;
   double initial_delta(double s_ac, double muF2) const;

   /// b = a: otherwise plus and delta vanish
   bool diagonal() const { return diagonal_; }

 private:
   double P_regular(double x) const;
   double P_epsilon(double x) const;

   InitialSplitting splitting_;
   bool diagonal_;
   ColouredParton b_;
};

} // namespace catani_seymour

#endif // CATANI_SEYMOUR_INTEGRATED_HPP
