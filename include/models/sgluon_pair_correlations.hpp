#ifndef SGLUON_PAIR_CORRELATIONS_HPP
#define SGLUON_PAIR_CORRELATIONS_HPP

// Colour and spin correlations of the Borns q qbar -> O O and g g -> O O, O a
// real colour-octet scalar of squared mass m2 that couples only to gluons (the
// sgluon of the simplified model, and sigma_O of the MRSSM at tree level)

#include "XSections/XSection_Dipoles.hpp"

namespace sgluon_pair {

/// one colour structure: numbers
ColourCorrelators qqbar_correlators();

/// The colour part of the g g amplitude is
///    (U - m^2) F^a F^b + (T - m^2) F^b F^a
ColourCorrelators gg_correlators(double s, double T, double m2);

/// The spin part of the g g amplitude is, in terms of transverse vectors,
///    e_1.e_2 - 2 s (e_1.p_T)(e_2.p_T)/((T - m^2)(U - m^2)),
/// a common factor of all colour correlators. See CorrelatedBorn::polarisation
double gg_polarisation(CorrelatedBorn::Momenta const &p, int leg,
                       catani_seymour::Vec4 const &e, double m2);

} // namespace sgluon_pair

#endif // SGLUON_PAIR_CORRELATIONS_HPP
