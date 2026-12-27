#ifndef XSECTION_DIPOLES_HPP
#define XSECTION_DIPOLES_HPP

#include "XSection.hpp"
#include "XSection_HnonC.hpp"

#include "catani_seymour/dipoles.hpp"
#include "catani_seymour/integrated.hpp"

#include <array>
#include <functional>
#include <optional>
#include <vector>

// NLO corrections with Catani-Seymour dipole subtraction, for two massive
// particles in the final state: doc/catani_seymour.md

/// The Born and its colour correlations B <T_k.T_l>: a and b are the incoming
/// partons p[0], p[1], 3 and 4 the final-state particles p[2], p[3]
struct ColourCorrelators {
   double born;
   double ab, c34;
   /// [incoming parton][final-state particle]
   std::array<std::array<double, 2>, 2> initial_final;
};

/// A Born with its correlations. T = (p[0] - p[2])^2
struct CorrelatedBorn {
   using Momenta = std::array<catani_seymour::Vec4, 4>;
   std::array<catani_seymour::ColouredParton, 2> incoming;
   /// (alpha_s, s, T, order in Dminus4)
   std::function<ColourCorrelators(double, double, double, int)> correlators;
   /// (s, T, leg): A of the incoming gluon p[leg] with linear polarisation e,
   /// B(e)/B = 1 + A cos(2 phi), phi the angle between e and the scattering
   /// plane. One factor for all correlators: in the collinear limit only their
   /// sum, the Born, matters, and the term with A vanishes in the integral of
   /// each dipole over the azimuth. Empty without incoming gluons
   std::function<double(double, double, int)> asymmetry{};
};

/// A partonic channel: with a Born (born, virt set) or real emission only
struct DipoleProcess {
   using RealMomenta = XSection_HnonC::Momenta;
   std::array<catani_seymour::ColouredParton, 2> final_state{};
   std::optional<CorrelatedBorn> born;
   /// as the generated matrix elements: (alpha_s, s, T, FiniteGs, order in
   /// Dminus4, order in eps, mu)
   std::function<double(double, double, double, double, int, int, double)> virt;
   std::function<double(double, RealMomenta const &)> real;
   /// collinear splitting of an incoming parton and the Born behind it
   struct Splitting {
      catani_seymour::InitialSplitting splitting;
      CorrelatedBorn born;
   };
   std::array<std::optional<Splitting>, 2> splittings;
   /// on-shell resonance in the real emission
   std::optional<DiagramSubtraction> diagram_subtraction{};

   /// without soft and collinear singularities the real emission is finite
   bool has_dipoles() const { return born || splittings[0] || splittings[1]; }
};

class XSection_Dipoles : public XSection {
 public:
   XSection_Dipoles(XSectionParameters const &parameters, double m1, double m2,
                    DipoleProcess process,
                    std::vector<std::array<int, 3>> const &flav,
                    int integration_precision, int integration_verbosity);

   // each returns {result, error, chi^2 probability} in fb and sets
   // variations()

   /// virtual corrections and the operator I
   std::array<double, 3> integrate_virtual();
   /// the operators K and P
   std::array<double, 3> integrate_collinear();
   /// real emission minus dipoles; relative accuracy with respect to reference
   /// (fb), as the integral itself can be close to 0
   std::array<double, 3> integrate_real(double reference);

   /// sum of the dipoles
   double dipoles(double alphas, DipoleProcess::RealMomenta const &) const;

 private:
   /// integral over T of f(s, T)/(16 pi s^2)
   double integrate_over_T(double s,
                           std::function<double(double)> const &f) const;
   /// 2 p[leg].p[2 + j]
   double invariant(double s, double T, int leg, int j) const;
   /// I times the D-dimensional Born, finite part
   double insertion_I(double alphas, double s, double T) const;
   double collinear_sigmahat(double alphas, double s, double muF2,
                             double rel_tol) const;

   DipoleProcess process_;
   XSectionParameters parameters_;
};

#endif // XSECTION_DIPOLES_HPP
