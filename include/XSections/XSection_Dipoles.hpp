#ifndef XSECTION_DIPOLES_HPP
#define XSECTION_DIPOLES_HPP

#include "LuminosityTable.hpp"
#include "XSection.hpp"

#include "catani_seymour/dipoles.hpp"
#include "catani_seymour/integrated.hpp"

#include <array>
#include <functional>
#include <optional>
#include <vector>

// NLO corrections with Catani-Seymour dipole subtraction, for two massive
// particles in the final state: doc/catani_seymour.md

/// <T_k.T_l>/Born: a and b are the incoming partons p[0], p[1], 3 and 4 the
/// final-state particles p[2], p[3]
struct ColourCorrelators {
   double ab, c34;
   /// [incoming parton][final-state particle]
   std::array<std::array<double, 2>, 2> initial_final;
};

/// A Born with its correlations. T = (p[0] - p[2])^2
struct CorrelatedBorn {
   using Momenta = std::array<catani_seymour::Vec4, 4>;
   std::array<catani_seymour::ColouredParton, 2> incoming;
   /// (alpha_s, s, T, order in Dminus4), as the generated matrix elements
   std::function<double(double, double, double, int)> born;
   std::function<ColourCorrelators(double, double)> correlators;
   /// Born for the incoming gluon p[leg] with linear polarisation e, over the
   /// unpolarised one: (p, leg, e). The same for all correlators; empty
   /// without incoming gluons
   std::function<double(Momenta const &, int, catani_seymour::Vec4 const &)>
      polarisation{};
};

/// A partonic channel: with a Born (born, virt set) or real emission only
struct DipoleProcess {
   using RealMomenta = std::array<catani_seymour::Vec4, 5>;
   std::array<catani_seymour::ColouredParton, 2> final_state;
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
};

class XSection_Dipoles : public XSection {
 public:
   XSection_Dipoles(XSectionParameters const &parameters, double m1, double m2,
                    DipoleProcess process,
                    std::vector<std::array<int, 3>> const &flav,
                    int integration_precision, int integration_verbosity);

   // each returns {result, error, chi^2 probability} in fb

   /// virtual corrections and the operator I
   std::array<double, 3> integrate_virtual();
   /// the operators K and P
   std::array<double, 3> integrate_collinear() const;
   /// real emission minus dipoles; relative accuracy with respect to reference
   /// (fb), as the integral itself can be close to 0
   std::array<double, 3> integrate_real(double reference);

   /// real emission and sum of the dipoles, unpolarised and averaged
   std::array<double, 2>
   real_and_dipoles(double alphas, DipoleProcess::RealMomenta const &) const;
   /// integrand of integrate_real in the unit cube
   using Point = std::array<double, 5>;
   double integrand(Point const &) const;

 private:
   /// integral over T of f(s, T)/(16 pi s^2)
   double integrate_over_T(double s,
                           std::function<double(double)> const &f) const;
   /// 2 p[leg].p[2 + j]
   double invariant(double s, double T, int leg, int j) const;
   /// I times the D-dimensional Born, finite part
   double insertion_I(double alphas, double s, double T) const;
   double collinear_sigmahat(double alphas, double s, double rel_tol) const;

   DipoleProcess process_;
   double alphas_{};                  ///< set in integrate_real
   LuminosityTable luminosity_table_; ///< set in integrate_real
};

#endif // XSECTION_DIPOLES_HPP
