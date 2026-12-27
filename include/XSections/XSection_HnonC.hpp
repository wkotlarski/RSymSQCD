#ifndef XSECTION_HNONC_H_
#define XSECTION_HNONC_H_

#include "LuminosityTable.hpp"
#include "XSection.hpp"

#include <array>
#include <functional>
#include <optional>
#include <span>
#include <vector>

/*
 * Diagram subtraction (DS) of an on-shell gluino in the real emission,
 * following istr = 3 of MadSTR (arXiv:1907.04898):
 *
 *    |M|^2 -> |M_Gamma|^2(p) - sum_r |M_res,r|^2(q_r) BW_r(p) * (PDF and flux ratios)
 *
 * |M_Gamma|^2 is the squared ME of all diagrams with the width in the
 * resonant propagators. For each resonance r (squark p[i] and parton p[4] from
 * the gluino decay), q_r are the momenta with p[i] + p[4] put on shell, keeping
 * its 3-momentum, the decay angles in its rest frame and the other squark;
 * the initial state is rebuilt from the final state, so shat and both Bjorken x
 * change by the same factor. |M_res,r|^2(q_r) BW_r(p) is
 * numerator(q_r)/((s_r(p) - m^2)^2 + m^2 Gamma^2), with numerator the
 * coefficient of 1/(s_r - m^2)^2 in |M|^2 (generate_hard.wl with DS).
 */
struct DiagramSubtraction {
   using Momenta = std::array<std::array<double, 4>, 5>;
   struct Resonance {
      int squark; ///< 2 or 3: the resonance decays into p[squark] and p[4]
      std::function<double(double, Momenta const&)> numerator;
   };
   double mass;  ///< mass of the resonance (gluino, or squark for gluino pairs)
   double width; ///< its width
   std::vector<Resonance> resonances;
};

// hard, non-collinear real emission: 2 -> 3 above the soft (dS) and
// collinear (dC) cuts, or, with dipoles, real emission minus dipoles in the
// whole phase space
class XSection_HnonC : public XSection {
public:
   using Momenta = std::array<std::array<double, 4>, 5>;
   /// point of the unit cube: tau, the 2 -> 3 phase space and, with diagram
   /// subtraction, the momentum fraction that samples the luminosity tails of
   /// the subtraction terms (unused without DS)
   using Point = std::span<const double, 7>;

   XSection_HnonC(
      XSectionParameters const& parameters,
      double m1, double m2,
      std::function<double(double, Momenta const&)> f_,
      double dS, double dC,
      std::vector<std::array<int, 3>> const& flav,
      int integration_precision, int integration_verbosity,
      std::optional<DiagramSubtraction> ds = std::nullopt
   );

   /// Real emission minus Catani-Seymour dipoles: the sum of the dipoles is
   /// subtracted from the matrix element (empty: a matrix element without
   /// singularities), there are no cuts, and the phase space is mapped
   /// accordingly
   struct Dipoles {
      std::function<double(double, Momenta const &)> sum;
   };
   XSection_HnonC(XSectionParameters const &parameters, double m1, double m2,
                  std::function<double(double, Momenta const &)> f,
                  Dipoles dipoles, std::vector<std::array<int, 3>> const &flav,
                  int integration_precision, int integration_verbosity,
                  std::optional<DiagramSubtraction> ds = std::nullopt);

   /// The accuracy is relative to the hard part, or absolute if that is less
   /// strict: the relative accuracy times the larger of |S+HC| (soft_collinear,
   /// only with diagram subtraction) and accuracy_scale (for channels without a
   /// Born: from the total of the others)
   std::array<double, 3> integrate(
      std::optional<std::array<double, 3>> const &soft_collinear = std::nullopt,
      double accuracy_scale = 0.);
   /// the integrand for the PDFs of the cross section; those for the further
   /// PDF tables are added to extra (one element each)
   double integrand(Point, std::span<double> extra) const;
   /// Vegas' integrand: f at the n points xx, in parallel, with the sums for
   /// the variations (weight: of the points, iteration: from 1)
   void evaluate(const double (*xx)[7], double *values, int n,
                 double const *weights, int iteration);

 private:
   struct PhaseSpacePoint {
      Momenta p;
      double tau, shat;
      double v_tail;   ///< xx[6], see Point
      double jacobian; ///< of the map from the unit cube to dtau dE_j dE_1
                       ///< dcos/pi dphi dpsi
      double jac_x;    ///< the part of the jacobian from tau
      bool mirrorable {false}; ///< see resonant_phase_space
   };
   /// 2 -> 3 phase space with variables adapted to the soft and collinear cuts
   std::optional<PhaseSpacePoint> phase_space(Point) const;
   /// 2 -> 3 phase space along the Breit-Wigner of a resonance; mirror gives
   /// the point with s - M^2 -> M^2 - s
   std::optional<PhaseSpacePoint>
   resonant_phase_space(Point, DiagramSubtraction::Resonance const &,
                        bool mirror = false) const;
   /// tau of the variable x in [0, 1] and dtau/dx
   std::array<double, 2> sample_tau(double x) const;
   /// densities of the two maps w.r.t. dE_j dE_1 dcos/pi dphi dpsi
   double density_channel0(PhaseSpacePoint const&) const;
   // mass of the final-state particle p[i], i = 2 or 3
   double mass(int i) const { return i == 2 ? m1_ : m2_; }
   double density_resonance(PhaseSpacePoint const&, DiagramSubtraction::Resonance const&) const;
   /// lower end of the Breit-Wigner variable theta of a resonance, which
   /// depends only on its massive decay product (set in integrate())
   double theta_lo(DiagramSubtraction::Resonance const &) const;
   /// above the soft and collinear cuts; with dipoles, where their
   /// cancellation with the matrix element isn't lost to rounding errors
   bool in_hard_region(PhaseSpacePoint const&) const;
   /// the parton luminosity for all PDF tables
   std::vector<LuminosityTable> build_luminosity_tables() const;
   /// the integrand at one phase-space point, without the jacobian; adds those
   /// for the further PDF tables times scale to extra
   double weight(PhaseSpacePoint const &, double scale,
                 std::span<double> extra) const;
   /// 1/((s - m^2)^2 + m^2 Gamma^2) of the resonance in p[squark] + p[4]
   double breit_wigner(Momenta const&, int squark) const;
   /// DS subtraction term of one resonance, without the jacobian: the partonic
   /// part times L(tau) at the rescaled tau. For resc_x < 1 without the two
   /// tails x > resc_x of L, for which there is a one-point estimate
   struct SubtractionTerm {
      double partonic{};
      LuminosityTable::Position tau;
      /// weight and momentum fractions of the tail's point; 0: no tails
      double tail{};
      PDFTable::Position x1, x2;
   };
   SubtractionTerm
   subtraction_term(PhaseSpacePoint const &,
                    DiagramSubtraction::Resonance const &) const;
   /// the luminosity of a subtraction term for PDF table k
   double subtraction_luminosity(SubtractionTerm const &, std::size_t k) const;

   const double dS_;
   const double dC_;
   double alphas_ {}; ///< alpha_s(muR), set in integrate()
   std::function<double(double, Momenta const&)> f;
   std::optional<DiagramSubtraction> ds_;
   std::optional<Dipoles> dipoles_;
   /// with diagram subtraction: the channel being integrated, 0 or 1 + resonance
   int channel_ {0};
   std::vector<LuminosityTable> lumi_; ///< of all PDF tables
   /// Sums over the points of a Vegas iteration, of weight * integrand;
   /// combined over the iterations like Vegas does it for the central
   /// integrand, so that Vegas' grid, points and result don't depend on the
   /// variations
   struct Iteration {
      double sum{}, sum_sqr{}; ///< central integrand and its square
      long n{};
      std::vector<double> extra; ///< for the further PDF tables
   };
   std::vector<Iteration> iterations_;
   std::vector<double> extra_; ///< of the points of one call of evaluate()
   /// adds the integral of a channel to variations_; integral, error: those
   /// of Vegas
   void add_variations(double integral, double error);
   /// constants of the phase-space maps, set in integrate()
   double log_tau_min_{}, log_dC_{};
   /// theta_lo() for a resonance decaying into p[2] and p[3]
   std::array<double, 2> theta_lo_{};
};

#endif // XSECTION_HNONC_H_
