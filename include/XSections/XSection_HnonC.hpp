#ifndef XSECTION_HNONC_H_
#define XSECTION_HNONC_H_

#include "XSection.hpp"

#include <array>
#include <functional>
#include <optional>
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
// collinear (dC) cuts
class XSection_HnonC : public XSection {
public:
   using Momenta = std::array<std::array<double, 4>, 5>;

   XSection_HnonC(
      XSectionParameters const& parameters,
      double m1, double m2,
      std::function<double(double, Momenta const&)> f_,
      double dS, double dC,
      std::vector<std::array<int, 3>> const& flav,
      int integration_precision, int integration_verbosity,
      std::optional<DiagramSubtraction> ds = std::nullopt
   );

   /// soft_collinear: S+HC of the channel; with diagram subtraction, the
   /// accuracy is absolute, the relative accuracy times |S+HC|
   std::array<double, 3> integrate(std::optional<std::array<double, 3>> const& soft_collinear = std::nullopt);
   double integrand(std::array<double, 7> const&) const;

private:
   struct PhaseSpacePoint {
      Momenta p;
      double x1, x2, shat;
      double jacobian; ///< of the map from the unit cube to dx1 dx2 dE_j dE_1 dcos/pi dphi dpsi
      double jac_x;    ///< the part of the jacobian from x1 and x2
      bool mirrorable {false}; ///< see resonant_phase_space
   };
   /// 2 -> 3 phase space with variables adapted to the soft and collinear cuts
   std::optional<PhaseSpacePoint> phase_space(std::array<double, 7> const&) const;
   /// 2 -> 3 phase space along the Breit-Wigner of a resonance; mirror gives
   /// the point with s - M^2 -> M^2 - s
   std::optional<PhaseSpacePoint> resonant_phase_space(std::array<double, 7> const&, DiagramSubtraction::Resonance const&, bool mirror = false) const;
   /// densities of the two maps w.r.t. dE_j dE_1 dcos/pi dphi dpsi
   double density_channel0(PhaseSpacePoint const&) const;
   // mass of the final-state particle p[i], i = 2 or 3
   double mass(int i) const { return i == 2 ? m1_ : m2_; }
   double density_resonance(PhaseSpacePoint const&, DiagramSubtraction::Resonance const&) const;
   /// above the soft and collinear cuts
   bool in_hard_region(PhaseSpacePoint const&) const;
   /// sum over the flavours of f(x1) f(x2)
   double parton_luminosity(double x1, double x2) const;
   /// the integrand at one phase-space point, without the jacobian
   double weight(PhaseSpacePoint const&) const;
   /// 1/((s - m^2)^2 + m^2 Gamma^2) of the resonance in p[squark] + p[4]
   double breit_wigner(Momenta const&, int squark) const;
   /// DS subtraction term of one resonance, without the jacobian
   double subtraction_term(PhaseSpacePoint const&, DiagramSubtraction::Resonance const&) const;

   const double dS_;
   const double dC_;
   double alphas_ {}; ///< alpha_s(muR), set in integrate()
   std::function<double(double, Momenta const&)> f;
   std::optional<DiagramSubtraction> ds_;
   /// with diagram subtraction: the channel being integrated, 0 or 1 + resonance
   int channel_ {0};
};

#endif // XSECTION_HNONC_H_
