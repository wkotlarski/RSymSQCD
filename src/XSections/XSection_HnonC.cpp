#include "XSections/XSection_HnonC.hpp"
#include "constants.hpp"
#include "mathematica_wrapper.hpp"

#include "LHAPDF/LHAPDF.h"
#include "cuba.h"
#include "spdlog/fmt/fmt.h"
#include "spdlog/spdlog.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <execution>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace {

// number of points Vegas passes to the integrand in one call; they are
// evaluated in parallel (with 10^4 the threads spend much of their time waiting)
constexpr int nvec_ {100'000};

// xx[*nvec][*ndim] and ff[*nvec][*ncomp]
int forwarder(const int *, const double xx[][7], const int *, double ff[],
              void *userdata, int const *nvec, int const *,
              double const *weights, int const *iteration) {
   static_cast<XSection_HnonC *>(userdata)->evaluate(xx, ff, *nvec, weights,
                                                     *iteration);
   return 0;
}

using Vec4 = std::array<double, 4>;

double dot(Vec4 const& a, Vec4 const& b) {
   return a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3];
}

// Lorentz boost of v by the velocity beta (|beta| < 1)
Vec4 lorentz_boost(Vec4 const& v, std::array<double, 3> const& beta) {
   const double b2 = Sqr(beta[0]) + Sqr(beta[1]) + Sqr(beta[2]);
   if (b2 == 0.) {
      return v;
   }
   const double gamma = 1./std::sqrt(1. - b2);
   const double bv = beta[0]*v[1] + beta[1]*v[2] + beta[2]*v[3];
   const double c = (gamma - 1.)*bv/b2 + gamma*v[0];
   return {gamma*(v[0] + bv), v[1] + c*beta[0], v[2] + c*beta[1], v[3] + c*beta[2]};
}

} // anonymous

XSection_HnonC::XSection_HnonC(
   XSectionParameters const& parameters,
   double m1, double m2,
   std::function<double(double, Momenta const&)> f_,
   double dS, double dC,
   std::vector<std::array<int, 3>> const& flav,
   int integration_precision, int integration_verbosity,
   std::optional<DiagramSubtraction> ds
) : XSection{parameters, m1, m2, flav, integration_precision, integration_verbosity},
    dS_{dS}, dC_{dC}, f{std::move(f_)}, ds_{std::move(ds)}
{
   if (ds_) {
      if (!(ds_->width > 0.) || ds_->resonances.empty() ||
          ds_->resonances.size() > 2) {
         throw std::invalid_argument(
            "diagram subtraction needs a width > 0 and one or two resonances");
      }
      for (auto const& r : ds_->resonances) {
         if (r.squark != 2 && r.squark != 3) {
            throw std::invalid_argument("the decay product of a resonance must be p[2] or p[3]");
         }
         if (!(ds_->mass > mass(r.squark))) {
            throw std::invalid_argument("the resonance must be heavier than its massive decay product");
         }
      }
   }
}

std::array<double, 3> XSection_HnonC::integrate(
   std::optional<std::array<double, 3>> const &soft_collinear,
   double accuracy_scale) {
   variations_.assign(n_pdfs() - 1, 0.);
   if (kinematically_closed()) {
      return {};
   }

   //  integral dimension, number of integrands
   static constexpr int ndim = Point::extent;
   static constexpr int ncomp = 1;
   //  accuraccy
   const double accuracy_rel {std::pow(10., -integration_precision_)};
   double accuracy_abs {1e-12};

   static constexpr int neval_min = 10'000;
   long long int neval;
   static constexpr long long int neval_max {1'000'000'000'000};

   // technical (Vegas specific) stuff
   static constexpr int nstart = 200'000;
   static constexpr int nincrease = 10'000;
   static constexpr int nbatch = nvec_;
   static constexpr int gridno = 0;
   static constexpr int seed = 0;
   const char* state_file = "";
   int fail;

   double integral[ncomp], error[ncomp], prob[ncomp];

   // Cuba's flags: the bits above the verbosity (0-3) change the integration
   const int cuba_flags = std::clamp(integration_verbosity_, 0, 3);

   // the integrand is evaluated in parallel threads (see forwarder), not in
   // Cuba's forked workers
   const int nn = 0;
   const int pn = 10'000; // this is Cuba's default, see arXiv:1408.6373
   cubacores(&nn, &pn);

   alphas_ = pdf_->alphasQ(muR_);
   lumi_ = build_luminosity_tables();
   log_tau_min_ = std::log(s_threshold() / Sqr(sqrtS_));
   log_dC_ = std::log(dC_);
   if (ds_) {
      for (int i : {2, 3}) {
         theta_lo_[i - 2] = std::atan((Sqr(mass(i)) - Sqr(ds_->mass)) /
                                      (ds_->mass * ds_->width));
      }
   }

   // with diagram subtraction, one integration per channel, each with its own
   // Vegas grid (the channels use the variables differently)
   const int nchannels = ds_ ? 1 + static_cast<int>(ds_->resonances.size()) : 1;
   // With diagram subtraction the hard part is much smaller than without and
   // than the soft and collinear part S+HC, with which the log(dS), log(dC)
   // terms cancel; a relative accuracy w.r.t. the hard part alone would ask for
   // far more than needed. The accuracy is then absolute, the relative one
   // times |S+HC|, shared by the channels.
   double accuracy_reference = 0.;
   if (ds_ && soft_collinear) {
      accuracy_reference = std::abs((*soft_collinear)[0]);
   }
   // A channel without a Born is usually tiny: an accuracy relative to its own
   // parts would spend most of the run on it (g u -> suL suR ubar with DS:
   // 6e-9 fb, with an error of the total of 3e-5 fb; q'q'bar -> squark gluino
   // qbar, real emission only: 0.025 fb of 2100 fb, 64 % of the hard
   // evaluations). The caller then sets the reference from the channels with a
   // Born; it only lowers the accuracy.
   accuracy_reference = std::max(accuracy_reference, accuracy_scale);
   if (accuracy_reference > 0.) {
      accuracy_abs = std::max(accuracy_abs, accuracy_rel * accuracy_reference /
                                               std::sqrt(nchannels));
      if (integration_verbosity_ > 0) {
         spdlog::get("console")->info(
            "Hard part: requested accuracy {:.1e} fb{}", accuracy_abs,
            nchannels > 1
               ? fmt::format(" for each of {} integrations", nchannels)
               : "");
      }
   }
   std::array<double, 3> result {0., 0., 0.};
   for (channel_ = 0; channel_ < nchannels; ++channel_) {
      iterations_.clear();
      // Vegas calls the integrand with the arguments of forwarder, more than
      // integrand_t declares; the cast through void (*)() says that this is
      // intended
      llVegas(
         ndim, ncomp,
         reinterpret_cast<integrand_t>(reinterpret_cast<void (*)()>(forwarder)),
         this, nvec_, accuracy_rel, accuracy_abs, cuba_flags, seed, neval_min,
         neval_max, nstart, nincrease, nbatch, gridno, state_file, nullptr,
         &neval, &fail, integral, error, prob);
      if (fail < 0) {
         throw std::runtime_error("the integration of the hard part failed "
                                  "(Vegas: dimension out of range)");
      }
      if (fail > 0) {
         spdlog::get("console")->warn(
            "Hard part: the accuracy wasn't reached with {} evaluations",
            neval);
      }
      add_variations(integral[0], error[0]);
      result[0] += integral[0];
      result[1] += Sqr(error[0]);
      result[2] = std::max(result[2], prob[0]);
   }
   result[1] = std::sqrt(result[1]);

   return result;
}

void XSection_HnonC::evaluate(const double (*xx)[7], double *values, int n,
                              double const *weights, int iteration) {
   const std::size_t n_extra = variations_.size();
   extra_.assign(n * n_extra, 0.);
   std::for_each(std::execution::par, xx, xx + n, [&](double const(&x)[7]) {
      const std::size_t i = &x - xx;
      values[i] =
         integrand(Point(x), std::span(extra_).subspan(i * n_extra, n_extra));
   });
   if (n_extra == 0) {
      return;
   }
   iterations_.resize(std::max<std::size_t>(iterations_.size(), iteration));
   auto &it = iterations_.back();
   it.extra.resize(n_extra, 0.);
   it.n += n;
   for (int i = 0; i < n; ++i) {
      const double y = weights[i] * values[i];
      it.sum += y;
      it.sum_sqr += y * y;
      for (std::size_t k = 0; k < n_extra; ++k) {
         it.extra[k] += weights[i] * extra_[i * n_extra + k];
      }
   }
}

void XSection_HnonC::add_variations(double integral, double error) {
   if (variations_.empty()) {
      return;
   }
   // Vegas weights the iterations with 1/variance, not less than its NOTZERO
   constexpr double min_variance = 0x1p-104;
   double sum_w = 0., central = 0.;
   std::vector<double> extra(variations_.size(), 0.);
   for (auto const &it : iterations_) {
      const double w = std::sqrt(it.sum_sqr * static_cast<double>(it.n));
      const double weight = static_cast<double>(it.n - 1) /
                            std::max((w + it.sum) * (w - it.sum), min_variance);
      sum_w += weight;
      central += weight * it.sum;
      for (std::size_t k = 0; k < extra.size(); ++k) {
         extra[k] += weight * it.extra[k];
      }
   }
   central /= sum_w;
   // the same combination must give the integral of Vegas
   if (!(std::abs(central - integral) <=
         1e-8 * std::max(std::abs(integral), error))) {
      throw std::logic_error("XSection_HnonC: the sums over the Vegas points "
                             "don't reproduce its integral");
   }
   for (std::size_t k = 0; k < extra.size(); ++k) {
      variations_[k] += extra[k] / sum_w;
   }
}

/*
 *  2 -> 3 phase space (particles 1 and 2 with masses m1_ and m2_, massless
 * parton j) with variables that make the soft and collinear cuts the edges of
 * the unit cube and flatten the singularities there:
 *
 *  xx[5]:        tau = x1 x2 (logarithmic); the rapidity is integrated in the
 * luminosity xx[0]:        ln(E_j), E_j in [dS sqrt(shat)/2, E_j^max] (soft
 * singularity ~ 1/E_j) xx[1]:        E_1 between its kinematic limits (linear)
 *  xx[2]:        polar angle of the parton w.r.t. the beam, as ln(1 - cos) for
 *                xx[2] < 1/2 and ln(1 + cos) for xx[2] > 1/2, both in [dC, 1]
 *                (collinear singularities ~ 1/(1 -/+ cos), cut at 1 -/+ cos =
 * dC) xx[3]:        azimuth of the parton xx[4]:        azimuth of squark 1
 * around the parton (the angle between them is fixed by E_j and E_1)
 *
 *  In the partonic CMS (all energies there)
 *     dPS3 = 1/(8 (2 pi)^5) dE_j dE_1 dcos(theta_j) dphi_j dpsi_1,
 *  i.e., with the flux factor 1/(2 shat), 1/(128 pi^2 shat) times dE_j dE_1
 *  (dcos/pi) and the azimuths in units of 2 pi (xx[3], xx[4]).
 *  The integration over the soft and collinear regions is done in XSection_SC.
 *
 *  3-body kinematics based on
 *  http://www.t39.ph.tum.de/T39_files/T39_people_files/duell_files/Dipl-MultiPion.pdf
 */
std::optional<XSection_HnonC::PhaseSpacePoint>
XSection_HnonC::phase_space(Point xx) const {
   const double m1_sqr = Sqr(m1_), m2_sqr = Sqr(m2_);
   const double S = Sqr(sqrtS_);

   // tau = x1 x2, logarithmic
   const double tau = std::exp((1. - xx[5]) * log_tau_min_);
   const double shat = tau * S;
   const double shat_sqrt = std::sqrt(shat);
   const double jac_x = -tau * log_tau_min_;

   PhaseSpacePoint ps;

   // parton energy, logarithmic
   const double Ej_min = 0.5*dS_*shat_sqrt;
   const double Ej_max = 0.5*(shat - s_threshold())/shat_sqrt;
   if (Ej_max <= Ej_min) {
      return std::nullopt;
   }
   const double log_Ej = std::log(Ej_max/Ej_min);
   const double Ej = Ej_min*std::exp(log_Ej*xx[0]);
   const double jac_Ej = Ej*log_Ej;

   // Particles 1 and 2 recoil against the parton as a system of invariant
   // mass^2 c. Particle 1 is generated in its rest frame, at the polar angle
   // theta* to the boost axis -n (cos(theta*) = 2 xx[1] - 1) and the azimuth
   // 2 pi xx[4], and boosted to the partonic CMS (gamma = (sqrt(shat) - Ej)/sqrt(c),
   // gamma beta = Ej/sqrt(c)). E1 is linear in cos(theta*), so this is the flat
   // E1 between its limits with jacobian E1_max - E1_min = 2 gamma beta p*.
   // Computing E1 first and the angle between particle 1 and the parton from
   // the mass shell of particle 2 cancels badly near threshold (|cos| > 1 by up
   // to 1e-3).
   const double c = shat - 2.*shat_sqrt*Ej;
   const double sqrt_c = std::sqrt(c);
   const double pstar = 0.5*std::sqrt(kallen_final(c))/sqrt_c;
   const double E1star = 0.5*(c + m1_sqr - m2_sqr)/sqrt_c;
   const double gamma = (shat_sqrt - Ej)/sqrt_c;
   const double gamma_beta = Ej/sqrt_c;
   const double jac_E1 = 2.*gamma_beta*pstar;
   const double cos_star = 2.*xx[1] - 1.;
   const double sin_star = std::sqrt((1. - cos_star)*(1. + cos_star));
   const double E1 = gamma*E1star + gamma_beta*pstar*cos_star;
   // component of particle 1 along the parton direction n, and transverse to it
   const double p1_par = -(gamma*pstar*cos_star + gamma_beta*E1star);
   const double p1_perp = pstar*sin_star;

   // parton polar angle, logarithmic towards both beams
   const double log_dC = -log_dC_;
   const bool forward = xx[2] < 0.5;
   // y = 1 - cos for forward, 1 + cos for backward partons, in [dC, 1]
   const double y = dC_*std::exp(2.*log_dC*(forward ? xx[2] : 1. - xx[2]));
   const double cos5 = forward ? 1. - y : y - 1.;
   const double sin5 = std::sqrt(y*(2. - y));
   const double jac_cos = 2.*log_dC*y;

   const double sin_phi5 = std::sin(two_pi*xx[3]), cos_phi5 = std::cos(two_pi*xx[3]);
   const double sin_psi = std::sin(two_pi*xx[4]), cos_psi = std::cos(two_pi*xx[4]);

   // parton direction n and two unit vectors orthogonal to it
   const std::array<double, 3> n {sin5*cos_phi5, sin5*sin_phi5, cos5};
   const std::array<double, 3> e1 {cos5*cos_phi5, cos5*sin_phi5, -sin5};
   const std::array<double, 3> e2 {-sin_phi5, cos_phi5, 0.};

   // momenta: incoming partons, particle 1, particle 2, outgoing parton
   auto& p = ps.p;
   p[0] = {0.5*shat_sqrt, 0., 0.,  0.5*shat_sqrt};
   p[1] = {0.5*shat_sqrt, 0., 0., -0.5*shat_sqrt};
   p[2][0] = E1;
   p[4][0] = Ej;
   for (int i = 0; i < 3; ++i) {
      p[4][i+1] = Ej*n[i];
      p[2][i+1] = p1_par*n[i] + p1_perp*(cos_psi*e1[i] + sin_psi*e2[i]);
   }
   p[3][0] = shat_sqrt - E1 - Ej;
   for (int i = 1; i < 4; ++i) {
      p[3][i] = - p[2][i] - p[4][i];
   }

   assert(std::abs(
      (Sqr(p[2][0]) - Sqr(p[2][1]) - Sqr(p[2][2]) - Sqr(p[2][3]))/m1_sqr - 1) < 1e-10
         && p[2][0] >= m1_
   );

   ps.tau = tau;
   ps.v_tail = xx[6];
   ps.shat = shat;
   ps.jac_x = jac_x;
   ps.jacobian = jac_x*jac_Ej*jac_E1*jac_cos/pi;
   return ps;
}

/*
 *  Phase space for diagram subtraction: multi-channel integration with the
 *  channel above (0) and one channel per resonance r, e.g. g q -> squark k +
 *  gluino*(s), gluino* -> squark i + parton, with
 *
 *  xx[5]:        tau as above
 *  xx[1]:        s along the Breit-Wigner, theta = atan((s - M^2)/(M Gamma))
 * flat, s in [m_i^2, (sqrt(shat) - m_k)^2] xx[2], xx[3]: polar angle (cos flat)
 * and azimuth of particle k in the partonic CMS xx[0], xx[4]: polar angle (cos
 * flat) and azimuth of particle i in the resonance frame
 *
 *  Each channel is integrated separately (channel_). The points of each channel
 * are weighted with a_c/sum_c' a_c' g_c'(p), where g_c is the density of
 * channel c w.r.t. dE_j dE_1 (dcos/pi) dphi_j dpsi_1 (in units of 2 pi), as in
 * channel 0, and a_0 = 1/2, a_r = 1/(2 n_r). The points of a resonance channel
 * outside of the hard region (soft and collinear cuts) are dropped. Near the
 * pole the diagram-subtracted integrand is odd in s - M^2, ~ (s - M^2) BW, and
 * its variance would grow ~ 1/Gamma: each point with s - M^2 in the largest
 * interval symmetric around 0 is therefore averaged with its mirror, s - M^2 ->
 * M^2 - s (antithetic sampling, which keeps the distribution of the points).
 *
 *  With dPS3 = 1/(8 (2 pi)^5) dE_j dE_1 dcos dphi dpsi and
 *  dPS3 = dPS2(shat; m, sqrt(s)) ds/(2 pi) dPS2(s; m, 0), dPS2 = |p|/(16 pi^2
 * sqrt(shat)) dOmega, the density of channel r is p(s) pi sqrt(shat s)/(2 |p_k|
 * |p*|), with p(s) the density of s and |p*| the momentum in the resonance
 * frame.
 */
std::optional<XSection_HnonC::PhaseSpacePoint>
XSection_HnonC::resonant_phase_space(Point xx,
                                     DiagramSubtraction::Resonance const &r,
                                     bool mirror) const {
   // the resonance decays into particle i and the parton, particle k recoils
   const int i = r.squark;
   const int k = 5 - i;
   const double mi_sqr = Sqr(mass(i));
   const double mk = mass(k);
   const double S = Sqr(sqrtS_);
   const double M2 = Sqr(ds_->mass);
   const double gamma = ds_->mass*ds_->width;

   PhaseSpacePoint ps;
   ps.tau = std::exp((1. - xx[5]) * log_tau_min_);
   ps.v_tail = xx[6];
   ps.shat = ps.tau * S;
   ps.jac_x = -ps.tau * log_tau_min_;
   const double shat_sqrt = std::sqrt(ps.shat);

   // s of the resonance
   const double theta_lo = this->theta_lo(r);
   const double theta_hi = std::atan((Sqr(shat_sqrt - mk) - M2)/gamma);
   const double theta = theta_lo + (theta_hi - theta_lo)*xx[1];
   ps.mirrorable = std::abs(theta) <= std::min(-theta_lo, theta_hi);
   const double s = M2 + gamma*std::tan(mirror && ps.mirrorable ? -theta : theta);
   if (s <= mi_sqr || s >= Sqr(shat_sqrt - mk)) {
      return std::nullopt;
   }
   const double sqrt_s = std::sqrt(s);

   auto direction = [](double cos_theta, double phi) -> std::array<double, 3> {
      const double sin_theta = std::sqrt((1. - cos_theta)*(1. + cos_theta));
      return {sin_theta*std::cos(phi), sin_theta*std::sin(phi), cos_theta};
   };

   // particle k and the resonance in the partonic CMS
   const double pk = std::sqrt((ps.shat - Sqr(sqrt_s + mk))*(ps.shat - Sqr(sqrt_s - mk)))/(2.*shat_sqrt);
   const auto nk = direction(2.*xx[2] - 1., two_pi*xx[3]);
   auto& p = ps.p;
   p[0] = {0.5*shat_sqrt, 0., 0.,  0.5*shat_sqrt};
   p[1] = {0.5*shat_sqrt, 0., 0., -0.5*shat_sqrt};
   p[k] = {std::sqrt(Sqr(mk) + Sqr(pk)), pk*nk[0], pk*nk[1], pk*nk[2]};
   const Vec4 Q {shat_sqrt - p[k][0], -p[k][1], -p[k][2], -p[k][3]};

   // its decay
   const double pstar = (s - mi_sqr)/(2.*sqrt_s);
   const auto ni = direction(2.*xx[0] - 1., two_pi*xx[4]);
   const std::array<double, 3> beta {Q[1]/Q[0], Q[2]/Q[0], Q[3]/Q[0]};
   p[i] = lorentz_boost({std::sqrt(mi_sqr + Sqr(pstar)), pstar*ni[0], pstar*ni[1], pstar*ni[2]}, beta);
   p[4] = lorentz_boost({pstar, -pstar*ni[0], -pstar*ni[1], -pstar*ni[2]}, beta);
   ps.jacobian = 0.; // not used, see integrand()
   return ps;
}

double XSection_HnonC::density_channel0(PhaseSpacePoint const& ps) const {
   auto const& p = ps.p;
   const double shat_sqrt = std::sqrt(ps.shat);
   const double Ej_min = 0.5*dS_*shat_sqrt;
   const double Ej_max = 0.5*(ps.shat - s_threshold())/shat_sqrt;
   const double Ej = p[4][0];
   const double y = 1. - std::abs(p[4][3])/Ej;
   if (Ej < Ej_min || Ej > Ej_max || y < dC_) {
      return 0.;
   }
   const double c = ps.shat - 2.*shat_sqrt*Ej;
   const double jac_E1 = Ej*std::sqrt(kallen_final(c))/c; // E1_max - E1_min
   const double jac_Ej = Ej*std::log(Ej_max/Ej_min);
   const double jac_cos = -2. * log_dC_ * y;
   return pi/(jac_Ej*jac_E1*jac_cos);
}

double XSection_HnonC::density_resonance(PhaseSpacePoint const& ps, DiagramSubtraction::Resonance const& r) const {
   auto const& p = ps.p;
   const double mi = mass(r.squark);
   const double mk = mass(5 - r.squark);
   const double M2 = Sqr(ds_->mass);
   const double gamma = ds_->mass*ds_->width;
   const double shat_sqrt = std::sqrt(ps.shat);
   Vec4 Q;
   for (int nu = 0; nu < 4; ++nu) {
      Q[nu] = p[r.squark][nu] + p[4][nu];
   }
   const double s = dot(Q, Q);
   const double theta_lo = this->theta_lo(r);
   const double theta_hi = std::atan((Sqr(shat_sqrt - mk) - M2)/gamma);
   const double p_s = gamma/(Sqr(s - M2) + Sqr(gamma))/(theta_hi - theta_lo);
   const auto& pk = p[5 - r.squark];
   const double pk_abs = std::sqrt(Sqr(pk[1]) + Sqr(pk[2]) + Sqr(pk[3]));
   const double pstar = (s - Sqr(mi))/(2.*std::sqrt(s));
   return p_s*pi*shat_sqrt*std::sqrt(s)/(2.*pk_abs*pstar);
}

double XSection_HnonC::theta_lo(DiagramSubtraction::Resonance const &r) const {
   return theta_lo_[r.squark - 2]; // squark is 2 or 3, see the constructor
}

bool XSection_HnonC::in_hard_region(PhaseSpacePoint const& ps) const {
   auto const& p = ps.p;
   const double Ej = p[4][0];
   return Ej >= 0.5*dS_*std::sqrt(ps.shat) && std::abs(p[4][3]) <= (1. - dC_)*Ej;
}

double XSection_HnonC::breit_wigner(Momenta const& p, int squark) const {
   Vec4 pij;
   for (int nu = 0; nu < 4; ++nu) {
      pij[nu] = p[squark][nu] + p[4][nu];
   }
   return 1./(Sqr(dot(pij, pij) - Sqr(ds_->mass)) + Sqr(ds_->mass*ds_->width));
}

// MadSTR's transform_os_init, get_bw_ratio and get_pdf_flux_ratio
XSection_HnonC::SubtractionTerm
XSection_HnonC::subtraction_term(PhaseSpacePoint const &ps,
                                 DiagramSubtraction::Resonance const &r) const {
   auto const& p = ps.p;
   const int i = r.squark;
   const int k = 5 - i; // the other final-state particle
   const double M = ds_->mass;
   const double m = mass(i);

   // the resonance momentum and the decay momenta in its rest frame
   Vec4 pij;
   for (int nu = 0; nu < 4; ++nu) {
      pij[nu] = p[i][nu] + p[4][nu];
   }
   const std::array<double, 3> beta {-pij[1]/pij[0], -pij[2]/pij[0], -pij[3]/pij[0]};
   const Vec4 pi_rest = lorentz_boost(p[i], beta);
   const double pi_abs = std::sqrt(Sqr(pi_rest[1]) + Sqr(pi_rest[2]) + Sqr(pi_rest[3]));

   // on shell: same directions, momentum of the 2-body decay
   const double q_abs = (M - m)*(M + m)/(2.*M);
   const double resc = q_abs/pi_abs;
   const Vec4 qi_rest {std::sqrt(Sqr(m) + Sqr(q_abs)), resc*pi_rest[1], resc*pi_rest[2], resc*pi_rest[3]};
   const Vec4 qj_rest {q_abs, -qi_rest[1], -qi_rest[2], -qi_rest[3]};

   // the resonance keeps its 3-momentum
   const double qij0 = std::sqrt(Sqr(M) + Sqr(pij[1]) + Sqr(pij[2]) + Sqr(pij[3]));
   const std::array<double, 3> beta_ij {pij[1]/qij0, pij[2]/qij0, pij[3]/qij0};

   Momenta q;
   q[i] = lorentz_boost(qi_rest, beta_ij);
   q[4] = lorentz_boost(qj_rest, beta_ij);
   q[k] = p[k];
   // the final state is at rest, so the incoming partons have equal energies
   const double E = q[k][0] + qij0;
   q[0] = {0.5*E, 0., 0.,  0.5*E};
   q[1] = {0.5*E, 0., 0., -0.5*E};

   // the Bjorken x are rescaled by the same factor, tau by its square. MadSTR
   // rescales the x of each event, so with resc_x < 1 the rescaled x stay below
   // resc_x: the luminosity at the rescaled tau lacks the two tails x > resc_x,
   // which Vegas integrates over xx[6] (one point per phase-space point).
   const double resc_x = E/std::sqrt(ps.shat);
   const double tau = ps.tau * Sqr(resc_x);
   if (tau >= 1.) {
      return {};
   }
   SubtractionTerm term;
   term.partonic = r.numerator(alphas_, q) * breit_wigner(p, i) / Sqr(E);
   term.tau = lumi_.front().locate(tau);
   if (resc_x < 1.) {
      // int_{resc_x}^1 dx/x sum_flav weight [f_i(x) f_j(tau/x) + f_i(tau/x)
      // f_j(x)] at the single point ln x = v ln resc_x (jacobian -ln resc_x)
      const double log_x_min = std::log(resc_x);
      const double x = std::exp(ps.v_tail * log_x_min);
      term.tail = -log_x_min / tau;
      term.x1 = pdf_tables_.front().locate(x);
      term.x2 = pdf_tables_.front().locate(tau / x);
   }
   return term;
}

double XSection_HnonC::subtraction_luminosity(SubtractionTerm const &term,
                                              std::size_t k) const {
   const double lumi = lumi_[k].at(term.tau);
   if (term.tail == 0.) {
      return lumi;
   }
   const auto f1 = pdf_tables_[k].at(term.x1), f2 = pdf_tables_[k].at(term.x2);
   double sum = 0.;
   for (auto const &fl : flav_) {
      const int i = pdf_index(fl.at(0)), j = pdf_index(fl.at(1));
      sum += fl.at(2) * (f1[i] * f2[j] + f2[i] * f1[j]);
   }
   return lumi - term.tail * sum;
}

double XSection_HnonC::weight(PhaseSpacePoint const &ps, double scale,
                              std::span<double> extra) const {
   const double ME2 = f(alphas_, ps.p);
   assert(!std::isnan(ME2));
   if (ME2 < 0) {
      spdlog::get("console")->debug("2->3 |M|^2 is negative: {:.1e}", ME2);
      return 0.;
   }

   // at most two resonances, one for each massive final-state particle
   std::array<SubtractionTerm, 2> subtractions{};
   const std::size_t n_subtractions = ds_ ? ds_->resonances.size() : 0;
   for (std::size_t r = 0; r < n_subtractions; ++r) {
      subtractions[r] = subtraction_term(ps, ds_->resonances[r]);
   }
   const auto tau = lumi_.front().locate(ps.tau);
   auto result = [&](std::size_t k) {
      double res = ME2 * lumi_[k].at(tau) / ps.shat;
      for (std::size_t r = 0; r < n_subtractions; ++r) {
         if (subtractions[r].partonic != 0.) {
            res -= subtractions[r].partonic *
                   subtraction_luminosity(subtractions[r], k);
         }
      }
      return res * to_fb / (128. * pi_sqr);
   };
   for (std::size_t k = 0; k < extra.size(); ++k) {
      extra[k] += scale * result(k + 1);
   }
   return result(0);
}

double XSection_HnonC::integrand(Point xx, std::span<double> extra) const {
   if (!ds_) {
      const auto ps = phase_space(xx);
      return ps ? weight(*ps, ps->jacobian, extra) * ps->jacobian : 0.;
   }

   // multi-channel, see resonant_phase_space()
   const double a0 = 0.5;
   const double ar = 0.5/ds_->resonances.size();
   auto density = [&](PhaseSpacePoint const& ps) {
      double g = a0*density_channel0(ps);
      for (auto const& r : ds_->resonances) {
         g += ar*density_resonance(ps, r);
      }
      return g;
   };

   if (channel_ == 0) {
      const auto ps = phase_space(xx);
      if (!ps) {
         return 0.;
      }
      const double c = a0 / density(*ps) * ps->jac_x;
      return c * weight(*ps, c, extra);
   }
   auto const& r = ds_->resonances.at(channel_ - 1);
   auto contribution = [&](std::optional<PhaseSpacePoint> const &ps,
                           double factor) {
      if (!ps || !in_hard_region(*ps)) {
         return 0.;
      }
      const double c = factor * ar / density(*ps) * ps->jac_x;
      return c * weight(*ps, c, extra);
   };
   const auto ps = resonant_phase_space(xx, r);
   if (ps && ps->mirrorable) {
      return contribution(ps, 0.5) +
             contribution(resonant_phase_space(xx, r, true), 0.5);
   }
   return contribution(ps, 1.);
}

std::vector<XSection_HnonC::LuminosityTable>
XSection_HnonC::build_luminosity_tables() const {
   // from the threshold (with diagram subtraction the subtraction terms need
   // only tau above it, as the resonance is heavier than its decay product) to
   // tau = 1 - 1e-8. L can be negative (PDFs beyond LO needn't be positive),
   // also at the threshold.
   constexpr int n = 1000;
   const double tau_min = s_threshold() / Sqr(sqrtS_);
   const double logit_min = std::log(tau_min / (1. - tau_min));
   const double logit_max = std::log((1. - 1e-8) / 1e-8);
   const double logit_step = (logit_max - logit_min) / (n - 1);
   // tau at t steps from the first node
   auto tau_at = [&](double t) {
      return 1. / (1. + std::exp(-(logit_min + t * logit_step)));
   };
   std::vector<int> nodes(n);
   std::iota(nodes.begin(), nodes.end(), 0);
   std::vector<std::vector<double>> lumi(n); // [node][PDF table]
   std::for_each(std::execution::par, nodes.begin(), nodes.end(), [&](int i) {
      lumi[i] = for_all_pdfs([&](Tables pdfs, Rule rule) {
         return luminosity(pdfs, tau_at(i), rule);
      });
   });

   std::vector<LuminosityTable> tables(n_pdfs());
   for (std::size_t k = 0; k < tables.size(); ++k) {
      LuminosityTable &table = tables[k];
      table.logit_min = logit_min;
      table.logit_step = logit_step;
      table.lumi.reserve(n);
      for (auto const &l : lumi) {
         table.lumi.push_back(l[k]);
      }
      // ln L is much smoother than L, but only where L is positive and not
      // close to a zero: there the 4 nodes of a cell differ by less than a
      // factor of ~3
      table.log_lumi.assign(n, 0.);
      std::transform(table.lumi.begin(), table.lumi.end(),
                     table.log_lumi.begin(),
                     [](double l) { return l > 0. ? std::log(l) : 0.; });
      table.interpolate_log.assign(n, 0);
      for (int i = 1; i <= n - 3; ++i) {
         const auto [lo, hi] = std::minmax_element(table.lumi.begin() + i - 1,
                                                   table.lumi.begin() + i + 3);
         table.interpolate_log[i] = *lo > 0. && *hi < 10. * *lo;
      }
   }
   if (integration_verbosity_ > 0) {
      // accuracy of the interpolation between the nodes, relative to the
      // largest |L| of the cell, where |L| > 1e-6 of its maximum
      auto const &table = tables.front();
      auto abs_less = [](double a, double b) {
         return std::abs(a) < std::abs(b);
      };
      const double relevant =
         1e-6 * std::abs(*std::max_element(table.lumi.begin(), table.lumi.end(),
                                           abs_less));
      double max_dev = 0.;
      for (int i = 1; i <= n - 3; i += 3) {
         const double scale = std::abs(*std::max_element(
            table.lumi.begin() + i - 1, table.lumi.begin() + i + 3, abs_less));
         if (scale > relevant) {
            const double tau = tau_at(i + 0.5);
            const double exact =
               luminosity(pdf_tables_.first(1), tau, Rule::full).front();
            max_dev = std::max(
               max_dev, std::abs(table.at(table.locate(tau)) - exact) / scale);
         }
      }
      spdlog::get("console")->info(
         "luminosity table: {} nodes, {} with L < 0, max. relative deviation "
         "{:.1e} between them",
         n,
         std::count_if(table.lumi.begin(), table.lumi.end(),
                       [](double l) { return l < 0.; }),
         max_dev);
   }
   return tables;
}

XSection_HnonC::LuminosityTable::Position
XSection_HnonC::LuminosityTable::locate(double tau) const {
   // cubic Lagrange interpolation in logit(tau) through the 4 nodes around tau
   // (one-sided at the ends)
   const int n = static_cast<int>(lumi.size());
   const double t = (std::log(tau / (1. - tau)) - logit_min) / logit_step;
   if (t >= n - 1) {
      return {};
   }
   const int i = std::clamp(static_cast<int>(std::floor(t)), 1, n - 3);
   const double u = t - i;
   return {i,
           {-u * (u - 1.) * (u - 2.) / 6., (u + 1.) * (u - 1.) * (u - 2.) / 2.,
            -(u + 1.) * u * (u - 2.) / 2., (u + 1.) * u * (u - 1.) / 6.}};
}

double XSection_HnonC::LuminosityTable::at(Position const &position) const {
   auto const &[i, c] = position;
   if (i == 0) {
      return 0.;
   }
   // of ln L where possible and of L elsewhere
   const bool use_log = interpolate_log[i] != 0;
   auto const &y = use_log ? log_lumi : lumi;
   const double value =
      c[0] * y[i - 1] + c[1] * y[i] + c[2] * y[i + 1] + c[3] * y[i + 2];
   return use_log ? std::exp(value) : value;
}
