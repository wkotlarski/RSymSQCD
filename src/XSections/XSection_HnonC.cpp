#include "XSections/XSection_HnonC.hpp"
#include "constants.hpp"
#include "mathematica_wrapper.hpp"

#include "cuba.h"
#include "LHAPDF/LHAPDF.h"
#include "spdlog/spdlog.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <execution>
#include <stdexcept>
#include <vector>

// @todo this is absolutely necessary but I don't know why
// without it the uu -> uLuRg gives for BMP1 57.1.. +/- 0.005
// with it                                   57.8.. +/- 0.005

namespace {

// number of points Vegas passes to the integrand in one call; they are
// evaluated in parallel
constexpr int nvec_ {10'000};

/// With dipoles, points with 2 p_a.p_5/shat below this are left out: the
/// cancellation between matrix element and dipoles is lost to rounding errors
/// there (from ~1e-13). For sgluon pairs the cross section doesn't change
/// between 1e-8 and 1e-11
constexpr double min_invariant = 1e-10;

// x[*nvec][*ndim] and f[*nvec][*ncomp]
int forwarder(const int*, const double xx[][7],
   const int*, double ff[], void *userdata,
   int const* nvec, int const*, double const*, int const*) {
   std::vector<XSection_HnonC::Point> input;
   input.reserve(*nvec);
   for(int i=0; i<*nvec; ++i) {
      input.emplace_back(
         reinterpret_cast<XSection_HnonC::Point const &>(xx[i]));
   }
   std::transform(std::execution::par_unseq, std::begin(input), std::end(input),
                  ff, [&userdata](XSection_HnonC::Point const &x) -> double {
                     return static_cast<XSection_HnonC *>(userdata)->integrand(
                        x);
                  });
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
      if (!(ds_->width > 0.) || ds_->resonances.empty()) {
         throw std::invalid_argument("diagram subtraction needs a width > 0 and at least one resonance");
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

XSection_HnonC::XSection_HnonC(
   XSectionParameters const &parameters, double m1, double m2,
   std::function<double(double, Momenta const &)> f, Dipoles dipoles,
   std::vector<std::array<int, 3>> const &flav, int integration_precision,
   int integration_verbosity, std::optional<DiagramSubtraction> ds)
    : XSection_HnonC{parameters,
                     m1,
                     m2,
                     std::move(f),
                     /*dS*/ 1.,
                     /*dC*/ 1.,
                     flav,
                     integration_precision,
                     integration_verbosity,
                     std::move(ds)} {
   dipoles_ = std::move(dipoles);
}

std::array<double, 3> XSection_HnonC::integrate(
   std::optional<std::array<double, 3>> const &soft_collinear,
   double accuracy_scale) {
   if (kinematically_closed()) {
      return {};
   }

   //  integral dimension, number of integrands
   static constexpr int ndim = std::tuple_size_v<Point>;
   static constexpr int ncomp = 1;
   //  accuraccy
   const double accuracy_rel {std::pow(10., -integration_precision_)};
   double accuracy_abs {1e-12};

   static constexpr int neval_min = 10'000;
   long long int neval;
   static constexpr long long int neval_max {1'000'000'000'000};

   // technical (Vegas specific) stuff
   // without the large cancellation against S+HC fewer points are needed
   const int nstart = dipoles_ ? 50'000 : 200'000;
   const int nincrease = dipoles_ ? 25'000 : 10'000;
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
   // from the threshold (with diagram subtraction the subtraction terms need
   // only tau above it, as the resonance is heavier than its decay product)
   pdf_x_knots(); // fill the cache of the PDF knots before the threads read it
   luminosity_table_ =
      LuminosityTable([this](double tau) { return luminosity(tau); },
                      s_threshold() / Sqr(sqrtS_), integration_verbosity_ > 0);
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
   if (ds_ && soft_collinear && !dipoles_) {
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
      spdlog::get("console")->info(
         "absolute accuracy of the hard part per channel {:.1e} fb",
         accuracy_abs);
   }
   std::array<double, 3> result {0., 0., 0.};
   for (channel_ = 0; channel_ < nchannels; ++channel_) {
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
      result[0] += integral[0];
      result[1] += Sqr(error[0]);
      result[2] = std::max(result[2], prob[0]);
   }
   result[1] = std::sqrt(result[1]);

   return result;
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
 *     dPS3 = 1/(32 (2 pi)^5) dE_j dE_1 dcos(theta_j) dphi_j dpsi_1,
 *  i.e. 1/(128 pi^2) times dE_j dE_1 (dcos/pi) dphi_j dpsi_1 in units of xx.
 *  The integration over the soft and collinear regions is done in XSection_SC.
 *
 *  3-body kinematics based on
 *  http://www.t39.ph.tum.de/T39_files/T39_people_files/duell_files/Dipl-MultiPion.pdf
 */
std::array<double, 2> XSection_HnonC::sample_tau(double x) const {
   if (dipoles_) {
      // tau = tau_min/(1 - b^2), b the velocity of the final state for equal
      // masses
      const double tau_min = s_threshold() / Sqr(sqrtS_);
      const double b_max = std::sqrt(1. - tau_min);
      const double tau = tau_min / (1. - Sqr(b_max * x));
      return {tau, 2. * Sqr(b_max) * x * Sqr(tau) / tau_min};
   }
   // logarithmic
   const double tau = std::exp((1. - x) * log_tau_min_);
   return {tau, -tau * log_tau_min_};
}

std::optional<XSection_HnonC::PhaseSpacePoint>
XSection_HnonC::phase_space(XSection_HnonC::Point const &xx) const {
   const double m1_sqr = Sqr(m1_), m2_sqr = Sqr(m2_);
   const double S = Sqr(sqrtS_);

   const auto [tau, jac_x] = sample_tau(xx[5]);
   const double shat = tau * S;
   const double shat_sqrt = std::sqrt(shat);

   PhaseSpacePoint ps;

   // parton energy: logarithmic, or with dipoles Ej ~ xx[0]^2
   const double Ej_max = 0.5*(shat - s_threshold())/shat_sqrt;
   double Ej = 0., jac_Ej = 0.;
   if (dipoles_) {
      Ej = Ej_max * Sqr(xx[0]);
      jac_Ej = 2. * Ej_max * xx[0];
   } else {
      const double Ej_min = 0.5 * dS_ * shat_sqrt;
      if (Ej_max <= Ej_min) {
         return std::nullopt;
      }
      const double log_Ej = std::log(Ej_max / Ej_min);
      Ej = Ej_min * std::exp(log_Ej * xx[0]);
      jac_Ej = Ej * log_Ej;
   }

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

   // parton polar angle, logarithmic towards both beams; with dipoles y is
   // quadratic in xx[2]
   const bool forward = xx[2] < 0.5;
   const double t = 2. * (forward ? xx[2] : 1. - xx[2]);
   // y = 1 - cos for forward, 1 + cos for backward partons, in [dC, 1]
   const double y = dipoles_ ? Sqr(t) : dC_ * std::exp(-log_dC_ * t);
   if (dipoles_ && Ej * y < min_invariant * shat_sqrt) {
      return std::nullopt;
   }
   const double cos5 = forward ? 1. - y : y - 1.;
   const double sin5 = std::sqrt(y*(2. - y));
   const double jac_cos = dipoles_ ? 4. * t : -2. * log_dC_ * y;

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
XSection_HnonC::resonant_phase_space(XSection_HnonC::Point const &xx,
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
   const auto [tau, jac_x] = sample_tau(xx[5]);
   ps.tau = tau;
   ps.v_tail = xx[6];
   ps.shat = ps.tau * S;
   ps.jac_x = jac_x;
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
   const double Ej_max = 0.5*(ps.shat - s_threshold())/shat_sqrt;
   const double Ej = p[4][0];
   const double y = 1. - std::abs(p[4][3])/Ej;
   if (Ej > Ej_max || !in_hard_region(ps)) {
      return 0.;
   }
   const double c = ps.shat - 2.*shat_sqrt*Ej;
   const double jac_E1 = Ej*std::sqrt(kallen_final(c))/c; // E1_max - E1_min
   const double jac_Ej = dipoles_
                            ? 2. * std::sqrt(Ej_max * Ej)
                            : Ej * std::log(Ej_max / (0.5 * dS_ * shat_sqrt));
   const double jac_cos = dipoles_ ? 4. * std::sqrt(y) : -2. * log_dC_ * y;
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
   if (dipoles_) {
      return Ej - std::abs(p[4][3]) >= min_invariant * std::sqrt(ps.shat);
   }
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
double XSection_HnonC::subtraction_term(PhaseSpacePoint const& ps, DiagramSubtraction::Resonance const& r) const {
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
      return 0.;
   }
   double lumi = luminosity_table_(tau);
   if (resc_x < 1.) {
      lumi -= luminosity_tails_sample(tau, resc_x, ps.v_tail);
   }

   return r.numerator(alphas_, q) * breit_wigner(p, i) * lumi / Sqr(E);
}

double XSection_HnonC::weight(PhaseSpacePoint const& ps) const {
   double ME2 = f(alphas_, ps.p);
   assert(!std::isnan(ME2));
   if (dipoles_) {
      if (dipoles_->sum) {
         ME2 -= dipoles_->sum(alphas_, ps.p);
      }
   } else if (ME2 < 0) {
      spdlog::get("console")->debug("2->3 |M|^2 is negative: {:.1e}", ME2);
      return 0.;
   }

   double res = ME2 * luminosity_table_(ps.tau) / ps.shat;
   if (ds_) {
      for (auto const& r : ds_->resonances) {
         res -= subtraction_term(ps, r);
      }
   }
   return res*to_fb/(128.*pi_sqr);
}

double XSection_HnonC::integrand(XSection_HnonC::Point const &xx) const {
   if (!ds_) {
      const auto ps = phase_space(xx);
      return ps ? weight(*ps)*ps->jacobian : 0.;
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
      return ps ? a0*weight(*ps)/density(*ps)*ps->jac_x : 0.;
   }
   auto const& r = ds_->resonances.at(channel_ - 1);
   auto contribution = [&](std::optional<PhaseSpacePoint> const& ps) {
      return ps && in_hard_region(*ps) ? ar*weight(*ps)/density(*ps)*ps->jac_x : 0.;
   };
   const auto ps = resonant_phase_space(xx, r);
   if (ps && ps->mirrorable) {
      return 0.5*(contribution(ps) + contribution(resonant_phase_space(xx, r, true)));
   }
   return contribution(ps);
}

double XSection_HnonC::luminosity_tails_sample(double tau, double x_min,
                                               double v) const {
   // int_{x_min}^1 dx/x sum_flav weight [f_i(x) f_j(tau/x) + f_i(tau/x) f_j(x)]
   // at the single point ln x = v ln x_min (jacobian -ln x_min)
   const double log_x_min = std::log(x_min);
   const double x = std::exp(v * log_x_min);
   thread_local std::vector<double> f1(13), f2(13);
   xfx_all(x, f1);
   xfx_all(tau / x, f2);
   double sum = 0.;
   for (auto const &fl : flav_) {
      const int i = pdf_index(fl.at(0)), j = pdf_index(fl.at(1));
      sum += fl.at(2) * (f1[i] * f2[j] + f2[i] * f1[j]);
   }
   return -log_x_min * sum / tau;
}
