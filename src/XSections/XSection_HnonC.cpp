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
#include <vector>

// @todo this is absolutely necessary but I don't know why
// without it the uu -> uLuRg gives for BMP1 57.1.. +/- 0.005
// with it                                   57.8.. +/- 0.005

namespace {

// number of points Vegas passes to the integrand in one call; they are
// evaluated in parallel
constexpr int nvec_ {10'000};

// x[*nvec][*ndim] and f[*nvec][*ncomp]
int forwarder(const int*, const double xx[][7],
   const int*, double ff[], void *userdata,
   int const* nvec, int const*, double const*, int const*) {
   std::vector<std::array<double, 7>> input;
   input.reserve(*nvec);
   for(int i=0; i<*nvec; ++i) {
      input.emplace_back(reinterpret_cast<std::array<double, 7> const&>(xx[i]));
   }
   std::transform(
      std::execution::par_unseq,
      std::begin(input),
      std::end(input),
      ff,
      [&userdata](std::array<double, 7> const& x) -> double {
         return static_cast<XSection_HnonC*>(userdata)->integrand(x);
      }
   );
   return 0;
}

} // anonymous

std::array<double, 3> XSection_HnonC::integrate() {

   //  integral dimension, number of integrands
   static constexpr int ndim = 7;
   static constexpr int ncomp = 1;
   //  accuraccy
   const double accuracy_rel {std::pow(10., -integration_precision_)};
   static constexpr double accuracy_abs {1e-12};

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

   // the integrand is evaluated in parallel threads (see forwarder), not in
   // Cuba's forked workers
   const int nn = 0;
   const int pn = 10'000; // this is Cuba's default, see arXiv:1408.6373
   cubacores(&nn, &pn);

   alphas_ = pdf_->alphasQ(muR_);

   llVegas(ndim, ncomp, (integrand_t)forwarder, this, nvec_,
      accuracy_rel, accuracy_abs, integration_verbosity_, seed,
      neval_min, neval_max, nstart, nincrease, nbatch,
      gridno, state_file, nullptr,
      &neval, &fail, integral, error, prob );

   std::array <double, 3> result_finite
      {integral[0], error[0], prob[0]};

   return result_finite;
}

/*
 *  2 -> 3 phase space (squarks 1 and 2 with mass m1_, massless parton j)
 *  with variables that make the soft and collinear cuts the edges of the
 *  unit cube and flatten the singularities there:
 *
 *  xx[5], xx[6]: Bjorken x1, x2 (linear)
 *  xx[0]:        ln(E_j), E_j in [dS sqrt(shat)/2, E_j^max] (soft singularity ~ 1/E_j)
 *  xx[1]:        E_1 between its kinematic limits (linear)
 *  xx[2]:        polar angle of the parton w.r.t. the beam, as ln(1 - cos) for
 *                xx[2] < 1/2 and ln(1 + cos) for xx[2] > 1/2, both in [dC, 1]
 *                (collinear singularities ~ 1/(1 -/+ cos), cut at 1 -/+ cos = dC)
 *  xx[3]:        azimuth of the parton
 *  xx[4]:        azimuth of squark 1 around the parton (the angle between them
 *                is fixed by E_j and E_1)
 *
 *  In the partonic CMS (all energies there)
 *     dPS3 = 1/(32 (2 pi)^5) dE_j dE_1 dcos(theta_j) dphi_j dpsi_1,
 *  i.e. 1/(128 pi^2) times dE_j dE_1 (dcos/pi) dphi_j dpsi_1 in units of xx.
 *  The integration over the soft and collinear regions is done in XSection_SC.
 *
 *  3-body kinematics based on
 *  http://www.t39.ph.tum.de/T39_files/T39_people_files/duell_files/Dipl-MultiPion.pdf
 */
double XSection_HnonC::integrand(std::array<double, 7> const& xx) const {
   const double m_sqr = Sqr(m1_);
   const double S = Sqr(sqrtS_);

   // Bjorken x
   const double tau_min = 4.*m_sqr/S;
   const double x1 = tau_min      + (1. - tau_min)     *xx[5];
   const double x2 = tau_min/x1   + (1. - tau_min/x1)  *xx[6];
   const double shat = x1*x2*S;
   const double shat_sqrt = std::sqrt(shat);
   const double jac_x = (1. - tau_min)*(1. - tau_min/x1);

   // parton energy, logarithmic
   const double Ej_min = 0.5*dS_*shat_sqrt;
   const double Ej_max = 0.5*shat_sqrt - 2.*m_sqr/shat_sqrt;
   if (Ej_max <= Ej_min) {
      return 0.;
   }
   const double log_Ej = std::log(Ej_max/Ej_min);
   const double Ej = Ej_min*std::exp(log_Ej*xx[0]);
   const double jac_Ej = Ej*log_Ej;

   // energy of squark 1, Eq. 4.5 of the reference above
   const double c = shat - 2.*shat_sqrt*Ej;
   const double sqrtc = std::sqrt(Sqr(c) - 4.*c*m_sqr);
   const double E1_max = ((shat_sqrt - Ej)*c + Ej*sqrtc)/(2.*c);
   const double E1_min = ((shat_sqrt - Ej)*c - Ej*sqrtc)/(2.*c);
   const double E1 = E1_min + (E1_max - E1_min)*xx[1];
   const double jac_E1 = E1_max - E1_min;

   // angle between squark 1 and the parton
   const double p1 = std::sqrt((E1 - m1_)*(E1 + m1_));
   const double cosx = (shat - 2*shat_sqrt*(E1 + Ej) + 2.*Ej*E1)/(2.*Ej*p1);
   // check if due to numerics |cos(x)| is not > 1
   if (cosx > 1 || cosx < -1) {
      spdlog::get("console")->warn("Skipping a phase space point in the 3-body kinematics (1-|cos(θ)|={:.1e})", 1 - std::abs(cosx));
      return 0.;
   }
   const double sinx = std::sqrt((1. - cosx)*(1. + cosx));

   // parton polar angle, logarithmic towards both beams
   const double log_dC = -std::log(dC_);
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

   // momenta: incoming partons, squark 1, squark 2, outgoing parton
   std::array<std::array<double, 4>, 5> p;
   p[0] = {0.5*shat_sqrt, 0., 0.,  0.5*shat_sqrt};
   p[1] = {0.5*shat_sqrt, 0., 0., -0.5*shat_sqrt};
   p[2][0] = E1;
   p[4][0] = Ej;
   for (int i = 0; i < 3; ++i) {
      p[4][i+1] = Ej*n[i];
      p[2][i+1] = p1*(cosx*n[i] + sinx*(cos_psi*e1[i] + sin_psi*e2[i]));
   }
   p[3][0] = shat_sqrt - E1 - Ej;
   for (int i = 1; i < 4; ++i) {
      p[3][i] = - p[2][i] - p[4][i];
   }

   assert(std::abs(
      (Sqr(p[2][0]) - Sqr(p[2][1]) - Sqr(p[2][2]) - Sqr(p[2][3]))/m_sqr - 1) < 1e-10
         && p[2][0] >= m1_
   );

   double ME2 = f(alphas_, p);
   assert(!std::isnan(ME2));
   if (ME2 < 0) {
      spdlog::get("console")->debug("2->3 |M|^2 is negative: {:.1e}", ME2);
      return 0.;
   }

   double pdf_flux = 0.0;
   for (const auto& fl : flav_) {
      pdf_flux += fl.at(2) * pdf_->xfxQ(fl.at(0), x1, muF_) * pdf_->xfxQ(fl.at(1), x2, muF_);
   }

   const double jacobian = jac_x*jac_Ej*jac_E1*jac_cos/pi;

   return ME2 * to_fb/shat/(128.*pi_sqr) * pdf_flux/(x1*x2) * jacobian;
}
