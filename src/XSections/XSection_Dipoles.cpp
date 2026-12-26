#include "XSections/XSection_Dipoles.hpp"
#include "XSections/XSection_Virt.hpp"

#include "constants.hpp"
#include "mathematica_wrapper.hpp"
#include "quadrature.hpp"

#include "LHAPDF/LHAPDF.h"
#include "cuba.h"
#include "spdlog/spdlog.h"

#include <boost/math/quadrature/gauss.hpp>

#include <algorithm>
#include <cmath>
#include <execution>
#include <stdexcept>
#include <utility>

namespace cs = catani_seymour;
using cs::Vec4;

namespace {

/// Points with 2 p_a.p_5/shat below this are left out: there, the cancellation
/// between real emission and dipoles is lost to rounding errors (from ~1e-13).
/// The cross section doesn't change between 1e-8 and 1e-11
constexpr double min_invariant = 1e-10;

/// number of points Vegas passes to the integrand in one call
constexpr int nvec = 10'000;

int forwarder(const int *, const double xx[][5], const int *, double *ff,
              void *userdata, int const *n, int const *, double const *,
              int const *) {
   auto const *points = reinterpret_cast<XSection_Dipoles::Point const *>(xx);
   std::transform(
      std::execution::par_unseq, points, points + *n, ff,
      [userdata](XSection_Dipoles::Point const &x) {
         return static_cast<XSection_Dipoles *>(userdata)->integrand(x);
      });
   return 0;
}

double dot(Vec4 const &a, Vec4 const &b) {
   return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
}

} // namespace

XSection_Dipoles::XSection_Dipoles(XSectionParameters const &parameters,
                                   double m1, double m2, DipoleProcess process,
                                   std::vector<std::array<int, 3>> const &flav,
                                   int integration_precision,
                                   int integration_verbosity)
    : XSection{parameters,           m1, m2, flav, integration_precision,
               integration_verbosity},
      process_{std::move(process)} {}

double XSection_Dipoles::invariant(double s, double T, int leg, int j) const {
   // 2 p[0].p[2] = 2 p[1].p[3] + m1^2 - m2^2 = m1^2 - T
   if (leg == j) {
      return (leg == 0 ? Sqr(m1_) : Sqr(m2_)) - T;
   }
   return s + T - (leg == 0 ? Sqr(m1_) : Sqr(m2_));
}

double XSection_Dipoles::integrate_over_T(
   double s, std::function<double(double)> const &f) const {
   if (s <= s_threshold()) {
      return 0.;
   }
   // T = m1^2 - sqrt(s) (E1 - |p| cos), |p| cos = E1 tanh(eta): flat for the
   // peaks 1/(T - m1^2), 1/(U - m2^2) at s >> m^2. A fixed rule, so that the
   // cancellation at the end of a plus distribution isn't disturbed
   const double sqrt_s = std::sqrt(s);
   const double E1 = 0.5 * (s + Sqr(m1_) - Sqr(m2_)) / sqrt_s;
   const double p = 0.5 * std::sqrt(kallen_final(s)) / sqrt_s;
   const double eta_max = std::atanh(p / E1);
   const double integral =
      boost::math::quadrature::gauss<double, 30>::integrate(
         [&](double eta) {
            const double c = std::tanh(eta);
            return f(Sqr(m1_) - sqrt_s * E1 * (1. - c)) * (1. - c * c);
         },
         -eta_max, eta_max);
   return integral * sqrt_s * E1 / (16. * pi * s * s);
}

// ---------------------------------------------------------------------------
// virtual corrections + I
// ---------------------------------------------------------------------------

double XSection_Dipoles::insertion_I(double alphas, double s, double T) const {
   CorrelatedBorn const &B = *process_.born;
   const ColourCorrelators c = B.correlators(s, T);
   const double mu2 = Sqr(muR_);
   cs::Laurent I;
   auto add_pair = [&](double correlator, cs::ColouredParton const &j,
                       cs::ColouredParton const &k, double s_jk) {
      for (cs::Laurent const &t :
           {cs::I_term(j, k, s_jk, mu2), cs::I_term(k, j, s_jk, mu2)}) {
         I.double_pole -= correlator * t.double_pole;
         I.single_pole -= correlator * t.single_pole;
         I.finite -= correlator * t.finite;
      }
   };
   auto const &in = B.incoming;
   auto const &out = process_.final_state;
   add_pair(c.ab, in[0], in[1], s);
   add_pair(c.c34, out[0], out[1], s - Sqr(m1_) - Sqr(m2_));
   for (int leg : {0, 1}) {
      for (int j : {0, 1}) {
         add_pair(c.initial_final[leg][j], in[leg], out[j],
                  invariant(s, T, leg, j));
      }
   }
   // the Born to O(eps^2), Dminus4 = -2 eps
   return alphas / two_pi *
          (I.finite * B.born(alphas, s, T, 0) -
           2. * I.single_pole * B.born(alphas, s, T, 1) +
           4. * I.double_pole * B.born(alphas, s, T, 2));
}

std::array<double, 3> XSection_Dipoles::integrate_virtual() {
   if (kinematically_closed() || !process_.born) {
      return {};
   }
   initialize_loop_library();
   const double alphas = pdf_->alphasQ(muR_);
   const double rel_tol = std::pow(10., -integration_precision_);
   auto sigmahat = [&](double s) {
      return integrate_T(
                s,
                [&](double T) {
                   return virtual_finite_part(process_.virt, alphas, s, T, muR_,
                                              false) +
                          insertion_I(alphas, s, T);
                },
                0.1 * rel_tol) /
             (16. * pi * s * s);
   };
   return convolve_with_luminosity(sigmahat, rel_tol, true);
}

// ---------------------------------------------------------------------------
// K + P
// ---------------------------------------------------------------------------

double XSection_Dipoles::collinear_sigmahat(double alphas, double s,
                                            double rel_tol) const {
   const double muF2 = Sqr(muF_);
   const double x0 = s_threshold() / s;
   double sum = 0.;
   for (int leg : {0, 1}) {
      if (!process_.splittings[leg]) {
         continue;
      }
      CorrelatedBorn const &B = process_.splittings[leg]->born;
      const cs::CollinearRemainder R(process_.splittings[leg]->splitting,
                                     B.incoming[leg].nf);
      // Born times a term of <1> and the spectator terms at the Born energy sB;
      // scale: from the invariants after to those before the splitting
      auto integral = [&](double sB, double scale, double one,
                          auto const &final, auto const &initial) {
         const double spectator_ab = initial(sB * scale);
         return integrate_over_T(sB, [&](double T) {
            const ColourCorrelators c = B.correlators(sB, T);
            double r = one + c.ab * spectator_ab;
            for (int j : {0, 1}) {
               r += c.initial_final[leg][j] *
                    final(invariant(sB, T, leg, j) * scale,
                          process_.final_state[j]);
            }
            return r * B.born(alphas, sB, T, 0);
         });
      };
      auto plus = [&](double x) {
         return integral(
            s, 1., R.born_plus(x),
            [&](double sja, cs::ColouredParton const &j) {
               return R.final_plus(x, sja, j, muF2);
            },
            [&](double sab) { return R.initial_plus(x, sab, muF2); });
      };
      auto continuum = [&](double x) {
         return integral(
            x * s, 1. / x, R.born_continuum(x),
            [&](double sja, cs::ColouredParton const &j) {
               return R.final_continuum(x, sja, j, muF2);
            },
            [&](double sab) { return R.initial_continuum(x, sab, muF2); });
      };
      auto over_x = [&](auto const &f, double a, double b) {
         // x = a + (b - a) t^2 (3 - 2 t): logarithms at x -> 1, threshold at x0
         return quadrature::adaptive_gauss_kronrod(
                   std::function<double(double)>([&](double t) {
                      const double u = t * t * (3. - 2. * t);
                      return f(a + (b - a) * u) * (b - a) * 6. * t * (1. - t);
                   }),
                   0., 1., rel_tol, 1, 2000, rel_tol)
            .value;
      };
      if (R.diagonal()) {
         sum +=
            over_x([&](double x) { return continuum(x) - plus(x); }, x0, 1.);
         sum -= over_x(plus, 0., x0);
         sum += integral(
            s, 1., R.born_delta(),
            [&](double sja, cs::ColouredParton const &j) {
               return R.final_delta(sja, j, muF2);
            },
            [&](double sab) { return R.initial_delta(sab, muF2); });
      } else {
         sum += over_x(continuum, x0, 1.);
      }
   }
   return sum * alphas / two_pi;
}

std::array<double, 3> XSection_Dipoles::integrate_collinear() const {
   if (kinematically_closed()) {
      return {};
   }
   const double alphas = pdf_->alphasQ(muR_);
   const double rel_tol = std::pow(10., -integration_precision_);
   return convolve_with_luminosity(
      [&](double s) { return collinear_sigmahat(alphas, s, 0.1 * rel_tol); },
      rel_tol);
}

// ---------------------------------------------------------------------------
// real emission - dipoles
// ---------------------------------------------------------------------------

std::array<double, 2>
XSection_Dipoles::real_and_dipoles(double alphas,
                                   DipoleProcess::RealMomenta const &p) const {
   const double R = process_.real(alphas, p);
   const std::array<double, 2> m2{Sqr(m1_), Sqr(m2_)};
   const std::array<cs::Parton, 2> q{{{p[2], m2[0]}, {p[3], m2[1]}}};
   double D = 0.;
   // correlator(c) selects <T_em.T_sp>; momenta after the mapping
   auto add = [&](CorrelatedBorn const &B, cs::Dipole const &d, int leg,
                  CorrelatedBorn::Momenta const &k, auto const &correlator) {
      const double s = 2. * dot(k[0], k[1]);
      const double T = m2[0] - 2. * dot(k[0], k[2]);
      double weight = d.unpolarised;
      if (d.polarised != 0.) {
         weight += d.polarised * B.polarisation(k, leg, d.e);
      }
      D += weight * correlator(B.correlators(s, T)) * B.born(alphas, s, T, 0);
   };
   if (process_.born) { // soft gluon: dipoles with emitters in the final state
      CorrelatedBorn const &B = *process_.born;
      for (int j : {0, 1}) {
         const auto type =
            process_.final_state[j].type == cs::PartonType::MassiveScalar
               ? cs::FinalEmitter::Scalar
               : cs::FinalEmitter::Fermion;
         CorrelatedBorn::Momenta k{p[0], p[1], p[2], p[3]};
         const auto d = cs::final_final(alphas, p[4], q[j], q[1 - j], type);
         k[2 + j] = d.emitter;
         k[3 - j] = d.spectator;
         add(B, d, 0, k, [](auto const &c) { return c.c34; });
         for (int leg : {0, 1}) {
            k = {p[0], p[1], p[2], p[3]};
            const auto f = cs::final_initial(alphas, p[4], q[j], p[leg], type);
            k[2 + j] = f.emitter;
            k[leg] = f.spectator;
            add(B, f, leg, k,
                [&](auto const &c) { return c.initial_final[leg][j]; });
         }
      }
   }
   for (int leg : {0, 1}) {
      if (!process_.splittings[leg]) {
         continue;
      }
      const cs::InitialSplitting splitting =
         process_.splittings[leg]->splitting;
      CorrelatedBorn const &B = process_.splittings[leg]->born;
      Vec4 const &a = p[leg], &b = p[1 - leg];
      for (int j : {0, 1}) {
         CorrelatedBorn::Momenta k{p[0], p[1], p[2], p[3]};
         const auto d = cs::initial_final(alphas, p[4], a, q[j], splitting);
         k[leg] = d.emitter;
         k[2 + j] = d.spectator;
         add(B, d, leg, k,
             [&](auto const &c) { return c.initial_final[leg][j]; });
      }
      const auto d = cs::initial_initial(alphas, p[4], a, b, splitting);
      const cs::InitialInitialRecoil recoil(p[4], a, b);
      CorrelatedBorn::Momenta k{p[0], p[1], recoil(p[2]), recoil(p[3])};
      k[leg] = d.emitter;
      add(B, d, leg, k, [](auto const &c) { return c.ab; });
   }
   return {R, D};
}

double XSection_Dipoles::integrand(Point const &u) const {
   // tau = tau0/(1 - b^2)
   const double tau0 = s_threshold() / Sqr(sqrtS_);
   const double b_max = std::sqrt(1. - tau0);
   const double b = b_max * u[0];
   const double tau = tau0 / (1. - b * b);
   double w = b_max * 2. * b * tau * tau / tau0;
   const double s = tau * Sqr(sqrtS_), sqrt_s = std::sqrt(s);
   // parton energy sqrt(s) y/2, denser at y -> 0; its angle denser towards both
   // beams: 1 -+ cos = t^2
   const double y_max = 1. - tau0 / tau;
   const double y = y_max * u[1] * u[1];
   w *= 2. * y_max * u[1];
   const bool backward = u[2] < 0.5;
   const double t = backward ? 2. * u[2] : 2. * (1. - u[2]);
   w *= 4. * t;
   if (0.5 * y * t * t < min_invariant) {
      return 0.;
   }
   const double cos5 = (backward ? -1. : 1.) * (1. - t * t);
   const double sin5 = t * std::sqrt(2. - t * t);
   const double E5 = 0.5 * y * sqrt_s;
   const Vec4 p5{E5, E5 * sin5, 0., E5 * cos5};
   // decay of the pair with mass M in its rest frame, boosted by -p5
   const double M2 = s * (1. - y), M = std::sqrt(M2), E = sqrt_s - E5;
   const double e1 = 0.5 * (M2 + Sqr(m1_) - Sqr(m2_)) / M;
   const double k = 0.5 * std::sqrt(std::max(0., kallen_final(M2))) / M;
   const double c = 2. * u[3] - 1., phi = two_pi * u[4];
   const double st = std::sqrt(1. - c * c);
   const Vec4 r{e1, k * st * std::cos(phi), k * st * std::sin(phi), k * c};
   const double rp = -(r[1] * p5[1] + r[3] * p5[3]);
   const double g = (e1 + rp / (E + M)) / M;
   const Vec4 p3{(E * e1 + rp) / M, r[1] - g * p5[1], r[2], r[3] - g * p5[3]};
   const DipoleProcess::RealMomenta p{
      {{0.5 * sqrt_s, 0., 0., 0.5 * sqrt_s},
       {0.5 * sqrt_s, 0., 0., -0.5 * sqrt_s},
       p3,
       {E - p3[0], -p5[1] - p3[1], -p3[2], -p5[3] - p3[3]},
       p5}};
   // dPhi3 = dM^2/(2 pi) y/(8 pi) dcos5/2 2k/(8 pi M) dcos/2 dphi/(2 pi)
   w *= s / two_pi * y / (8. * pi) * 0.5 * 2. * k / (8. * pi * M);
   const auto [R, D] = real_and_dipoles(alphas_, p);
   return w * luminosity_table_(tau) * (R - D) / (2. * s) * to_fb;
}

std::array<double, 3> XSection_Dipoles::integrate_real(double reference) {
   if (kinematically_closed()) {
      return {};
   }
   alphas_ = pdf_->alphasQ(muR_);
   pdf_x_knots(); // fill the cache of the PDF knots before the threads read it
   luminosity_table_ =
      LuminosityTable([this](double tau) { return luminosity(tau); },
                      s_threshold() / Sqr(sqrtS_), integration_verbosity_ > 0);
   const double accuracy_rel = std::pow(10., -integration_precision_);
   const double accuracy_abs =
      std::max(1e-300, accuracy_rel * std::abs(reference));
   // evaluated in parallel threads (see forwarder), not in Cuba's processes
   const int no_workers = 0, core_points = 10'000;
   cubacores(&no_workers, &core_points);
   double integral[1], error[1], prob[1];
   long long int neval;
   int fail;
   llVegas(
      std::tuple_size_v<Point>, 1,
      reinterpret_cast<integrand_t>(reinterpret_cast<void (*)()>(forwarder)),
      this, nvec, accuracy_rel, accuracy_abs,
      std::clamp(integration_verbosity_, 0, 3), /*seed*/ 0,
      /*mineval*/ 10'000, /*maxeval*/ 1'000'000'000, /*nstart*/ 50'000,
      /*nincrease*/ 25'000, /*nbatch*/ nvec, /*gridno*/ 0, "", nullptr, &neval,
      &fail, integral, error, prob);
   if (fail < 0) {
      throw std::runtime_error("the integration of the real emission failed "
                               "(Vegas: dimension out of range)");
   }
   if (fail > 0) {
      spdlog::get("console")->warn("Real emission - dipoles: the accuracy "
                                   "wasn't reached with {} evaluations",
                                   neval);
   }
   if (integration_verbosity_ > 0) {
      spdlog::get("console")->info("real emission - dipoles: {} evaluations",
                                   neval);
   }
   return {integral[0], error[0], prob[0]};
}
