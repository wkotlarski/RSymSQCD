#include "XSections/XSection_Dipoles.hpp"
#include "XSections/XSection_Virt.hpp"

#include "constants.hpp"
#include "mathematica_wrapper.hpp"
#include "quadrature.hpp"

#include "LHAPDF/LHAPDF.h"

#include <boost/math/quadrature/gauss.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace cs = catani_seymour;
using cs::Vec4;

namespace {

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
      process_{std::move(process)}, parameters_{parameters} {}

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
   // the correlated Borns to O(eps^2), Dminus4 = -2 eps
   const std::array<ColourCorrelators, 3> c{B.correlators(alphas, s, T, 0),
                                            B.correlators(alphas, s, T, 1),
                                            B.correlators(alphas, s, T, 2)};
   const double mu2 = Sqr(muR_);
   double sum = 0.;
   auto add_pair = [&](auto const &correlator, cs::ColouredParton const &j,
                       cs::ColouredParton const &k, double s_jk) {
      for (cs::Laurent const &t :
           {cs::I_term(j, k, s_jk, mu2), cs::I_term(k, j, s_jk, mu2)}) {
         sum -= t.finite * correlator(c[0]) -
                2. * t.single_pole * correlator(c[1]) +
                4. * t.double_pole * correlator(c[2]);
      }
   };
   auto const &in = B.incoming;
   auto const &out = process_.final_state;
   add_pair([](auto const &x) { return x.ab; }, in[0], in[1], s);
   add_pair([](auto const &x) { return x.c34; }, out[0], out[1],
            s - Sqr(m1_) - Sqr(m2_));
   for (int leg : {0, 1}) {
      for (int j : {0, 1}) {
         add_pair([leg, j](auto const &x) { return x.initial_final[leg][j]; },
                  in[leg], out[j], invariant(s, T, leg, j));
      }
   }
   return alphas / two_pi * sum;
}

std::array<double, 3> XSection_Dipoles::integrate_virtual() {
   if (kinematically_closed() || !process_.born) {
      variations_.assign(n_pdfs() - 1, 0.);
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
                                            double muF2, double rel_tol) const {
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
            const ColourCorrelators c = B.correlators(alphas, sB, T, 0);
            double r = one * c.born + c.ab * spectator_ab;
            for (int j : {0, 1}) {
               r += c.initial_final[leg][j] *
                    final(invariant(sB, T, leg, j) * scale,
                          process_.final_state[j]);
            }
            return r;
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

std::array<double, 3> XSection_Dipoles::integrate_collinear() {
   if (kinematically_closed()) {
      variations_.assign(n_pdfs() - 1, 0.);
      return {};
   }
   const double alphas = pdf_->alphasQ(muR_);
   const double rel_tol = std::pow(10., -integration_precision_);
   // K + P is linear in ln muF: with other factorisation scales among the PDF
   // tables, the slope comes from a second scale, 2 muF
   const double muF = pdf_tables_.front().muF();
   std::vector<double> log2_muF; // of muF of the tables, relative to the first
   for (PDFTable const &pdf : pdf_tables_) {
      log2_muF.push_back(std::log2(pdf.muF() / muF));
   }
   const bool vary_muF = std::any_of(log2_muF.begin(), log2_muF.end(),
                                     [](double l) { return l != 0.; });
   return integrate_tau(
      [&](double tau) {
         const double s = tau * Sqr(sqrtS_);
         const double central =
            collinear_sigmahat(alphas, s, Sqr(muF), 0.1 * rel_tol);
         const double slope =
            vary_muF
               ? collinear_sigmahat(alphas, s, Sqr(2. * muF), 0.1 * rel_tol) -
                    central
               : 0.;
         auto values = for_all_pdfs([&](Tables pdfs, Rule rule) {
            return luminosity(pdfs, tau, rule);
         });
         for (std::size_t k = 0; k < values.size(); ++k) {
            values[k] *= central + log2_muF[k] * slope;
         }
         return values;
      },
      rel_tol);
}

// ---------------------------------------------------------------------------
// real emission - dipoles
// ---------------------------------------------------------------------------

double XSection_Dipoles::dipoles(double alphas,
                                 DipoleProcess::RealMomenta const &p) const {
   const std::array<double, 2> m2{Sqr(m1_), Sqr(m2_)};
   const std::array<cs::Parton, 2> q{{{p[2], m2[0]}, {p[3], m2[1]}}};
   double sum = 0.;
   // correlator(c) selects B <T_em.T_sp>; momenta after the mapping
   auto add = [&](CorrelatedBorn const &B, cs::Dipole const &d, int leg,
                  CorrelatedBorn::Momenta const &k, auto const &correlator) {
      const double s = 2. * dot(k[0], k[1]);
      const double T = m2[0] - 2. * dot(k[0], k[2]);
      double weight = d.unpolarised;
      if (d.polarised != 0.) {
         // cos(2 phi) = 2 (e.pT)^2/pT^2 - 1
         Vec4 const &a = k[leg], &b = k[1 - leg];
         const double pT2 = (T * (m2[0] + m2[1] - s - T) - m2[0] * m2[1]) / s;
         const double e_pT =
            dot(d.e, k[2]) - 2. * dot(d.e, b) * dot(a, k[2]) / s;
         const double cos_2phi = pT2 > 0. ? 2. * Sqr(e_pT) / pT2 - 1. : 0.;
         weight += d.polarised * (1. + B.asymmetry(s, T, leg) * cos_2phi);
      }
      sum += weight * correlator(B.correlators(alphas, s, T, 0));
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
   return sum;
}

std::array<double, 3> XSection_Dipoles::integrate_real(double reference) {
   XSection_HnonC::Dipoles subtraction;
   if (process_.has_dipoles()) {
      subtraction.sum = [this](double alphas,
                               DipoleProcess::RealMomenta const &p) {
         return dipoles(alphas, p);
      };
   }
   XSection_HnonC hard(parameters_, m1_, m2_, process_.real, subtraction, flav_,
                       integration_precision_, integration_verbosity_,
                       process_.diagram_subtraction);
   const auto result = hard.integrate(std::nullopt, reference);
   variations_ = hard.variations();
   return result;
}
