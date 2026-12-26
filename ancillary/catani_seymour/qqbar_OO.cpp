// First check of the Catani-Seymour subtraction: q qbar -> O O (+ g) in the
// sgluon simplified model, NLO correction of the hadronic cross section, for a
// comparison with the slicing result of
//    RSymSQCD <card> --subprocess=qqbar_OO
//
// Usage: qqbar_OO m_O mu_R mu_F [points per shift [cut on 2 E5/sqrt(s)]]
//
// The Born has one colour structure (q qbar -> g* -> O O), so that the colour
// correlations are numbers times the Born, and no incoming gluons, so no spin
// correlations. The integrated dipoles are written for this case only: emitters
// q (massless, incoming) and O (as a squark with C_F -> C_A, [CDST] app. C).

#include "Li2.hpp"
#include "catani_seymour/dipoles.hpp"
#include "loop_functions.hpp"
#include "models/Sgluons.hpp"

#include "LHAPDF/LHAPDF.h"
#include <boost/math/quadrature/gauss.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <random>
#include <vector>

namespace cs = catani_seymour;
using cs::Vec4;
using polylogarithm::Li2;

namespace {

constexpr double pi = 3.141592653589793238462643383279502884;
constexpr double CA = 3., CF = 4. / 3.;
constexpr double to_fb = 3.893793656e11;
constexpr double sqrtS = 13600., m_top = 172.5;

// T_k.T_l: a, b = q, qbar in an octet; 3, 4 = O O in the same octet
constexpr double Tab = CA / 2. - CF, T34 = -CA / 2., Tfi = -CA / 4.;
static_assert(CF + Tab + 2. * Tfi < 1e-12 && CF + Tab + 2. * Tfi > -1e-12);
static_assert(CA + T34 + 2. * Tfi == 0.);

double sqr(double x) { return x * x; }
double dot(Vec4 const &a, Vec4 const &b) {
   return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
}

/// integral over [a, b]; gauss_ends: with a substitution that softens both ends
template <int N, class F> double gauss(F const &f, double a, double b) {
   return boost::math::quadrature::gauss<double, N>::integrate(f, a, b);
}
template <int N, class F> double gauss_ends(F const &f, double a, double b) {
   return gauss<N>(
      [&](double t) {
         const double u = t * t * (3. - 2. * t);
         return f(a + (b - a) * u) * (b - a) * 6. * t * (1. - t);
      },
      0., 1.);
}

// Laurent series in eps: coefficients of eps^-2, eps^-1, eps^0
struct Laurent {
   double m2{0.}, m1{0.}, f{0.};
   Laurent operator+(Laurent const &o) const {
      return {m2 + o.m2, m1 + o.m1, f + o.f};
   }
   Laurent operator*(double c) const { return {c * m2, c * m1, c * f}; }
};
/// times exp(eps L)
Laurent times_scale(Laurent const &a, double L) {
   return {a.m2, a.m1 + L * a.m2, a.f + L * a.m1 + 0.5 * L * L * a.m2};
}

// --- I operator, [CDST] eqs. (insop), (insop1), (insop2)

constexpr double gamma_q = 1.5 * CF, gamma_O = 2. * CA;
const double K_q = (3.5 - pi * pi / 6.) * CF;
const double K_O = (4. - pi * pi / 6.) * CA;

/// V^(S)(s, m, 0) = V^(S)(s, 0, m)
Laurent VS_one_mass(double s, double m2) {
   const double Q2 = s + m2, l = std::log(m2 / s), ls = std::log(s / Q2);
   return {0.5, 0.5 * l,
           -0.25 * l * l - pi * pi / 12. - 0.5 * l * ls -
              0.5 * std::log(m2 / Q2) * ls};
}

/// V^(S) + V^(NS) of the scalar for equal masses of emitter and spectator
Laurent V_scalar_massive(double s, double m2) {
   const double Q2 = s + 2. * m2, Q = std::sqrt(Q2), m = std::sqrt(m2);
   const double v = std::sqrt(1. - sqr(2. * m2 / s));
   const double rho = std::sqrt((1. - v) / (1. + v));
   const double r = 2. * (m2 / Q2) / (1. - 2. * m2 / Q2);
   const double rho_n2 = (1. - v + r) / (1. + v + r);
   const double lr = std::log(rho), lQs = std::log(Q2 / s);
   Laurent res{0., lr / v,
               (-0.5 * sqr(std::log(rho_n2)) - pi * pi / 6. + lr * lQs) / v};
   const double r2 = rho * rho;
   res.f += gamma_O / CA * std::log(s / Q2) -
            2. * std::log((sqr(Q - m) - m2) / Q2) + 4. * m * (m - Q) / s +
            pi * pi / 2. +
            (std::log(r2) * std::log(1. + r2) + 2. * Li2(r2) -
             2. * Li2(1. - rho_n2) - pi * pi / 6.) /
               v;
   return res;
}

double VNS_scalar_massless_spectator(double s, double m2) {
   const double Q2 = s + m2, l = std::log(s / Q2);
   return gamma_O / CA * l + pi * pi / 6. - Li2(s / Q2) - 2. * l;
}

double VNS_quark_massive_spectator(double s, double m2) {
   const double Q = std::sqrt(s + m2), m = std::sqrt(m2);
   return gamma_q / CF *
             (std::log(s / (Q * Q)) - 2. * std::log((Q - m) / Q) -
              2. * m / (Q + m)) +
          pi * pi / 6. - Li2(s / (Q * Q));
}

/// [T_j^2 (mu^2/s)^eps (V - pi^2/3) + Gamma + gamma ln(mu^2/s) + gamma + K]
/// / T_j^2
Laurent bracket(Laurent V, double L, double T2, Laurent const &Gamma,
                double gamma, double K) {
   V.f -= pi * pi / 3.;
   Laurent r = times_scale(V, L) + Gamma * (1. / T2);
   r.f += (gamma * L + gamma + K) / T2;
   return r;
}

/// <I>/Born in units of alpha_s/(2 pi) (4 pi)^eps/Gamma(1 - eps)
Laurent I_operator(double s, double T, double m2, double mu2) {
   const double U = 2. * m2 - s - T;
   const Laurent Gamma_O{0., CA, CA * (std::log(m2 / mu2) - 2.)};
   const Laurent Gamma_q{0., gamma_q, 0.};
   const double s34 = s - 2. * m2;
   Laurent sum = bracket(V_scalar_massive(s34, m2), std::log(mu2 / s34), CA,
                         Gamma_O, gamma_O, K_O) *
                 (2. * T34);
   for (double sja : {m2 - T, m2 - U}) { // each for two pairs (j, a)
      const double L = std::log(mu2 / sja);
      Laurent V = VS_one_mass(sja, m2);
      Laurent Vj = V, Va = V;
      Vj.f += VNS_scalar_massless_spectator(sja, m2);
      Va.f += VNS_quark_massive_spectator(sja, m2);
      sum = sum + (bracket(Vj, L, CA, Gamma_O, gamma_O, K_O) +
                   bracket(Va, L, CF, Gamma_q, gamma_q, K_q)) *
                     (2. * Tfi);
   }
   Laurent ab = times_scale({1., gamma_q / CF, 0.}, std::log(mu2 / s));
   ab.f += -pi * pi / 3. + (gamma_q + K_q) / CF;
   return (sum + ab * (2. * Tab)) * -1.;
}

// --- K + P of one incoming quark, in units of alpha_s/(2 pi).
// Born kinematics with s = x shat; the functions multiply the Born there.

/// part at x < 1: coefficient of the Born at x shat
double KP_continuum(double x, double s, double T, double m2, double muF2) {
   const double y = 1. - x, ly = std::log(y);
   const double Preg = -CF * (1. + x);
   const double U = 2. * m2 - s - T;
   double k = CF * (2. / y - (1. + x)) * std::log(y / x) + CF * y; // Kbar
   double p = Tab * std::log(muF2 / s);
   for (double sja_t : {m2 - T, m2 - U}) { // 2 (x p_a).p_j
      const double mu2 = m2 * x / sja_t;   // m_j^2/s_ja with the original p_a
      const double cK =
         2. / y * ly - 2. / y * (1. + std::log(y + mu2)); // K_j for scalars
      k -= Tfi * cK;
      k -= Tfi / CF * Preg * std::log(y / (y + mu2));
      p += Tfi * std::log(muF2 / sja_t);
   }
   k -= Tab * (Preg / CF * ly + 2. * ly / y);
   return k + (1. + x * x) / y * p;
}

/// subtraction of the plus distributions at x: coefficient of the Born at shat
double KP_plus(double x, double s, double T, double m2, double muF2) {
   const double y = 1. - x, ly = std::log(y);
   const double U = 2. * m2 - s - T;
   double k = CF * 2. / y * std::log(y / x);
   double p = Tab * std::log(muF2 / s);
   for (double sja : {m2 - T, m2 - U}) {
      const double mu2 = m2 / sja;
      k -= Tfi * (2. / y * ly - 2. / y * (1. + std::log(y + mu2)));
      p += Tfi * std::log(muF2 / sja);
   }
   k -= Tab * 2. * ly / y;
   return k + (1. + x * x) / y * p;
}

/// coefficient of delta(1 - x)
double KP_delta(double s, double T, double m2) {
   const double U = 2. * m2 - s - T, m = std::sqrt(m2);
   double k = -(gamma_q + K_q - 5. / 6. * pi * pi * CF);
   for (double sja : {m2 - T, m2 - U}) {
      const double Q = std::sqrt(sja + m2);
      k -= Tfi * -2.; // K_j for scalars
      k -= Tfi / CF * gamma_q *
           (std::log((sja - 2. * m * Q + 2. * m2) / sja) + 2. * m / (Q + m));
   }
   return k + Tab * pi * pi / 3.;
}

// --- luminosity sum_q (q qbar + qbar q)

class Luminosity {
 public:
   Luminosity(LHAPDF::PDF const &pdf, double muF, double tau0)
       : log_tau0_{std::log(tau0)}, table_(n + 1) {
      std::vector<double> f1(13), f2(13);
      for (int i = 0; i < n; ++i) { // L(1) = 0
         const double tau = std::exp(log_tau0_ * (1. - double(i) / n));
         const double l = -std::log(tau);
         double sum = 0.;
         constexpr int pieces = 40;
         for (int k = 0; k < pieces; ++k) {
            sum += gauss<10>(
               [&](double u) {
                  const double x = std::exp(-l * u);
                  pdf.xfxQ(x, muF, f1);
                  pdf.xfxQ(tau / x, muF, f2);
                  double r = 0.;
                  for (int q = 1; q <= 5; ++q) {
                     r += f1[6 + q] * f2[6 - q] + f1[6 - q] * f2[6 + q];
                  }
                  return r;
               },
               double(k) / pieces, double(k + 1) / pieces);
         }
         table_[i] = sum * l / tau;
      }
   }
   double operator()(double tau) const { // cubic interpolation in ln tau
      const double t = (1. - std::log(tau) / log_tau0_) * n;
      const int i = std::clamp(static_cast<int>(t) - 1, 0, n - 3);
      const double d = t - i;
      auto f = [&](int j) { return table_[i + j]; };
      return -f(0) * (d - 1.) * (d - 2.) * (d - 3.) / 6. +
             f(1) * d * (d - 2.) * (d - 3.) / 2. -
             f(2) * d * (d - 1.) * (d - 3.) / 2. +
             f(3) * d * (d - 1.) * (d - 2.) / 6.;
   }

 private:
   static constexpr int n = 1000;
   double log_tau0_;
   std::vector<double> table_;
};

struct Setup {
   Sgluons model;
   double m2, muR, muF, alphas;
   double tau0;
};

/// integral of f(s, T) |M|^2 over the 2-body phase space, with the flux
template <class F> double born_integral(double s, double m2, F const &f) {
   if (s <= 4. * m2) {
      return 0.;
   }
   const double beta = std::sqrt(1. - 4. * m2 / s);
   // f(s, T) is symmetric in T <-> U here
   return 2. *
          gauss<15>([&](double c) { return f(m2 - 0.5 * s * (1. - beta * c)); },
                    0., 1.) *
          0.5 * s * beta / (16. * pi * s * s);
}

/// integral over tau with the variable beta = sqrt(1 - tau0/tau)
template <class F> double tau_integral(double tau0, F const &f) {
   return gauss<30>(
             [&](double b) {
                const double tau = tau0 / (1. - b * b);
                return 2. * b * tau * tau / tau0 * f(tau);
             },
             0., std::sqrt(1. - tau0)) *
          to_fb;
}

// --- real emission minus dipoles

struct RealPoint {
   Vec4 a, b, p3, p4, i;
};

RealPoint real_point(double s, double m2, double y, double c5, double c,
                     double phi) {
   const double rs = std::sqrt(s), e5 = 0.5 * y * rs;
   const Vec4 i{e5, e5 * std::sqrt((1. - c5) * (1. + c5)), 0., e5 * c5};
   const double E = rs - e5, M = std::sqrt(s * (1. - y));
   const double e3 = 0.5 * M, k = std::sqrt(e3 * e3 - m2);
   const double st = std::sqrt(1. - c * c);
   const Vec4 r{e3, k * st * std::cos(phi), k * st * std::sin(phi), k * c};
   const double rp = -(r[1] * i[1] + r[2] * i[2] + r[3] * i[3]);
   const double g = (r[0] + rp / (E + M)) / M;
   RealPoint p;
   p.a = {0.5 * rs, 0., 0., 0.5 * rs};
   p.b = {0.5 * rs, 0., 0., -0.5 * rs};
   p.i = i;
   p.p3 = {(E * r[0] + rp) / M, r[1] - g * i[1], r[2] - g * i[2],
           r[3] - g * i[3]};
   p.p4 = {E - p.p3[0], -i[1] - p.p3[1], -i[2] - p.p3[2], -i[3] - p.p3[3]};
   return p;
}

/// real emission and sum of the dipoles
std::array<double, 2> real_and_dipoles(Setup const &S, RealPoint const &p) {
   const double as = S.alphas, m2 = S.m2;
   const std::array<Vec4, 5> mom{p.a, p.b, p.p3, p.p4, p.i};
   const double R = S.model.matrixHard_uubar_OOg(as, mom);
   auto born = [&](Vec4 const &a, Vec4 const &b, Vec4 const &q3) {
      return S.model.matrixTree_uubar_OO(as, 2. * dot(a, b),
                                         m2 - 2. * dot(a, q3), 0);
   };
   constexpr auto scalar = cs::FinalEmitter::Scalar;
   constexpr auto qq = cs::InitialSplitting::QuarkToQuark;
   const cs::Parton q3{p.p3, m2}, q4{p.p4, m2};
   double D = 0.;
   {
      auto d = cs::final_final(as, p.i, q3, q4, scalar);
      D += T34 * d.unpolarised * born(p.a, p.b, d.emitter);
      d = cs::final_final(as, p.i, q4, q3, scalar);
      D += T34 * d.unpolarised * born(p.a, p.b, d.spectator);
   }
   // T <-> U symmetry of the Born: p3 may be replaced by p4, and a by b
   for (int leg : {0, 1}) {
      Vec4 const &a = leg == 0 ? p.a : p.b, &b = leg == 0 ? p.b : p.a;
      for (int j : {3, 4}) {
         cs::Parton const &qj = j == 3 ? q3 : q4;
         auto d = cs::final_initial(as, p.i, qj, a, scalar);
         D += Tfi * d.unpolarised * born(d.spectator, b, d.emitter);
         d = cs::initial_final(as, p.i, a, qj, qq);
         D += Tfi * d.unpolarised * born(d.emitter, b, d.spectator);
      }
      const auto d = cs::initial_initial(as, p.i, a, b, qq);
      const cs::InitialInitialRecoil recoil(p.i, a, b);
      D += Tab * d.unpolarised * born(d.emitter, d.spectator, recoil(p.p3));
   }
   return {R, D};
}

struct Estimate {
   double value, error;
};

/// Korobov lattice with random shifts
Estimate real_integral(Setup const &S, Luminosity const &L, long n,
                       double cut) {
   constexpr int shifts = 16;
   constexpr std::array<double, 5> alpha{
      // generalised golden ratio in 5 dimensions
      0.8566748838545029, 0.733891856627126, 0.6287067210378087,
      0.5385972572236101, 0.4614018524901847};
   std::mt19937_64 rng(1);
   std::uniform_real_distribution<double> uniform;
   std::array<double, shifts> r{};
   const double bmax = std::sqrt(1. - S.tau0);
   for (double &sum : r) {
      std::array<double, 5> shift;
      std::generate(shift.begin(), shift.end(), [&] { return uniform(rng); });
      for (long k = 0; k < n; ++k) {
         std::array<double, 5> u;
         double w = 1.;
         for (int d = 0; d < 5; ++d) {
            const double t = std::fmod(shift[d] + k * alpha[d], 1.);
            u[d] = 1. - std::abs(2. * t - 1.); // periodised (tent map)
         }
         const double b = bmax * u[0], tau = S.tau0 / (1. - b * b);
         w *= bmax * 2. * b * tau * tau / S.tau0 * L(tau);
         const double s = tau * sqrtS * sqrtS;
         const double ymax = 1. - 4. * S.m2 / s;
         const double y = ymax * u[1] * u[1];
         w *= 2. * ymax * u[1];
         // dense towards both beam directions
         const double t = u[2] < 0.5 ? 2. * u[2] : 2. * (1. - u[2]);
         if (y < cut || t < 1e-5) {
            continue;
         }
         const double c5 = (u[2] < 0.5 ? -1. : 1.) * (1. - t * t);
         w *= 4. * t;
         const double c = 2. * u[3] - 1., phi = 2. * pi * u[4];
         const double beta = std::sqrt(1. - 4. * S.m2 / (s * (1. - y)));
         // dPhi3 = s dy/(2 pi) y/(8 pi) dc5/2 beta/(8 pi) dc/2 dphi/(2 pi)
         w *= s / (2. * pi) * y / (8. * pi) * 0.5 * beta / (8. * pi);
         const auto [R, D] =
            real_and_dipoles(S, real_point(s, S.m2, y, c5, c, phi));
         sum += w * (R - D) / (2. * s) / n;
      }
   }
   double mean = 0., var = 0.;
   for (double x : r) {
      mean += x / shifts;
   }
   for (double x : r) {
      var += sqr(x - mean) / (shifts * (shifts - 1.));
   }
   return {mean * to_fb, std::sqrt(var) * to_fb};
}

} // namespace

int main(int argc, char **argv) {
   if (argc < 4) {
      std::fprintf(stderr, "usage: qqbar_OO m_O mu_R mu_F [points [cut]]\n");
      return 1;
   }
   const double m = std::atof(argv[1]), muR = std::atof(argv[2]);
   const double muF = std::atof(argv[3]);
   const long n = argc > 4 ? std::atol(argv[4]) : 50000;
   const double cut = argc > 5 ? std::atof(argv[5]) : 1e-5;
   LHAPDF::setVerbosity(0);
   const std::unique_ptr<LHAPDF::PDF> pdf{LHAPDF::mkPDF("MSHT20nlo_as118", 0)};
   const Setup S{
      Sgluons({m, m_top}),         m * m, muR, muF, pdf->alphasQ(muR),
      4. * m * m / (sqrtS * sqrtS)};
   const double m2 = S.m2, as = S.alphas, a2pi = as / (2. * pi);
   auto born = [&](double s, double T) {
      return S.model.matrixTree_uubar_OO(as, s, T, 0);
   };

   // limits of the real emission
   std::printf("sum of dipoles/real emission\n");
   for (auto [y, t] : {std::array{1e-2, 1.},
                       {1e-4, 1.},
                       {1e-6, 1.},
                       {0.3, 1e-2},
                       {0.3, 1e-3},
                       {0.3, 1e-4}}) {
      const auto [R, D] = real_and_dipoles(
         S, real_point(9. * m2, m2, y, 1. - 0.7 * t * t, 0.3, 0.7));
      std::printf("  y = %-6g 1 - cos = %-8.2g  %.9f\n", y, 0.7 * t * t, D / R);
   }

   // poles of V + I
   loop_functions::initialize();
   auto virt = [&](double s, double T) {
      auto V = [&](int d, int l) {
         return S.model.matrixVirt_uubar_OO(as, s, T, d == 0 && l == 0, d, l,
                                            muR);
      };
      loop_functions::clearcache();
      return Laurent{V(0, -2), V(0, -1) - 2. * V(1, -2),
                     V(0, 0) - 2. * V(1, -1) + 4. * V(2, -2)};
   };
   std::printf("V + I at s = 9 m^2 and 40 m^2, in units of I (poles), finite "
               "parts in units of alpha_s/(2 pi) Born\n");
   for (double s : {9. * m2, 40. * m2}) {
      const double T = m2 - 0.3 * s;
      const Laurent V = virt(s, T) * (1. / (a2pi * born(s, T)));
      const Laurent I = I_operator(s, T, m2, muR * muR);
      std::printf("  1/eps^2: %.2e  1/eps: %.2e  V: %.6f  I: %.6f\n",
                  (V.m2 + I.m2) / I.m2, (V.m1 + I.m1) / I.m1, V.f, I.f);
   }

   const Luminosity L(*pdf, muF, S.tau0);
   const double S_had = sqrtS * sqrtS;
   const double lo = tau_integral(S.tau0, [&](double tau) {
      const double s = tau * S_had;
      return L(tau) *
             born_integral(s, m2, [&](double T) { return born(s, T); });
   });
   const double vi = tau_integral(S.tau0, [&](double tau) {
      const double s = tau * S_had;
      return L(tau) * born_integral(s, m2, [&](double T) {
                return virt(s, T).f +
                       a2pi * born(s, T) * I_operator(s, T, m2, muR * muR).f;
             });
   });
   // both incoming legs give the same
   const double kp =
      2. * a2pi * tau_integral(S.tau0, [&](double tau) {
         const double s = tau * S_had, x0 = S.tau0 / tau, muF2 = muF * muF;
         auto plus = [&](double x) {
            return born_integral(s, m2, [&](double T) {
               return born(s, T) * KP_plus(x, s, T, m2, muF2);
            });
         };
         const double upper = gauss_ends<40>(
            [&](double x) {
               return born_integral(x * s, m2,
                                    [&](double T) {
                                       return born(x * s, T) *
                                              KP_continuum(x, x * s, T, m2,
                                                           muF2);
                                    }) -
                      plus(x);
            },
            x0, 1.);
         const double lower = -gauss_ends<20>(plus, 0., x0);
         const double delta = born_integral(
            s, m2, [&](double T) { return born(s, T) * KP_delta(s, T, m2); });
         return L(tau) * (upper + lower + delta);
      });
   const Estimate rd = real_integral(S, L, n, cut);
   std::printf("LO        %.8g fb\nV + I     %.8g fb\nK + P     %.8g fb\n"
               "R - D     %.8g +- %.2g fb\nNLO - LO  %.8g +- %.2g fb\n",
               lo, vi, kp, rd.value, rd.error, vi + kp + rd.value, rd.error);
}
