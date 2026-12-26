// Check of the Catani-Seymour subtraction: p p -> O O in the sgluon simplified
// model, NLO correction of the hadronic cross section per channel, for a
// comparison with the slicing results of
//    RSymSQCD <card> --subprocess=<qqbar_OO|gg_OO|gq_OOq|gqbar_OOqbar>
//
// Usage: pp_OO channel m_O mu_R mu_F [points per shift [cut on 2 p_a.p_i/shat]]
//
// The correlated Borns are simple: q qbar -> O O has one colour structure, and
// the amplitude of g g -> O O factorises into a spin and a colour part. The
// integrated dipoles are written for massless incoming partons and the emitter
// O (as a squark with C_F -> C_A, [CDST] app. C).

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
#include <map>
#include <memory>
#include <numeric>
#include <random>
#include <string>
#include <vector>

namespace cs = catani_seymour;
using cs::Vec4;
using polylogarithm::Li2;

namespace {

constexpr double pi = 3.141592653589793238462643383279502884;
constexpr double CA = 3., CF = 4. / 3., TR = 0.5, Nf = 5.;
constexpr double to_fb = 3.893793656e11;
constexpr double sqrtS = 13600., m_top = 172.5;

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

// --- Borns and their correlations

/// <T_k.T_l>/Born for a b -> 3 4: a3 = T_a.T_3 = T_b.T_4, a4 = T_a.T_4 =
/// T_b.T_3
struct Correlators {
   double ab, a3, a4, c34;
};

/// g g -> O O: the colour part of the amplitude is
///    (u - m^2) F^a F^b + (t - m^2) F^b F^a.
/// Quadratic forms of the correlators in these two coefficients
class GluonColour {
 public:
   GluonColour() {
      std::array<std::array<std::array<double, 8>, 8>, 8> f{};
      auto set = [&](int a, int b, int c, double v) {
         --a, --b, --c;
         f[a][b][c] = f[b][c][a] = f[c][a][b] = v;
         f[b][a][c] = f[a][c][b] = f[c][b][a] = -v;
      };
      const double h = std::sqrt(3.) / 2.;
      set(1, 2, 3, 1.), set(1, 4, 7, .5), set(1, 5, 6, -.5), set(2, 4, 6, .5);
      set(2, 5, 7, .5), set(3, 4, 5, .5), set(3, 6, 7, -.5), set(4, 5, 8, h);
      set(6, 7, 8, h);
      using Tensor = std::vector<double>; // [a][b][c][d]
      constexpr int N = 4096;
      std::array<Tensor, 2> M{Tensor(N), Tensor(N)};
      auto digit = [](int n, int leg) { return (n >> (3 * (3 - leg))) & 7; };
      for (int n = 0; n < N; ++n) {
         const int a = digit(n, 0), b = digit(n, 1), c = digit(n, 2),
                   d = digit(n, 3);
         for (int e = 0; e < 8; ++e) {
            M[0][n] -= f[a][c][e] * f[b][e][d];
            M[1][n] -= f[b][c][e] * f[a][e][d];
         }
      }
      // T^x on a leg: i f_{a x a'}
      std::array<std::array<std::vector<Tensor>, 4>, 2> TM;
      for (int i = 0; i < 2; ++i) {
         for (int leg = 0; leg < 4; ++leg) {
            TM[i][leg].assign(8, Tensor(N));
            for (int x = 0; x < 8; ++x) {
               for (int n = 0; n < N; ++n) {
                  const int shift = 3 * (3 - leg), a = digit(n, leg);
                  for (int a2 = 0; a2 < 8; ++a2) {
                     TM[i][leg][x][n] +=
                        f[a][x][a2] * M[i][n + ((a2 - a) << shift)];
                  }
               }
            }
         }
      }
      auto product = [](Tensor const &x, Tensor const &y) {
         return std::inner_product(x.begin(), x.end(), y.begin(), 0.);
      };
      for (int i = 0; i < 2; ++i) {
         for (int j = 0; j < 2; ++j) {
            form[0][i][j] = product(M[i], M[j]);
            constexpr std::array<std::array<int, 2>, 4> pairs{
               {{0, 1}, {0, 2}, {0, 3}, {2, 3}}};
            for (int k = 0; k < 4; ++k) {
               for (int x = 0; x < 8; ++x) {
                  form[k + 1][i][j] +=
                     product(TM[i][pairs[k][0]][x], TM[j][pairs[k][1]][x]);
               }
            }
         }
      }
   }
   Correlators operator()(double t1, double u1) const {
      std::array<double, 5> r{};
      for (int k = 0; k < 5; ++k) {
         r[k] = form[k][0][0] * u1 * u1 + 2. * form[k][0][1] * u1 * t1 +
                form[k][1][1] * t1 * t1;
      }
      return {r[1] / r[0], r[2] / r[0], r[3] / r[0], r[4] / r[0]};
   }

 private:
   std::array<std::array<std::array<double, 2>, 2>, 5> form{};
};

struct BornProcess {
   bool gluons;
   Sgluons const &model;
   double alphas, m2;
   double T2, gamma, K; ///< of the incoming partons

   BornProcess(bool gg, Sgluons const &model_, double alphas_, double m2_)
       : gluons{gg}, model{model_}, alphas{alphas_}, m2{m2_}, T2{gg ? CA : CF},
         gamma{gg ? 11. / 6. * CA - 2. / 3. * TR * Nf : 1.5 * CF},
         K{gg ? (67. / 18. - pi * pi / 6.) * CA - 10. / 9. * TR * Nf
              : (3.5 - pi * pi / 6.) * CF} {}

   double operator()(double s, double T, int order = 0) const {
      return gluons ? model.matrixTree_gg_OO(alphas, s, T, order)
                    : model.matrixTree_uubar_OO(alphas, s, T, order);
   }
   Correlators correlators(double s, double T) const {
      static const GluonColour gluon_colour;
      if (gluons) {
         return gluon_colour(T - m2, m2 - s - T);
      }
      return {CA / 2. - CF, -CA / 4., -CA / 4., -CA / 2.};
   }
   /// Born for gluon a with polarisation e over the unpolarised one. The spin
   /// part of the amplitude is e_1.e_2 - 2 s (e_1.p_T)(e_2.p_T)/(t1 u1) with
   /// transverse vectors
   double polarisation(Vec4 const &a, Vec4 const &b, Vec4 const &q3,
                       Vec4 const &e) const {
      const double ab = dot(a, b), s = 2. * ab;
      const double t1 = -2. * dot(a, q3), u1 = -s - t1;
      const double r1 = -m2 * s / (t1 * u1); // s pT^2/(t1 u1) - 1
      const double ep = dot(e, q3) - dot(e, b) / ab * dot(a, q3);
      const double w = 4. * (1. + r1) * r1;
      return (1. + 4. * r1 * s / (t1 * u1) * ep * ep) / (1. + 0.5 * w);
   }
};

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

constexpr double gamma_O = 2. * CA;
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

/// massless emitter with gamma/T^2 = g; for a gluon without heavy flavours and
/// with kappa = 2/3
double VNS_massless_emitter(double g, double s, double m2) {
   const double Q = std::sqrt(s + m2), m = std::sqrt(m2);
   return g * (std::log(s / (Q * Q)) - 2. * std::log((Q - m) / Q) -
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
Laurent I_operator(BornProcess const &B, double s, double T, double mu2) {
   const double m2 = B.m2, T2 = B.T2;
   const Correlators c = B.correlators(s, T);
   const Laurent Gamma_O{0., CA, CA * (std::log(m2 / mu2) - 2.)};
   const Laurent Gamma_a{0., B.gamma, 0.};
   const double s34 = s - 2. * m2;
   Laurent sum = bracket(V_scalar_massive(s34, m2), std::log(mu2 / s34), CA,
                         Gamma_O, gamma_O, K_O) *
                 (2. * c.c34);
   for (auto [cj, sja] : {std::array{c.a3, m2 - T}, {c.a4, s + T - m2}}) {
      // each for the two pairs (a, j) and (b, j')
      const double L = std::log(mu2 / sja);
      const Laurent V = VS_one_mass(sja, m2);
      Laurent Vj = V, Va = V;
      Vj.f += VNS_scalar_massless_spectator(sja, m2);
      Va.f += VNS_massless_emitter(B.gamma / T2, sja, m2);
      sum = sum + (bracket(Vj, L, CA, Gamma_O, gamma_O, K_O) +
                   bracket(Va, L, T2, Gamma_a, B.gamma, B.K)) *
                     (2. * cj);
   }
   Laurent ab = times_scale({1., B.gamma / T2, 0.}, std::log(mu2 / s));
   ab.f += -pi * pi / 3. + (B.gamma + B.K) / T2;
   return (sum + ab * (2. * c.ab)) * -1.;
}

// --- K + P for the splitting a -> a' of one incoming parton, in units of
// alpha_s/(2 pi). They multiply the Born with a' and s = x shat. With
// P^{aa} = T_a^2 (2/(1 - x))_+ + P_reg + gamma_a delta(1 - x).

struct Kernel {
   double Preg, Pprime; ///< regular part, -(O(eps) part)
};

Kernel kernel(cs::InitialSplitting splitting, double x) {
   const double y = 1. - x;
   switch (splitting) {
   case cs::InitialSplitting::QuarkToQuark:
      return {-CF * (1. + x), CF * y};
   case cs::InitialSplitting::GluonToGluon:
      return {2. * CA * (y / x - 1. + x * y), 0.};
   case cs::InitialSplitting::QuarkToGluon:
      return {CF * (1. + y * y) / x, CF * x};
   case cs::InitialSplitting::GluonToQuark:
      return {TR * (x * x + y * y), 2. * TR * x * y};
   }
   return {};
}

bool is_diagonal(cs::InitialSplitting s) {
   return s == cs::InitialSplitting::QuarkToQuark ||
          s == cs::InitialSplitting::GluonToGluon;
}

/// part at x < 1: coefficient of the Born at s = x shat
double KP_continuum(BornProcess const &B, cs::InitialSplitting splitting,
                    double x, double s, double T, double muF2) {
   const double y = 1. - x, ly = std::log(y), m2 = B.m2, T2 = B.T2;
   const bool diagonal = is_diagonal(splitting);
   const Correlators c = B.correlators(s, T);
   const auto [Preg, Pprime] = kernel(splitting, x);
   const double soft = diagonal ? 2. / y : 0.;
   const double P = T2 * soft + Preg;
   // colour factor of the mass term from the spin correlation, over T_a'^2
   const double mass_term = splitting == cs::InitialSplitting::GluonToGluon ? 1.
                            : splitting == cs::InitialSplitting::QuarkToGluon
                               ? CF / CA
                               : 0.;
   double k = P * std::log(y / x) + Pprime; // Kbar
   double p = c.ab * std::log(muF2 / s);
   // sja_t = 2 (x p_a).p_j
   for (auto [cj, sja_t] : {std::array{c.a3, m2 - T}, {c.a4, s + T - m2}}) {
      const double mu2 = m2 * x / sja_t; // m_j^2/s_ja with the original p_a
      k -= cj * (soft * (ly - 1. - std::log(y + mu2)) +
                 mass_term * 2. * mu2 / x * std::log(mu2 / (y + mu2)));
      k -= cj / T2 * Preg * std::log(y / (y + mu2));
      p += cj * std::log(muF2 / sja_t);
   }
   k -= c.ab * (Preg / T2 + soft) * ly;
   return k + P / T2 * p;
}

/// subtraction of the plus distributions at x: coefficient of the Born at shat
double KP_plus(BornProcess const &B, double x, double s, double T,
               double muF2) {
   const double y = 1. - x, ly = std::log(y), m2 = B.m2;
   const Correlators c = B.correlators(s, T);
   double k = B.T2 * std::log(y / x) - c.ab * ly + c.ab * std::log(muF2 / s);
   for (auto [cj, sja] : {std::array{c.a3, m2 - T}, {c.a4, s + T - m2}}) {
      k -= cj * (ly - 1. - std::log(y + m2 / sja));
      k += cj * std::log(muF2 / sja);
   }
   return 2. / y * k;
}

/// coefficient of delta(1 - x)
double KP_delta(BornProcess const &B, double s, double T, double muF2) {
   const double m2 = B.m2, m = std::sqrt(m2), T2 = B.T2;
   const Correlators c = B.correlators(s, T);
   double k = -(B.gamma + B.K - 5. / 6. * pi * pi * T2);
   double p = c.ab * std::log(muF2 / s);
   for (auto [cj, sja] : {std::array{c.a3, m2 - T}, {c.a4, s + T - m2}}) {
      const double Q = std::sqrt(sja + m2);
      k += 2. * cj; // K_j for scalars
      k -= cj / T2 * B.gamma *
           (std::log((sja - 2. * m * Q + 2. * m2) / sja) + 2. * m / (Q + m));
      p += cj * std::log(muF2 / sja);
   }
   return k + c.ab * pi * pi / 3. + B.gamma / T2 * p;
}

// --- channels and their luminosities

enum class Channel { qqbar, gg, gq, gqbar };

double flavour_sum(Channel channel, std::vector<double> const &f1,
                   std::vector<double> const &f2) {
   constexpr int g = 6;
   if (channel == Channel::gg) {
      return f1[g] * f2[g];
   }
   double r = 0.;
   for (int q = 1; q <= 5; ++q) {
      const int i = channel == Channel::gqbar ? g - q : g + q;
      r += channel == Channel::qqbar
              ? f1[g + q] * f2[g - q] + f1[g - q] * f2[g + q]
              : f1[g] * f2[i] + f1[i] * f2[g];
   }
   return r;
}

class Luminosity {
 public:
   Luminosity(LHAPDF::PDF const &pdf, Channel channel, double muF, double tau0)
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
                  return flavour_sum(channel, f1, f2);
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
   Channel channel;
   Sgluons model;
   double m2, muR, muF, alphas;
   double tau0;

   bool has_born() const {
      return channel == Channel::qqbar || channel == Channel::gg;
   }
   /// splitting of an incoming parton onto a Born, legs as in the matrix
   /// element
   cs::InitialSplitting splitting(int leg) const {
      using enum cs::InitialSplitting;
      switch (channel) {
      case Channel::qqbar:
         return QuarkToQuark;
      case Channel::gg:
         return GluonToGluon;
      default:
         return leg == 0 ? GluonToQuark : QuarkToGluon;
      }
   }
   BornProcess born(int leg) const {
      return {cs::is_spin_correlated(splitting(leg)), model, alphas, m2};
   }
   double real(std::array<Vec4, 5> const &p) const {
      switch (channel) {
      case Channel::qqbar:
         return model.matrixHard_uubar_OOg(alphas, p);
      case Channel::gg:
         return model.matrixHard_gg_OOg(alphas, p);
      case Channel::gq:
         return model.matrixHard_gu_OOu(alphas, p);
      case Channel::gqbar:
         return model.matrixHard_gubar_OOubar(alphas, p);
      }
      return 0.;
   }
   double virt(double s, double T, double finite, int d, int l) const {
      return channel == Channel::gg
                ? model.matrixVirt_gg_OO(alphas, s, T, finite, d, l, muR)
                : model.matrixVirt_uubar_OO(alphas, s, T, finite, d, l, muR);
   }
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
   const double R = S.real({p.a, p.b, p.p3, p.p4, p.i});
   constexpr auto scalar = cs::FinalEmitter::Scalar;
   const std::array<cs::Parton, 2> q{{{p.p3, m2}, {p.p4, m2}}};
   const std::array<Vec4, 2> in{p.a, p.b};
   double D = 0.;
   if (S.has_born()) {
      const BornProcess B = S.born(0);
      for (int j : {0, 1}) {
         auto d = cs::final_final(as, p.i, q[j], q[1 - j], scalar);
         const double s = 2. * dot(p.a, p.b);
         const double T = m2 - 2. * dot(p.a, j == 0 ? d.emitter : d.spectator);
         D += B.correlators(s, T).c34 * d.unpolarised * B(s, T);
         for (int leg : {0, 1}) {
            d = cs::final_initial(as, p.i, q[j], in[leg], scalar);
            // T of the pair (leg, j): its correlator is then always a3
            const double sx = 2. * dot(d.spectator, in[1 - leg]);
            const double Tx = m2 - 2. * dot(d.spectator, d.emitter);
            D += B.correlators(sx, Tx).a3 * d.unpolarised * B(sx, Tx);
         }
      }
   }
   for (int leg : {0, 1}) {
      const BornProcess B = S.born(leg);
      const auto splitting = S.splitting(leg);
      Vec4 const &a = in[leg], &b = in[1 - leg];
      auto weight = [&](cs::Dipole const &d, Vec4 const &q3) {
         return d.polarised == 0.
                   ? d.unpolarised
                   : d.unpolarised +
                        d.polarised * B.polarisation(d.emitter, b, q3, d.e);
      };
      for (int j : {0, 1}) {
         const auto d = cs::initial_final(as, p.i, a, q[j], splitting);
         const double s = 2. * dot(d.emitter, b);
         const double T = m2 - 2. * dot(d.emitter, d.spectator);
         D += B.correlators(s, T).a3 * weight(d, d.spectator) * B(s, T);
      }
      const auto d = cs::initial_initial(as, p.i, a, b, splitting);
      const Vec4 q3 = cs::InitialInitialRecoil(p.i, a, b)(p.p3);
      const double s = 2. * dot(d.emitter, b);
      const double T = m2 - 2. * dot(d.emitter, q3);
      D += B.correlators(s, T).ab * weight(d, q3) * B(s, T);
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
         // 2 p_a.p_i/shat: below ~1e-13 the real emission of g g is dominated
         // by rounding errors
         if (0.5 * y * t * t < cut) {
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
   const std::map<std::string, Channel> channels{
      {"qqbar_OO", Channel::qqbar},
      {"gg_OO", Channel::gg},
      {"gq_OOq", Channel::gq},
      {"gqbar_OOqbar", Channel::gqbar}};
   if (argc < 5 || !channels.count(argv[1])) {
      std::fprintf(stderr, "usage: pp_OO qqbar_OO|gg_OO|gq_OOq|gqbar_OOqbar "
                           "m_O mu_R mu_F [points [cut]]\n");
      return 1;
   }
   const double m = std::atof(argv[2]), muR = std::atof(argv[3]);
   const double muF = std::atof(argv[4]), muF2 = muF * muF;
   const long n = argc > 5 ? std::atol(argv[5]) : 50000;
   const double cut = argc > 6 ? std::atof(argv[6]) : 1e-10;
   LHAPDF::setVerbosity(0);
   const std::unique_ptr<LHAPDF::PDF> pdf{LHAPDF::mkPDF("MSHT20nlo_as118", 0)};
   const Setup S{
      channels.at(argv[1]), Sgluons({m, m_top}),         m * m, muR, muF,
      pdf->alphasQ(muR),    4. * m * m / (sqrtS * sqrtS)};
   const double m2 = S.m2, a2pi = S.alphas / (2. * pi);
   const double S_had = sqrtS * sqrtS;

   // limits of the real emission: soft, collinear to either beam
   std::printf("sum of dipoles/real emission - 1 (two azimuths)\n");
   for (auto [y, t] : {std::array{1e-2, 1.},
                       {1e-4, 1.},
                       {1e-6, 1.},
                       {0.3, 1e-2},
                       {0.3, 1e-3},
                       {0.3, 1e-4},
                       {0.3, -1e-2},
                       {0.3, -1e-3},
                       {0.3, -1e-4}}) {
      std::printf("  y = %-6g cos = %s%-8.2g", y, t > 0. ? " 1 - " : "-1 + ",
                  0.7 * t * t);
      for (double phi : {0.7, 2.}) {
         const auto [R, D] = real_and_dipoles(
            S, real_point(9. * m2, m2, y,
                          (t > 0. ? 1. : -1.) * (1. - 0.7 * t * t), 0.3, phi));
         std::printf("  % .2e", D / R - 1.);
      }
      std::printf("\n");
   }

   const Luminosity L(*pdf, S.channel, muF, S.tau0);
   double lo = 0., vi = 0.;
   if (S.has_born()) {
      const BornProcess B = S.born(0);
      auto virt = [&](double s, double T) {
         auto V = [&](int d, int l) {
            return S.virt(s, T, d == 0 && l == 0, d, l);
         };
         loop_functions::clearcache();
         return Laurent{V(0, -2), V(0, -1) - 2. * V(1, -2),
                        V(0, 0) - 2. * V(1, -1) + 4. * V(2, -2)};
      };
      // I times the Born in D dimensions. The O(eps) part of the Born comes
      // from the gluon polarisations and is a common factor of all correlators
      auto integrated = [&](double s, double T) {
         const Laurent I = I_operator(B, s, T, muR * muR);
         const double b0 = B(s, T), b1 = -2. * B(s, T, 1), b2 = 4. * B(s, T, 2);
         return Laurent{I.m2 * b0, I.m1 * b0 + I.m2 * b1,
                        I.f * b0 + I.m1 * b1 + I.m2 * b2} *
                a2pi;
      };
      loop_functions::initialize();
      std::printf("(V + I)/I of the poles 1/eps^2, 1/eps\n");
      for (double x : {9., 40.}) {
         const double s = x * m2, T = m2 - 0.3 * s;
         const Laurent V = virt(s, T), I = integrated(s, T);
         std::printf("  s = %2g m^2: % .1e  % .1e\n", x, (V.m2 + I.m2) / I.m2,
                     (V.m1 + I.m1) / I.m1);
      }
      lo = tau_integral(S.tau0, [&](double tau) {
         const double s = tau * S_had;
         return L(tau) *
                born_integral(s, m2, [&](double T) { return B(s, T); });
      });
      vi = tau_integral(S.tau0, [&](double tau) {
         const double s = tau * S_had;
         return L(tau) * born_integral(s, m2, [&](double T) {
                   return virt(s, T).f + integrated(s, T).f;
                });
      });
   }

   double kp = 0.;
   for (int leg : {0, 1}) {
      const BornProcess B = S.born(leg);
      const auto splitting = S.splitting(leg);
      const bool diagonal = is_diagonal(splitting);
      kp +=
         a2pi * tau_integral(S.tau0, [&](double tau) {
            const double s = tau * S_had, x0 = S.tau0 / tau;
            auto plus = [&](double x) {
               return !diagonal ? 0. : born_integral(s, m2, [&](double T) {
                  return B(s, T) * KP_plus(B, x, s, T, muF2);
               });
            };
            double sum = gauss_ends<40>(
               [&](double x) {
                  return born_integral(x * s, m2,
                                       [&](double T) {
                                          return B(x * s, T) *
                                                 KP_continuum(B, splitting, x,
                                                              x * s, T, muF2);
                                       }) -
                         plus(x);
               },
               x0, 1.);
            if (diagonal) {
               sum -= gauss_ends<20>(plus, 0., x0);
               sum += born_integral(s, m2, [&](double T) {
                  return B(s, T) * KP_delta(B, s, T, muF2);
               });
            }
            return L(tau) * sum;
         });
   }
   const Estimate rd = real_integral(S, L, n, cut);
   std::printf("LO        %.8g fb\nV + I     %.8g fb\nK + P     %.8g fb\n"
               "R - D     %.8g +- %.2g fb\nNLO - LO  %.8g +- %.2g fb\n",
               lo, vi, kp, rd.value, rd.error, vi + kp + rd.value, rd.error);
}
