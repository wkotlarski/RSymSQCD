#include "catani_seymour/integrated.hpp"

#include <cmath>
#include <stdexcept>

namespace catani_seymour {
namespace {

constexpr double pi = 3.141592653589793238462643383279502884;
constexpr double pi2 = pi * pi;
constexpr double CA = 3.;
constexpr double CF = 4. / 3.;
constexpr double TR = 0.5;

double sqr(double x) { return x * x; }

/// dilogarithm for 0 <= x <= 1
double li2(double x) {
   if (x > 0.5) {
      return x >= 1. ? pi2 / 6.
                     : pi2 / 6. - std::log(x) * std::log1p(-x) - li2(1. - x);
   }
   // sum_n B_n u^(n+1)/(n+1)! with u = -ln(1 - x) <= ln 2
   const double u = -std::log1p(-x), u2 = u * u;
   constexpr double c[] = {1. / 36.,           -1. / 3600.,
                           1. / 211680.,       -1. / 10886400.,
                           1. / 526901760.,    -691. / 16999766784000.,
                           1. / 1120863744000.};
   double sum = 0.;
   for (int n = 6; n >= 0; --n) {
      sum = sum * u2 + c[n];
   }
   return u * (1. - 0.25 * u + u2 * sum);
}

bool is_massive(ColouredParton const &p) {
   return p.type == PartonType::MassiveFermion ||
          p.type == PartonType::MassiveScalar;
}

void check(ColouredParton const &p) {
   if (is_massive(p) != (p.m2 > 0.)) {
      throw std::invalid_argument(
         "catani_seymour: the mass doesn't match the type of the parton");
   }
}

/// Relative velocity v of two massive partons, and 1 - v without the
/// cancellation for small masses
struct Velocity {
   Velocity(double s, double mj2, double mk2)
       : v{std::sqrt(1. - 4. * mj2 * mk2 / (s * s))},
         one_minus_v{4. * mj2 * mk2 / (s * s) / (1. + v)} {}
   double v, one_minus_v;

   double rho2() const { return one_minus_v / (1. + v); }
   double rho_n2(double r) const { // r = m_n^2/s
      return (one_minus_v + 2. * r) / (1. + v + 2. * r);
   }
};

/// V^(S), [CDST] eq. (cVS); symmetric in the masses
Laurent V_singular(double s, double mj2, double mk2) {
   if (mj2 == 0. && mk2 == 0.) {
      return {1., 0., 0.};
   }
   const double Q2 = s + mj2 + mk2;
   if (mj2 == 0. || mk2 == 0.) {
      const double m2 = mj2 + mk2, l = std::log(m2 / s);
      return {0.5, 0.5 * l,
              -0.25 * l * l - pi2 / 12. -
                 0.5 * std::log(s / Q2) * (l + std::log(m2 / Q2))};
   }
   const Velocity velocity{s, mj2, mk2};
   const double v = velocity.v, log_rho = 0.5 * std::log(velocity.rho2());
   auto log_rho_n2 = [&](double m2) {
      return std::log(velocity.rho_n2(m2 / s));
   };
   return {0., log_rho / v,
           (-0.25 * sqr(log_rho_n2(mj2)) - 0.25 * sqr(log_rho_n2(mk2)) -
            pi2 / 6. + log_rho * std::log(Q2 / s)) /
              v};
}

/// V^(NS), [CDST] eqs. (VNS_QQ) ff., (VNS_qQ), (VNS_gQ) with kappa = 2/3 and
/// without heavy flavours, (VNS_tq) ff.
double V_non_singular(ColouredParton const &j, double mk2, double s) {
   const double mj2 = j.m2;
   if (mj2 == 0. && mk2 == 0.) {
      return 0.;
   }
   const double g = gamma(j) / j.T2;
   const double Q2 = s + mj2 + mk2, Q = std::sqrt(Q2), mk = std::sqrt(mk2);
   const bool fermion = j.type == PartonType::MassiveFermion;
   if (mj2 == 0.) {
      return g * (std::log(s / Q2) - 2. * std::log((Q - mk) / Q) -
                  2. * mk / (Q + mk)) +
             pi2 / 6. - li2(s / Q2);
   }
   if (mk2 == 0.) {
      return (g - 2.) * std::log(s / Q2) + pi2 / 6. - li2(s / Q2) -
             (fermion ? mj2 / s * std::log(mj2 / Q2) : 0.);
   }
   const Velocity velocity{s, mj2, mk2};
   const double v = velocity.v, rho2 = velocity.rho2();
   auto rho_n2 = [&](double m2) { return velocity.rho_n2(m2 / s); };
   double r = g * std::log(s / Q2) + pi2 / 2. -
              2. * std::log((sqr(Q - mk) - mj2) / Q2) +
              (std::log(rho2) * std::log1p(rho2) + 2. * li2(rho2) -
               li2(1. - rho_n2(mj2)) - li2(1. - rho_n2(mk2)) - pi2 / 6.) /
                 v;
   if (fermion) {
      r += std::log((Q - mk) / Q) -
           2. * mj2 / s * std::log(std::sqrt(mj2) / (Q - mk)) - mk / (Q - mk) +
           2. * mk * (2. * mk - Q) / s;
   } else {
      r += 4. * mk * (mk - Q) / s;
   }
   return r;
}

} // namespace

double gamma(ColouredParton const &p) {
   switch (p.type) {
   case PartonType::Quark:
   case PartonType::MassiveFermion:
      return 1.5 * p.T2;
   case PartonType::MassiveScalar:
      return 2. * p.T2;
   case PartonType::Gluon:
      return 11. / 6. * CA - 2. / 3. * TR * p.nf;
   }
   throw std::invalid_argument("catani_seymour: unknown parton");
}

double K_constant(ColouredParton const &p) {
   switch (p.type) {
   case PartonType::Quark:
   case PartonType::MassiveFermion:
      return (3.5 - pi2 / 6.) * p.T2;
   case PartonType::MassiveScalar:
      return (4. - pi2 / 6.) * p.T2;
   case PartonType::Gluon:
      return (67. / 18. - pi2 / 6.) * CA - 10. / 9. * TR * p.nf;
   }
   throw std::invalid_argument("catani_seymour: unknown parton");
}

Laurent I_term(ColouredParton const &j, ColouredParton const &k, double s_jk,
               double mu2) {
   check(j);
   check(k);
   const double L = std::log(mu2 / s_jk), g = gamma(j) / j.T2;
   const Laurent V = V_singular(s_jk, j.m2, k.m2);
   // (mu^2/s)^eps (V - pi^2/3) + (gamma L + gamma + K)/T^2
   Laurent r{V.double_pole, V.single_pole + L * V.double_pole,
             V.finite + V_non_singular(j, k.m2, s_jk) - pi2 / 3. +
                L * V.single_pole + 0.5 * L * L * V.double_pole + g * L + g +
                K_constant(j) / j.T2};
   // Gamma_j/T^2
   if (is_massive(j)) {
      r.single_pole += 1.;
      r.finite += (g - 1.) * std::log(j.m2 / mu2) - 2.;
   } else {
      r.single_pole += g;
   }
   return r;
}

// P^{ab} = delta^{ab} [T_a^2 (2/(1-x))_+ + gamma_a delta(1-x)] + P_regular

CollinearRemainder::CollinearRemainder(InitialSplitting splitting, int nf)
    : splitting_{splitting},
      diagonal_{splitting == InitialSplitting::QuarkToQuark ||
                splitting == InitialSplitting::GluonToGluon},
      b_{is_spin_correlated(splitting)
            ? ColouredParton{PartonType::Gluon, CA, 0., nf}
            : ColouredParton{PartonType::Quark, CF}} {}

double CollinearRemainder::P_regular(double x) const {
   const double y = 1. - x;
   switch (splitting_) {
   case InitialSplitting::QuarkToQuark:
      return -CF * (1. + x);
   case InitialSplitting::GluonToGluon:
      return 2. * CA * (y / x - 1. + x * y);
   case InitialSplitting::QuarkToGluon:
      return CF * (1. + y * y) / x;
   case InitialSplitting::GluonToQuark:
      return TR * (x * x + y * y);
   }
   throw std::invalid_argument("catani_seymour: unknown splitting");
}

/// -(O(eps) part of the splitting function)
double CollinearRemainder::P_epsilon(double x) const {
   switch (splitting_) {
   case InitialSplitting::QuarkToQuark:
      return CF * (1. - x);
   case InitialSplitting::GluonToGluon:
      return 0.;
   case InitialSplitting::QuarkToGluon:
      return CF * x;
   case InitialSplitting::GluonToQuark:
      return 2. * TR * x * (1. - x);
   }
   throw std::invalid_argument("catani_seymour: unknown splitting");
}

double CollinearRemainder::born_continuum(double x) const {
   return born_plus(x) + P_regular(x) * std::log((1. - x) / x) + P_epsilon(x);
}

double CollinearRemainder::born_plus(double x) const {
   return diagonal_ ? b_.T2 * 2. / (1. - x) * std::log((1. - x) / x) : 0.;
}

double CollinearRemainder::born_delta() const {
   return diagonal_ ? 5. / 6. * pi2 * b_.T2 - gamma(b_) - K_constant(b_) : 0.;
}

double CollinearRemainder::final_continuum(double x, double s_ja,
                                           ColouredParton const &j,
                                           double muF2) const {
   const double y = 1. - x, r = j.m2 / s_ja, P = P_regular(x) / b_.T2;
   double sum = P * (std::log(muF2 / (x * s_ja)) - std::log(y / (y + r)));
   if (diagonal_) {
      // the soft part of P with ln(1/x); the rest as in final_plus
      sum += final_plus(x, s_ja, j, muF2) - 2. / y * std::log(x);
   }
   if (is_spin_correlated(splitting_)) {
      const double colour = colour_ratio(splitting_); // T_a^2/T_b^2
      sum -= colour * 2. * r / x * std::log(r / (y + r));
   }
   return sum;
}

double CollinearRemainder::final_plus(double x, double s_ja,
                                      ColouredParton const &j,
                                      double muF2) const {
   check(j);
   if (!is_massive(j)) {
      throw std::invalid_argument(
         "catani_seymour: massless final-state partons aren't implemented");
   }
   if (!diagonal_) {
      return 0.;
   }
   const double y = 1. - x, r = j.m2 / s_ja;
   // -K_j: 2 ln(1-x)/(1-x) - 2 (1 + ln(1-x+r))/(1-x), plus a term for fermions
   double k = 2. / y * (std::log(y) - 1. - std::log(y + r));
   if (j.type == PartonType::MassiveFermion) {
      k += 0.5 * y / sqr(y + r);
   }
   return 2. / y * std::log(muF2 / s_ja) - k;
}

double CollinearRemainder::final_delta(double s_ja, ColouredParton const &j,
                                       double muF2) const {
   check(j);
   if (!diagonal_) {
      return 0.;
   }
   const double Q2 = s_ja + j.m2, Q = std::sqrt(Q2), m = std::sqrt(j.m2);
   double k = -2.;
   if (j.type == PartonType::MassiveFermion) {
      k = -1.5 + j.m2 / s_ja * std::log(j.m2 / Q2) + 0.5 * j.m2 / Q2;
   }
   return gamma(b_) / b_.T2 *
             (std::log(muF2 / s_ja) -
              std::log((s_ja - 2. * m * Q + 2. * j.m2) / s_ja) -
              2. * m / (Q + m)) -
          k;
}

double CollinearRemainder::initial_continuum(double x, double s_ac,
                                             double muF2) const {
   const double ly = std::log(1. - x);
   return (P_regular(x) / b_.T2 + (diagonal_ ? 2. / (1. - x) : 0.)) *
          (std::log(muF2 / (x * s_ac)) - ly);
}

double CollinearRemainder::initial_plus(double x, double s_ac,
                                        double muF2) const {
   return diagonal_ ? 2. / (1. - x) * (std::log(muF2 / s_ac) - std::log(1. - x))
                    : 0.;
}

double CollinearRemainder::initial_delta(double s_ac, double muF2) const {
   return diagonal_ ? gamma(b_) / b_.T2 * std::log(muF2 / s_ac) + pi2 / 3. : 0.;
}

} // namespace catani_seymour
