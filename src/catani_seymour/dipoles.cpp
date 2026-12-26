#include "catani_seymour/dipoles.hpp"

#include <cmath>
#include <stdexcept>

namespace catani_seymour {
namespace {

constexpr double pi = 3.141592653589793238462643383279502884;
constexpr double CA = 3.;
constexpr double CF = 4. / 3.;
constexpr double TR = 0.5;

double dot(Vec4 const &a, Vec4 const &b) {
   return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
}

/// a + c b
Vec4 add(Vec4 const &a, double c, Vec4 const &b) {
   return {a[0] + c * b[0], a[1] + c * b[1], a[2] + c * b[2], a[3] + c * b[3]};
}

Vec4 scaled(double c, Vec4 const &a) {
   return {c * a[0], c * a[1], c * a[2], c * a[3]};
}

double kallen(double x, double y, double z) {
   return x * x + y * y + z * z - 2. * (x * y + x * z + y * z);
}

// 1 + zj for fermions, 2 for scalars
double spin_term(FinalEmitter type, double zj) {
   return type == FinalEmitter::Fermion ? 1. + zj : 2.;
}

// The splitting functions of incoming partons are, in units of 8 pi alpha_s
// times the colour factor,
//    -g^munu a + b k^mu k^nu.
// With k = sqrt(-k^2) e and the normalisation of <...>(e), this is
//    a <...> + b (-k^2)/2 <...>(e).
void set_initial(Dipole &d, double alphas, InitialSplitting s, double pa_pi,
                 double a, double b, Vec4 const &k) {
   const double prefactor =
      -8. * pi * alphas * colour_ratio(s) / (2. * pa_pi * d.x);
   d.unpolarised = prefactor * a;
   if (is_spin_correlated(s)) {
      const double k2 = -dot(k, k);
      d.polarised = prefactor * b * 0.5 * k2;
      d.e = scaled(1. / std::sqrt(k2), k);
   }
}

} // namespace

double colour_ratio(InitialSplitting s) {
   switch (s) {
   case InitialSplitting::QuarkToQuark:
   case InitialSplitting::GluonToGluon:
      return 1.;
   case InitialSplitting::GluonToQuark:
      return TR / CF;
   case InitialSplitting::QuarkToGluon:
      return CF / CA;
   }
   throw std::invalid_argument("catani_seymour: unknown splitting");
}

// [CDST] sec. 5.1 (V_gQ,k) and, for scalars, app. C
Dipole final_final(double alphas, Vec4 const &i, Parton const &emitter,
                   Parton const &spectator, FinalEmitter type) {
   Vec4 const &pj = emitter.p, &pk = spectator.p;
   const double mj2 = emitter.m2, mk2 = spectator.m2;
   const double pipj = dot(i, pj), pipk = dot(i, pk), pjpk = dot(pj, pk);
   const Vec4 Q = add(add(i, 1., pj), 1., pk);
   const double Q2 = mj2 + mk2 + 2. * (pipj + pipk + pjpk);
   const double sij = mj2 + 2. * pipj;

   const double y = pipj / (pipj + pipk + pjpk);
   const double zi = pipk / (pipk + pjpk);
   const double zj = pjpk / (pipk + pjpk);
   const double lambda_after = kallen(Q2, mj2, mk2);
   const double lambda_before = kallen(Q2, sij, mk2);
   // relative velocities of emitter and spectator
   const double v_after = std::sqrt(lambda_after) / (Q2 - mj2 - mk2);
   const double v_before = std::sqrt(lambda_before) / (Q2 - sij - mk2);

   Dipole d;
   d.spectator = add(scaled(0.5 * (Q2 + mk2 - mj2) / Q2, Q),
                     std::sqrt(lambda_after / lambda_before),
                     add(pk, -dot(Q, pk) / Q2, Q));
   d.emitter = add(Q, -1., d.spectator);
   // 1 - zj (1 - y) = zi + zj y, without the cancellation for a soft gluon
   d.unpolarised = -8. * pi * alphas / (2. * pipj) *
                   (2. / (zi + zj * y) -
                    v_after / v_before * (spin_term(type, zj) + mj2 / pipj));
   return d;
}

// [CDST] sec. 5.2 (V^a_gQ) and, for scalars, app. C
Dipole final_initial(double alphas, Vec4 const &i, Parton const &emitter,
                     Vec4 const &spectator, FinalEmitter type) {
   Vec4 const &pj = emitter.p, &pa = spectator;
   const double pipj = dot(i, pj), papi = dot(pa, i), papj = dot(pa, pj);
   const double one_minus_x = pipj / (papi + papj);
   const double zi = papi / (papi + papj);
   const double zj = papj / (papi + papj);

   Dipole d;
   d.x = 1. - one_minus_x;
   d.spectator = scaled(d.x, pa);
   d.emitter = add(add(i, 1., pj), -one_minus_x, pa);
   // 2 - x - zj = (1 - x) + zi
   d.unpolarised =
      -8. * pi * alphas / (2. * pipj * d.x) *
      (2. / (one_minus_x + zi) - spin_term(type, zj) - emitter.m2 / pipj);
   return d;
}

// [CDST] sec. 5.3
Dipole initial_final(double alphas, Vec4 const &i, Vec4 const &emitter,
                     Parton const &spectator, InitialSplitting splitting) {
   Vec4 const &pa = emitter, &pj = spectator.p;
   const double pipj = dot(i, pj), papi = dot(pa, i), papj = dot(pa, pj);
   const double one_minus_x = pipj / (papi + papj);
   const double zi = papi / (papi + papj);
   const double zj = papj / (papi + papj);

   Dipole d;
   d.x = 1. - one_minus_x;
   const double x = d.x;
   d.emitter = scaled(x, pa);
   d.spectator = add(add(i, 1., pj), -one_minus_x, pa);

   const Vec4 k = add(scaled(1. / zi, i), -1. / zj, pj); // k.pa = 0
   const double kk = one_minus_x / x * 2. * zi * zj / pipj;
   const double soft = 2. / (one_minus_x + zi);
   double a = 0., b = 0.;
   switch (splitting) {
   case InitialSplitting::QuarkToQuark:
      a = soft - (1. + x);
      break;
   case InitialSplitting::GluonToQuark:
      a = 1. - 2. * x * one_minus_x;
      break;
   case InitialSplitting::QuarkToGluon:
      a = x;
      b = kk;
      break;
   case InitialSplitting::GluonToGluon:
      a = soft - 2. + 2. * x * one_minus_x;
      b = kk;
      break;
   }
   set_initial(d, alphas, splitting, papi, a, b, k);
   return d;
}

// [CS] sec. 5.5
Dipole initial_initial(double alphas, Vec4 const &i, Vec4 const &emitter,
                       Vec4 const &spectator, InitialSplitting splitting) {
   Vec4 const &pa = emitter, &pb = spectator;
   const double papb = dot(pa, pb), papi = dot(pa, i), pbpi = dot(pb, i);
   const double one_minus_x = (papi + pbpi) / papb;

   Dipole d;
   d.x = 1. - one_minus_x;
   const double x = d.x;
   d.emitter = scaled(x, pa);
   d.spectator = pb;

   const Vec4 k = add(i, -papi / papb, pb); // k.pa = 0
   const double kk = one_minus_x / x * 2. * papb / (papi * pbpi);
   double a = 0., b = 0.;
   switch (splitting) {
   case InitialSplitting::QuarkToQuark:
      a = 2. / one_minus_x - (1. + x);
      break;
   case InitialSplitting::GluonToQuark:
      a = 1. - 2. * x * one_minus_x;
      break;
   case InitialSplitting::QuarkToGluon:
      a = x;
      b = kk;
      break;
   case InitialSplitting::GluonToGluon:
      a = 2. * x / one_minus_x + 2. * x * one_minus_x;
      b = kk;
      break;
   }
   set_initial(d, alphas, splitting, papi, a, b, k);
   return d;
}

InitialInitialRecoil::InitialInitialRecoil(Vec4 const &i, Vec4 const &emitter,
                                           Vec4 const &spectator)
    : before_{add(add(emitter, 1., spectator), -1., i)} {
   const double x =
      1. - (dot(emitter, i) + dot(spectator, i)) / dot(emitter, spectator);
   after_ = add(spectator, x, emitter);
   sum_ = add(before_, 1., after_);
   before2_ = dot(before_, before_);
   sum2_ = dot(sum_, sum_);
}

Vec4 InitialInitialRecoil::operator()(Vec4 const &k) const {
   return add(add(k, -2. * dot(k, sum_) / sum2_, sum_),
              2. * dot(k, before_) / before2_, after_);
}

} // namespace catani_seymour
