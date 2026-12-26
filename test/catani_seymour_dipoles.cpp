// Unintegrated Catani-Seymour dipoles: mapped momenta, soft and collinear
// limits.

#include "catani_seymour/dipoles.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cmath>

using namespace catani_seymour;

namespace {

constexpr double pi = 3.141592653589793238462643383279502884;
constexpr double alphas = 0.1;
constexpr double sqrts = 5000., m3 = 1500., m4 = 1100.;

double dot(Vec4 const &a, Vec4 const &b) {
   return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
}
Vec4 sum(Vec4 const &a, Vec4 const &b, double c = 1.) {
   return {a[0] + c * b[0], a[1] + c * b[1], a[2] + c * b[2], a[3] + c * b[3]};
}
void expect_equal(Vec4 const &a, Vec4 const &b, double tolerance) {
   for (int n = 0; n < 4; ++n) {
      EXPECT_NEAR(a[n], b[n], tolerance) << "component " << n;
   }
}

struct Point {
   Vec4 a, b;
   Parton q3, q4;
   Vec4 i;
};

// p_a + p_b -> p3 + p4 + i in the partonic centre-of-mass frame; the pair
// recoils against i, with the angles (ct, phi) of p3 in the rest frame of the
// pair
Point point(double energy, double cos_theta, double ct = 0.3,
            double phi = 0.7) {
   const double st5 = std::sqrt(1. - cos_theta * cos_theta);
   const Vec4 i{energy, energy * st5, 0., energy * cos_theta};
   const double E = sqrts - energy; // of the pair, with momentum -i
   const double M = std::sqrt(sqrts * (sqrts - 2. * energy));
   const double e3 = (M * M + m3 * m3 - m4 * m4) / (2. * M);
   const double k = std::sqrt(e3 * e3 - m3 * m3), st = std::sqrt(1. - ct * ct);
   const Vec4 r{e3, k * st * std::cos(phi), k * st * std::sin(phi), k * ct};
   // boost from the rest frame of the pair
   const double rp = -(r[1] * i[1] + r[2] * i[2] + r[3] * i[3]);
   const double c = (r[0] + rp / (E + M)) / M;
   const Vec4 p3{(E * r[0] + rp) / M, r[1] - c * i[1], r[2] - c * i[2],
                 r[3] - c * i[3]};
   const Vec4 p4{E - p3[0], -i[1] - p3[1], -i[2] - p3[2], -i[3] - p3[3]};
   const double h = sqrts / 2.;
   return {{h, 0., 0., h}, {h, 0., 0., -h}, {p3, m3 * m3}, {p4, m4 * m4}, i};
}

// limit of (dipole k,l + dipole l,k) for a soft gluon, in units of <T_k.T_l>
double eikonal(Parton const &k, Parton const &l, Vec4 const &i) {
   const double ki = dot(k.p, i), li = dot(l.p, i);
   return -4. * pi * alphas *
          (2. * dot(k.p, l.p) / (ki * li) - k.m2 / (ki * ki) -
           l.m2 / (li * li));
}

} // namespace

TEST(CataniSeymourDipoles, PhaseSpacePoint) {
   const Point p = point(700., 0.4);
   EXPECT_NEAR(dot(p.q3.p, p.q3.p), m3 * m3, 1e-6);
   EXPECT_NEAR(dot(p.q4.p, p.q4.p), m4 * m4, 1e-6);
}

TEST(CataniSeymourDipoles, MappedMomenta) {
   const Point p = point(700., 0.4);
   const Vec4 total = sum(p.a, p.b);
   {
      const Dipole d =
         final_final(alphas, p.i, p.q3, p.q4, FinalEmitter::Scalar);
      EXPECT_NEAR(dot(d.emitter, d.emitter), m3 * m3, 1e-6);
      EXPECT_NEAR(dot(d.spectator, d.spectator), m4 * m4, 1e-6);
      expect_equal(sum(d.emitter, d.spectator), total, 1e-8);
   }
   {
      const Dipole d =
         final_initial(alphas, p.i, p.q3, p.a, FinalEmitter::Fermion);
      EXPECT_NEAR(dot(d.emitter, d.emitter), m3 * m3, 1e-6);
      expect_equal(sum(d.emitter, p.q4.p), sum(d.spectator, p.b), 1e-8);
   }
   {
      const Dipole d =
         initial_final(alphas, p.i, p.a, p.q3, InitialSplitting::GluonToGluon);
      EXPECT_NEAR(dot(d.spectator, d.spectator), m3 * m3, 1e-6);
      expect_equal(sum(d.spectator, p.q4.p), sum(d.emitter, p.b), 1e-8);
      EXPECT_NEAR(dot(d.e, d.e), -1., 1e-12);
      EXPECT_NEAR(dot(d.e, d.emitter), 0., 1e-8);
   }
   {
      const Dipole d =
         initial_initial(alphas, p.i, p.a, p.b, InitialSplitting::QuarkToGluon);
      const InitialInitialRecoil recoil(p.i, p.a, p.b);
      const Vec4 q3 = recoil(p.q3.p), q4 = recoil(p.q4.p);
      EXPECT_NEAR(dot(q3, q3), m3 * m3, 1e-6);
      EXPECT_NEAR(dot(q4, q4), m4 * m4, 1e-6);
      expect_equal(sum(q3, q4), sum(d.emitter, d.spectator), 1e-8);
      EXPECT_NEAR(dot(d.e, d.e), -1., 1e-12);
      EXPECT_NEAR(dot(d.e, d.emitter), 0., 1e-8);
   }
}

// each pair of dipoles approaches the eikonal factor, linearly in the energy
TEST(CataniSeymourDipoles, SoftLimit) {
   constexpr auto qq = InitialSplitting::QuarkToQuark;
   constexpr auto gg = InitialSplitting::GluonToGluon;
   const Point p = point(1e-3, 0.4);
   const Parton a{p.a, 0.}, b{p.b, 0.};
   constexpr double tolerance = 1e-5;
   for (auto type : {FinalEmitter::Fermion, FinalEmitter::Scalar}) {
      const double ff = final_final(alphas, p.i, p.q3, p.q4, type).unpolarised +
                        final_final(alphas, p.i, p.q4, p.q3, type).unpolarised;
      EXPECT_NEAR(ff / eikonal(p.q3, p.q4, p.i), 1., tolerance);
      for (auto splitting : {qq, gg}) {
         const Dipole d = initial_final(alphas, p.i, p.a, p.q3, splitting);
         const double fi =
            final_initial(alphas, p.i, p.q3, p.a, type).unpolarised +
            d.unpolarised + d.polarised;
         EXPECT_NEAR(fi / eikonal(p.q3, a, p.i), 1., tolerance);
      }
   }
   for (auto splitting : {qq, gg}) {
      const Dipole d1 = initial_initial(alphas, p.i, p.a, p.b, splitting);
      const Dipole d2 = initial_initial(alphas, p.i, p.b, p.a, splitting);
      EXPECT_NEAR(
         (d1.unpolarised + d1.polarised + d2.unpolarised + d2.polarised) /
            eikonal(a, b, p.i),
         1., tolerance);
   }
}

// collinear to p_a, for the azimuthal average: -4 pi alphas/(x pa.pi) P_ba(x)
// per T_b^2, with the unregularised Altarelli-Parisi splitting functions P_ba
// of a -> b, which relate averaged matrix elements
TEST(CataniSeymourDipoles, CollinearLimit) {
   const Point p = point(1000., 1. - 1e-9);
   constexpr double CF = 4. / 3., CA = 3., TR = 0.5;
   struct Case {
      InitialSplitting splitting;
      double Tb2;
      double (*P)(double);
   };
   const std::array<Case, 4> cases{{
      {InitialSplitting::QuarkToQuark, CF,
       [](double x) { return CF * (1. + x * x) / (1. - x); }},
      {InitialSplitting::GluonToQuark, CF,
       [](double x) { return TR * (1. - 2. * x * (1. - x)); }},
      {InitialSplitting::QuarkToGluon, CA,
       [](double x) { return CF * (1. + (1. - x) * (1. - x)) / x; }},
      {InitialSplitting::GluonToGluon, CA,
       [](double x) {
          return 2. * CA * (x / (1. - x) + (1. - x) / x + x * (1. - x));
       }},
   }};
   for (auto const &c : cases) {
      const Dipole ii = initial_initial(alphas, p.i, p.a, p.b, c.splitting);
      const Dipole fi = initial_final(alphas, p.i, p.a, p.q3, c.splitting);
      for (Dipole const &d : {ii, fi}) {
         const double expected =
            -4. * pi * alphas / (d.x * dot(p.a, p.i)) * c.P(d.x) / c.Tb2;
         EXPECT_NEAR((d.unpolarised + d.polarised) / expected, 1., 1e-3);
      }
   }
}
