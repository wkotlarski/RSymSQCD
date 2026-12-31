#include "uncertainties.hpp"
#include "quadrature.hpp"

#include "LHAPDF/LHAPDF.h"
#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

// the components after the first are integrated with its nodes
TEST(Quadrature, FurtherComponents) {
   // f, 2 f and x f
   auto f = [](double x) { return 1. / (0.01 + x * x); };
   auto point = [&](double x) {
      return std::vector<double>{f(x), 2. * f(x), x * f(x)};
   };
   for (int nproc : {0, 3}) {
      auto batch = [&](std::vector<double> const &xs) {
         return quadrature::map_in_processes(xs, point, nproc, 3);
      };
      const auto all = quadrature::adaptive_gauss_kronrod(batch, 0., 1., 1e-9,
                                                          4, 2000, 0., 3);
      const auto one = quadrature::adaptive_gauss_kronrod(f, 0., 1., 1e-9, 4);
      EXPECT_EQ(all.value, one.value);
      EXPECT_EQ(all.evaluations, one.evaluations);
      EXPECT_TRUE(one.others.empty());
      ASSERT_EQ(all.others.size(), 2u);
      EXPECT_NEAR(all.value, 10. * std::atan(10.), 1e-7);
      EXPECT_NEAR(all.others[0], 2. * all.value, 1e-12);
      EXPECT_NEAR(all.others[1], 0.5 * std::log(1.01 / 0.01), 1e-7);
   }
}

// no refinement if the integrand is NaN somewhere
TEST(Quadrature, NotFinite) {
   auto f = [](double x) { return x > 0.5 ? std::nan("") : x; };
   const auto r = quadrature::adaptive_gauss_kronrod(f, 0., 1., 1e-9, 4);
   EXPECT_TRUE(std::isnan(r.value));
   EXPECT_EQ(r.evaluations, 4 * 15);
}

namespace {

// a cross section with the muR dependence of a renormalised one:
// a^2 B + a^3 (C + b0/pi ln(muR^2) B/2) up to higher orders
double alphas(double factor) { return 0.1 / (1. + 0.1 * std::log(factor)); }

std::vector<ChannelResult> two_channels() {
   ChannelResult a;
   a.b = {10., 0., 0.};
   a.v = {1., 0., 0.};
   a.s = {-2., 0., 0.};
   a.h = {4., 0., 0.};
   a.b_variations = {12., 9.};
   a.corrections_variations = {1., 5.};
   ChannelResult b; // real emission only
   b.h = {1., 0., 0.};
   b.b_variations = {0., 0.};
   b.corrections_variations = {0.5, 1.5};
   return {a, b};
}

} // namespace

TEST(ScaleVariation, CrossSections) {
   const auto s =
      scale_variation(two_channels(), true, {0.5, 1.}, {0.5, 1., 2.}, alphas);
   ASSERT_EQ(s.lo.size(), 2u);
   // the central muR: the sums of the channels
   EXPECT_EQ(s.lo[1], (std::vector<double>{12., 10., 9.}));
   EXPECT_EQ(s.nlo->at(1), (std::vector<double>{13.5, 14., 15.5}));
   const double k = alphas(0.5) / 0.1;
   EXPECT_DOUBLE_EQ(s.lo[0][0], 12. * k * k);
   const double log_term =
      0.1 / (2. * std::acos(-1.)) * 23. / 3. * std::log(0.25);
   EXPECT_DOUBLE_EQ(s.nlo->at(0)[2],
                    9. * k * k + k * k * k * (6.5 + log_term * 9.));
}

TEST(ScaleVariation, Envelopes) {
   ScaleVariation s{{0.5, 1., 2.}, {0.5, 1., 2.}, {}, {}};
   s.lo = {{13., 12., 11.}, {9., 10., 10.5}, {7., 8., 10.}};
   auto check = [&](ScaleChoice c, double up, double down) {
      const auto e = envelope(s, false, c);
      EXPECT_NEAR(e.up, up, 1e-14);
      EXPECT_NEAR(e.down, down, 1e-14);
   };
   check(ScaleChoice::mu_r, 0.2, -0.2);
   check(ScaleChoice::mu_f, 0.05, -0.1);
   check(ScaleChoice::all, 0.3, -0.3);
   // without (1/2, 2) and (2, 1/2): here the same maximum, another minimum
   check(ScaleChoice::restricted, 0.3, -0.2);
}

// sqrt(2) and 1/sqrt(2) differ by 2, up to rounding: they are kept
TEST(ScaleVariation, RestrictedEnvelopeOfFivePoints) {
   const double r = std::sqrt(2.);
   const std::vector<double> factors{0.5, 1. / r, 1., r, 2.};
   ScaleVariation s{factors, factors, {}, {}};
   for (std::size_t kept : {0, 1}) {
      s.lo.assign(5, std::vector<double>(5, 10.));
      // a ratio of 2, then of 2 sqrt(2)
      s.lo[1][3 + (1 - kept)] = 11.;
      s.lo[3][1 - (1 - kept)] = 8.;
      const auto e = envelope(s, false, ScaleChoice::restricted);
      EXPECT_NEAR(e.up, kept ? 0.1 : 0., 1e-14);
      EXPECT_NEAR(e.down, kept ? -0.2 : 0., 1e-14);
   }
}

TEST(TotalUncertainty, LinearSum) {
   ScaleVariation s{{0.5, 1., 2.}, {0.5, 1., 2.}, {}, {}};
   s.lo = {{13., 12., 11.}, {9., 10., 10.5}, {7., 8., 10.}};
   s.nlo = {{{11., 10., 10.}, {10., 10., 10.}, {10., 10., 9.5}}};
   PDFVariation p;
   p.lo.uncertainty.total = {0.02, -0.03};
   p.nlo.emplace().uncertainty.total = {0.04, -0.01};
   auto t = total_uncertainty(s, p);
   EXPECT_EQ(t.scale, ScaleChoice::restricted);
   EXPECT_NEAR(t.lo.up, 0.32, 1e-14);
   EXPECT_NEAR(t.lo.down, -0.23, 1e-14);
   EXPECT_NEAR(t.nlo->up, 0.14, 1e-14);
   EXPECT_NEAR(t.nlo->down, -0.06, 1e-14);

   // only one scale varied
   const ScaleVariation f{{1.}, {0.5, 1., 2.}, {{9., 10., 10.5}}, {}};
   p.nlo.reset();
   t = total_uncertainty(f, p);
   EXPECT_EQ(t.scale, ScaleChoice::mu_f);
   EXPECT_NEAR(t.lo.up, 0.07, 1e-14);
   EXPECT_NEAR(t.lo.down, -0.13, 1e-14);
   EXPECT_FALSE(t.nlo);
}

// Hessian members: the same Born and corrections for all but two members
TEST(PDFVariation, Hessian) {
   LHAPDF::setVerbosity(0);
   const std::string name = "MMHT2014nlo68cl";
   LHAPDF::PDFSet const &set = LHAPDF::getPDFSet(name);
   const std::size_t n = set.size() - 1;
   ChannelResult c;
   c.b = {10., 0., 0.};
   c.h = {4., 0., 0.};
   // a factorisation scale, then the members
   c.b_variations.assign(1 + n, 10.);
   c.corrections_variations.assign(1 + n, 4.);
   c.b_variations[0] = 100.;
   c.b_variations[1] = 11.;
   c.corrections_variations[1] = 5.;
   c.b_variations[2] = 9.;
   std::vector<double> alphas_ratios(n, 1.);
   const auto p = pdf_variation({c}, true, set, 1, alphas_ratios);
   ASSERT_EQ(p.lo.cross_sections.size(), n + 1);
   EXPECT_EQ(p.lo.cross_sections[0], 10.);
   EXPECT_EQ(p.lo.cross_sections[1], 11.);
   EXPECT_EQ(p.nlo->cross_sections[1], 16.);
   EXPECT_NEAR(p.lo.uncertainty.total.up, 0.1, 1e-12);
   EXPECT_NEAR(p.lo.uncertainty.total.down, -0.1, 1e-12);
   EXPECT_NEAR(p.nlo->uncertainty.total.up, 2. / 14., 1e-12);
   EXPECT_NEAR(p.nlo->uncertainty.total.down, -1. / 14., 1e-12);
   EXPECT_FALSE(p.lo.uncertainty.alphas);

   // another alpha_s of a member
   alphas_ratios[0] = 1.1;
   const auto a = pdf_variation({c}, true, set, 1, alphas_ratios);
   EXPECT_DOUBLE_EQ(a.lo.cross_sections[1], 1.21 * 11.);
   EXPECT_DOUBLE_EQ(a.nlo->cross_sections[1], 1.21 * 11. + 1.331 * 5.);
}

// no uncertainty from cross sections that aren't finite
TEST(PDFVariation, NotFinite) {
   LHAPDF::setVerbosity(0);
   const std::string name = "MMHT2014nlo68cl";
   LHAPDF::PDFSet const &set = LHAPDF::getPDFSet(name);
   const std::size_t n = set.size() - 1;
   for (double value : {std::numeric_limits<double>::quiet_NaN(),
                        std::numeric_limits<double>::infinity()}) {
      ChannelResult c;
      c.b = {10., 0., 0.};
      c.h = {4., 0., 0.};
      c.b_variations.assign(n, 10.);
      c.corrections_variations.assign(n, 4.);
      c.corrections_variations[3] = value;
      const std::vector<double> alphas_ratios(n, 1.);
      EXPECT_THROW(pdf_variation({c}, true, set, 0, alphas_ratios),
                   std::runtime_error);
      EXPECT_NO_THROW(pdf_variation({c}, false, set, 0, alphas_ratios));
   }
}
