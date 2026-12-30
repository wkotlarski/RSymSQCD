#include "pdf_table.hpp"

#include "LHAPDF/GridPDF.h"
#include "LHAPDF/LHAPDF.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <memory>
#include <random>
#include <string>
#include <vector>

namespace {

std::unique_ptr<LHAPDF::PDF> load(std::string const &name) {
   LHAPDF::setVerbosity(0);
   return std::unique_ptr<LHAPDF::PDF>(LHAPDF::mkPDF(name));
}

// largest deviation from LHAPDF at x, relative to the largest parton density
double deviation(PDFTable const &table, LHAPDF::PDF const &pdf, double muF,
                 double x) {
   std::vector<double> exact(13);
   pdf.xfxQ(x, muF, exact);
   const auto values = table(x);
   double scale = 0., diff = 0.;
   for (std::size_t p = 0; p < values.size(); ++p) {
      scale = std::max(scale, std::abs(exact[p]));
      diff = std::max(diff, std::abs(values[p] - exact[p]));
   }
   return scale > 0. ? diff / scale : diff;
}

class PDFSets : public testing::TestWithParam<std::string> {};

} // namespace

TEST_P(PDFSets, EqualToLHAPDF) {
   const auto pdf = load(GetParam());
   std::mt19937 gen(1);
   for (double muF : {91.1876, 1000., 2345.6}) {
      const PDFTable table(*pdf, muF);
      auto const &knots = table.x_knots();
      EXPECT_EQ(table.tabulated_intervals(),
                static_cast<int>(knots.size()) - 1);
      // up to x = 0.95: above, the densities are differences of much larger
      // numbers, in LHAPDF as in the table
      std::uniform_real_distribution<double> log_x(std::log(knots.front()),
                                                   std::log(0.95));
      double worst = 0.;
      for (int i = 0; i < 20000; ++i) {
         worst =
            std::max(worst, deviation(table, *pdf, muF, std::exp(log_x(gen))));
      }
      EXPECT_LT(worst, 1e-12);
      // the knots themselves, with both ends of the grid
      for (double x : knots) {
         if (x < 0.95) {
            EXPECT_LT(deviation(table, *pdf, muF, x), 1e-12) << x;
         }
      }
      EXPECT_NEAR(table(knots.back())[6], pdf->xfxQ(21, knots.back(), muF),
                  1e-15);
   }
}

TEST_P(PDFSets, BelowTheGridFromLHAPDF) {
   const auto pdf = load(GetParam());
   const PDFTable table(*pdf, 1000.);
   EXPECT_EQ(deviation(table, *pdf, 1000., 0.3 * table.x_knots().front()), 0.);
}

INSTANTIATE_TEST_SUITE_P(MMHT2014, PDFSets,
                         testing::Values("MMHT2014lo68cl", "MMHT2014nlo68cl"));

// not a cubic in ln x between the knots: LHAPDF is called
TEST(PDFTable, OtherInterpolators) {
   const auto pdf = load("MMHT2014nlo68cl");
   auto &grid = dynamic_cast<LHAPDF::GridPDF &>(*pdf);
   grid.setInterpolator(std::string("cubic")); // cubic in x, not in ln x
   const PDFTable table(*pdf, 1000.);
   EXPECT_LT(table.tabulated_intervals(),
             static_cast<int>(table.x_knots().size()) - 1);
   for (double x : {1.1e-5, 3e-4, 0.012, 0.23, 0.71}) {
      EXPECT_LT(deviation(table, *pdf, 1000., x), 1e-12) << x;
   }
}

namespace {

// not a grid, so the table has its own knots; a cubic in ln x, so it is
// tabulated
class AnalyticPDF : public LHAPDF::PDF {
 public:
   double _xfxQ2(int id, double x, double q2) const override {
      return (1. + 0.1 * id) * std::pow(-std::log(x), 3) * std::log(q2);
   }
   void _xfxQ2(double x, double q2, std::vector<double> &ret) const override {
      ret.resize(13);
      for (int i = 0; i < 13; ++i) {
         ret[i] = _xfxQ2(i - 6, x, q2);
      }
   }
   bool inRangeQ2(double) const override { return true; }
   bool inRangeX(double x) const override { return x >= 0. && x <= 1.; }
};

} // namespace

// members of one set can have different x knots (e.g. PDF4LHC15_nlo_mc): a
// position located in one table is valid for the others
TEST(PDFTable, PositionsOfOtherGrids) {
   const auto pdf = load("MMHT2014nlo68cl"), same = load("MMHT2014nlo68cl/1");
   const AnalyticPDF other;
   const PDFTable central(*pdf, 1000.);
   const PDFTable member(*same, 1000., &central), separate(*same, 1000.);
   const PDFTable analytic(other, 1000., &central);
   ASSERT_NE(central.x_knots(), analytic.x_knots());
   ASSERT_GT(analytic.tabulated_intervals(), 190);
   EXPECT_EQ(&central.x_knots(), &member.x_knots()); // shared
   // the first is outside of the central grid, inside of the other one
   for (double x : {3e-7, 1.1e-5, 3e-4, 0.012, 0.23, 0.71, 0.95}) {
      const auto position = central.locate(x);
      EXPECT_EQ(member.at(position), member(x)) << x;
      EXPECT_EQ(separate.at(position), separate(x)) << x;
      EXPECT_EQ(analytic.at(position), analytic(x)) << x;
      EXPECT_LT(deviation(analytic, other, 1000., x), 1e-12) << x;
      EXPECT_EQ(central.at(analytic.locate(x)), central(x)) << x;
   }
}
