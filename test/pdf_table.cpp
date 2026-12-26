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
