#include "pdf_table.hpp"

#include "LHAPDF/GridPDF.h"
#include "LHAPDF/PDF.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

PDFTable::PDFTable(LHAPDF::PDF const &pdf, double muF) : pdf_{&pdf}, muF_{muF} {
   if (auto const *grid = dynamic_cast<LHAPDF::GridPDF const *>(pdf_)) {
      x_knots_ = grid->xKnots();
   } else {
      // not a grid: 200 intervals equidistant in ln x down to 1e-7
      for (int i = 0; i <= 200; ++i) {
         x_knots_.push_back(std::pow(1e-7, 1. - i / 200.));
      }
   }
   log_x_knots_.reserve(x_knots_.size());
   for (double x : x_knots_) {
      log_x_knots_.push_back(std::log(x));
   }
   intervals_.reserve(x_knots_.size());
   for (std::size_t i = 0; i + 1 < x_knots_.size(); ++i) {
      intervals_.push_back(tabulate(log_x_knots_[i], log_x_knots_[i + 1]));
   }
}

PartonDensities PDFTable::lhapdf(double x) const {
   thread_local std::vector<double> xf(13);
   pdf_->xfxQ(x, muF_, xf);
   PartonDensities result;
   std::copy_n(xf.begin(), result.size(), result.begin());
   return result;
}

PDFTable::Interval PDFTable::tabulate(double log_x_lo, double log_x_hi) const {
   auto at = [&](double u) {
      return lhapdf(std::exp(log_x_lo + u * (log_x_hi - log_x_lo)));
   };
   constexpr std::array<double, 4> nodes{0.05, 0.35, 0.65, 0.95};
   std::array<PartonDensities, 4> y;
   std::transform(nodes.begin(), nodes.end(), y.begin(), at);

   Interval result{};
   double scale = 0.;
   for (std::size_t p = 0; p < y[0].size(); ++p) {
      // Newton's divided differences, then the coefficients of u^n
      std::array<double, 4> d{};
      for (std::size_t a = 0; a < 4; ++a) {
         d[a] = y[a][p];
         scale = std::max(scale, std::abs(d[a]));
      }
      for (std::size_t j = 1; j < 4; ++j) {
         for (std::size_t a = 3; a >= j; --a) {
            d[a] = (d[a] - d[a - 1]) / (nodes[a] - nodes[a - j]);
         }
      }
      std::array<double, 4> c{d[3], 0., 0., 0.};
      for (int a = 2; a >= 0; --a) {
         for (std::size_t n = 3; n > 0; --n) {
            c[n] = c[n - 1] - nodes[a] * c[n];
         }
         c[0] = d[a] - nodes[a] * c[0];
      }
      for (std::size_t n = 0; n < 4; ++n) {
         result.c[n][p] = c[n];
      }
   }

   // is it a cubic? Compare at points that weren't used, relative to the
   // largest parton density of the interval
   constexpr double tolerance = 1e-12;
   result.is_cubic = true;
   for (double u : {0.01, 0.2, 0.5, 0.8, 0.99}) {
      const auto exact = at(u);
      for (std::size_t p = 0; p < exact.size(); ++p) {
         auto const &c = result.c;
         const double value =
            c[0][p] + u * (c[1][p] + u * (c[2][p] + u * c[3][p]));
         // written so that a NaN counts as a deviation
         if (!(std::abs(value - exact[p]) <= tolerance * scale)) {
            result.is_cubic = false;
         }
      }
   }
   return result;
}

PDFTable::Position PDFTable::locate(double x) const {
   if (!(x >= x_knots_.front() && x <= x_knots_.back())) {
      return {x, -1, 0.};
   }
   const double log_x = std::log(x);
   // the interval that contains x (the last one for x = its upper end)
   const auto upper =
      std::upper_bound(log_x_knots_.begin() + 1, log_x_knots_.end() - 1, log_x);
   const auto i = static_cast<std::size_t>(upper - log_x_knots_.begin()) - 1;
   return {x, static_cast<int>(i),
           (log_x - log_x_knots_[i]) / (log_x_knots_[i + 1] - log_x_knots_[i])};
}

PartonDensities PDFTable::at(Position const &position) const {
   if (position.interval < 0 || !intervals_[position.interval].is_cubic) {
      return lhapdf(position.x);
   }
   auto const &c = intervals_[position.interval].c;
   const double u = position.u;
   PartonDensities result;
   for (std::size_t p = 0; p < result.size(); ++p) {
      result[p] = c[0][p] + u * (c[1][p] + u * (c[2][p] + u * c[3][p]));
   }
   return result;
}

int PDFTable::tabulated_intervals() const {
   return static_cast<int>(
      std::count_if(intervals_.begin(), intervals_.end(),
                    [](Interval const &i) { return i.is_cubic; }));
}
