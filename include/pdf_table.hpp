#ifndef PDF_TABLE_H_
#define PDF_TABLE_H_

#include <array>
#include <memory>
#include <vector>

namespace LHAPDF {
class PDF;
}

/// x f(x, muF) of the 13 partons (LHAPDF5 convention: pid + 6, the gluon at 6)
using PartonDensities = std::array<double, 13>;

/// The PDFs at a fixed factorisation scale, which every cross section asks for
/// very often. At fixed Q the bicubic interpolation of LHAPDF is a cubic in
/// ln x between two x knots of the grid, so a table of its coefficients gives
/// the same values (up to rounding) faster. Where this doesn't hold (other
/// interpolators, PDFs that aren't grids, x below the grid) LHAPDF is called.
class PDFTable {
 public:
   /// central: a table whose x knots are shared if they are the same, which
   /// makes at() faster for positions located in it
   PDFTable(LHAPDF::PDF const &pdf, double muF,
            PDFTable const *central = nullptr);

   PartonDensities operator()(double x) const { return at(locate(x)); }

   /// Position in the grid of one table: locate it once to evaluate many tables
   /// at the same x. Tables with other knots (the members of combined sets such
   /// as PDF4LHC15_nlo_mc have different ones) locate x again in at()
   struct Position {
      double x;
      int interval;     ///< -1: outside of the grid
      double u;         ///< in the interval, in [0, 1]
      const void *grid; ///< whose interval it is
   };
   Position locate(double x) const;
   PartonDensities at(Position const &) const;

   double muF() const { return muF_; }

   /// x knots of the PDF grid: the PDFs are smooth only between them, so
   /// integrals over momentum fractions are split there
   std::vector<double> const &x_knots() const { return grid_->x; }

   /// number of the intervals between knots that are tabulated
   int tabulated_intervals() const;

 private:
   struct Grid {
      std::vector<double> x, log_x; ///< knots
   };
   /// between two knots: sum_n c[n] u^n, u in [0, 1] linear in ln x
   struct Interval {
      std::array<PartonDensities, 4> c;
      bool is_cubic; ///< false: call LHAPDF
   };

   PartonDensities lhapdf(double x) const;
   Interval tabulate(double log_x_lo, double log_x_hi) const;

   LHAPDF::PDF const *pdf_;
   double muF_;
   std::shared_ptr<const Grid> grid_;
   std::vector<Interval> intervals_;
};

#endif // PDF_TABLE_H_
