#ifndef RSYMSQCD_QUADRATURE_HPP
#define RSYMSQCD_QUADRATURE_HPP

#include <boost/math/quadrature/gauss.hpp>
#include <boost/math/quadrature/gauss_kronrod.hpp>

#include <algorithm>
#include <cstddef>
#include <functional>
#include <type_traits>
#include <vector>

namespace quadrature {

struct Result {
   double value{};
   double error{};     ///< |Kronrod - Gauss| summed over the intervals
   long evaluations{}; ///< number of integrand evaluations
   /// integrals of the components after the first, see adaptive_gauss_kronrod
   std::vector<double> others;
};

/// 15-point Gauss-Kronrod rule on [a, b] (error estimate from the embedded
/// 7-point Gauss rule)
Result gauss_kronrod_15(std::function<double(double)> const &f, double a,
                        double b);

/// Integrand evaluated at many points at once (e.g. in parallel processes);
/// with several components: those of the first point, of the second, ...
using BatchFunction =
   std::function<std::vector<double>(std::vector<double> const &)>;

/// Adaptive 15-point Gauss-Kronrod on [a, b] until
/// error <= max(rel_tol |value|, l1_tol * integral of |f|).
/// l1_tol > 0 is for inner integrals of nested ones: where the integral is
/// small compared with its integrand (a zero of a partonic cross section), a
/// relative accuracy of the value is neither needed nor reachable with an
/// integrand that has rounding noise (LoopTools near large mass ratios).
/// Starts with initial_intervals equal intervals; in each step all intervals
/// with more than their share of the allowed error are bisected, and the nodes
/// of all new intervals are evaluated in one call of f. Warns (logger
/// "console") when max_intervals is reached before the accuracy. Returns at
/// once if the integral isn't finite (an integrand that is NaN).
/// With components > 1 the nodes are chosen for the first component alone, and
/// the others are integrated with the same nodes: for variations of the first.
Result adaptive_gauss_kronrod(BatchFunction const &f, double a, double b,
                              double rel_tol, int initial_intervals = 4,
                              int max_intervals = 2000, double l1_tol = 0.,
                              std::size_t components = 1);

/// The same for an integrand evaluated point by point in this process
Result adaptive_gauss_kronrod(std::function<double(double)> const &f, double a,
                              double b, double rel_tol,
                              int initial_intervals = 1,
                              int max_intervals = 2000, double l1_tol = 0.);

/// Evaluates f (with a fixed number of components) at all xs in up to nproc
/// forked processes (in this process if nproc <= 1). For integrands with global
/// state that can't run in threads, such as LoopTools.
std::vector<double>
map_in_processes(std::vector<double> const &xs,
                 std::function<std::vector<double>(double)> const &f, int nproc,
                 std::size_t components = 1);

/// number of processes for map_in_processes: CUBACORES if set (as for Cuba),
/// else the number of cores
int number_of_processes();

/// {a, b} and the points t(k) of all knots k that lie inside (a, b), sorted
template <class T>
std::vector<double> breakpoints(double a, double b,
                                std::vector<double> const &knots, T const &t) {
   std::vector<double> p{a, b};
   for (double k : knots) {
      const double y = t(k);
      if (y > a && y < b) {
         p.push_back(y);
      }
   }
   std::sort(p.begin(), p.end());
   return p;
}

/// node(x, weight) for all nodes of a piecewise rule: an N-point Gauss rule (N
/// < 10) or the 15-point Gauss-Kronrod rule (N = 15) on each interval between
/// consecutive points p. For integrands that are smooth only piecewise (PDFs
/// between their grid knots)
template <int N, class F>
void for_each_node(std::vector<double> const &p, F const &node) {
   using boost::math::quadrature::gauss;
   using boost::math::quadrature::gauss_kronrod;
   using Rule = std::conditional_t<N == 15, gauss_kronrod<double, 15>,
                                   gauss<double, N == 15 ? 7 : N>>;
   // the non-negative nodes on [-1, 1]
   auto const &t = Rule::abscissa();
   auto const &w = Rule::weights();
   for (std::size_t i = 0; i + 1 < p.size(); ++i) {
      const double mid = 0.5 * (p[i] + p[i + 1]),
                   half = 0.5 * (p[i + 1] - p[i]);
      for (std::size_t k = 0; k < t.size(); ++k) {
         node(mid + half * t[k], half * w[k]);
         if (t[k] != 0.) {
            node(mid - half * t[k], half * w[k]);
         }
      }
   }
}

} // namespace quadrature

#endif // RSYMSQCD_QUADRATURE_HPP
