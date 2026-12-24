#include "quadrature.hpp"

#include "spdlog/spdlog.h"
#include <boost/math/quadrature/gauss.hpp>
#include <boost/math/quadrature/gauss_kronrod.hpp>

#include <sys/wait.h>
#include <unistd.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace quadrature {

namespace {

// nodes of the 15-point rule on [-1, 1]: Boost gives the non-negative ones, the
// 7-point Gauss nodes are those with even index
struct Rule15 {
   std::vector<double> x; // 15 nodes on [-1, 1]
   std::vector<double> wk,
      wg; // Kronrod and Gauss weights (0 for Kronrod-only nodes)
   Rule15() {
      auto const &xa =
         boost::math::quadrature::gauss_kronrod<double, 15>::abscissa();
      auto const &wka =
         boost::math::quadrature::gauss_kronrod<double, 15>::weights();
      auto const &wga = boost::math::quadrature::gauss<double, 7>::weights();
      for (std::size_t i = xa.size(); i-- > 1;) {
         push(-xa[i], wka[i], i % 2 == 0 ? wga[i / 2] : 0.);
      }
      for (std::size_t i = 0; i < xa.size(); ++i) {
         push(xa[i], wka[i], i % 2 == 0 ? wga[i / 2] : 0.);
      }
   }
   void push(double xi, double k, double g) {
      x.push_back(xi);
      wk.push_back(k);
      wg.push_back(g);
   }
};

Rule15 const &rule() {
   static const Rule15 r;
   return r;
}

struct Interval {
   double a, b, value, error;
   double l1; // integral of |f|
};

std::vector<double> nodes(double a, double b) {
   auto const &r = rule();
   const double c = 0.5 * (a + b), h = 0.5 * (b - a);
   std::vector<double> xs(r.x.size());
   for (std::size_t i = 0; i < xs.size(); ++i) {
      xs[i] = c + h * r.x[i];
   }
   return xs;
}

Interval apply(double a, double b, double const *fx) {
   auto const &r = rule();
   const double h = 0.5 * (b - a);
   double k = 0., g = 0., l1 = 0.;
   for (std::size_t i = 0; i < r.x.size(); ++i) {
      k += r.wk[i] * fx[i];
      g += r.wg[i] * fx[i];
      l1 += r.wk[i] * std::abs(fx[i]);
   }
   return {a, b, h * k, std::abs(h * (k - g)), std::abs(h) * l1};
}

} // anonymous namespace

Result gauss_kronrod_15(std::function<double(double)> const &f, double a,
                        double b) {
   const auto xs = nodes(a, b);
   std::vector<double> fx(xs.size());
   std::transform(xs.begin(), xs.end(), fx.begin(), f);
   const auto i = apply(a, b, fx.data());
   return {i.value, i.error, static_cast<long>(xs.size())};
}

Result adaptive_gauss_kronrod(BatchFunction const &f, double a, double b,
                              double rel_tol, int initial_intervals,
                              int max_intervals, double l1_tol) {
   const std::size_t n = rule().x.size();
   auto evaluate = [&](std::vector<std::pair<double, double>> const &bounds,
                       long &evaluations) {
      std::vector<double> xs;
      xs.reserve(bounds.size() * n);
      for (auto const &[lo, hi] : bounds) {
         const auto x = nodes(lo, hi);
         xs.insert(xs.end(), x.begin(), x.end());
      }
      const auto fx = f(xs);
      if (fx.size() != xs.size()) {
         throw std::runtime_error(
            "adaptive_gauss_kronrod: wrong number of function values");
      }
      evaluations += static_cast<long>(xs.size());
      std::vector<Interval> result;
      for (std::size_t i = 0; i < bounds.size(); ++i) {
         result.push_back(
            apply(bounds[i].first, bounds[i].second, fx.data() + i * n));
      }
      return result;
   };

   long evaluations = 0;
   std::vector<std::pair<double, double>> bounds;
   for (int i = 0; i < initial_intervals; ++i) {
      bounds.emplace_back(a + (b - a) * i / initial_intervals,
                          a + (b - a) * (i + 1) / initial_intervals);
   }
   std::vector<Interval> intervals = evaluate(bounds, evaluations);

   while (true) {
      double value = 0., error = 0., l1 = 0., l1_f = 0.;
      for (auto const &i : intervals) {
         value += i.value;
         error += i.error;
         l1 += std::abs(i.value);
         l1_f += i.l1;
      }
      // the last bound ends the refinement of integrals that vanish or cancel
      // to rounding errors
      const double allowed =
         std::max({rel_tol * std::abs(value), l1_tol * l1_f, 1e-14 * l1});
      if (error <= allowed) {
         return {value, error, evaluations};
      }
      if (static_cast<int>(intervals.size()) >= max_intervals) {
         if (auto log = spdlog::get("console")) {
            log->warn(
               "adaptive_gauss_kronrod: {} intervals on [{:.6g}, {:.6g}] "
               "reached, integral {:.6e} +- {:.1e} (wanted {:.1e})",
               max_intervals, a, b, value, error, allowed);
         }
         return {value, error, evaluations};
      }
      // bisect every interval with more than its share of the allowed error
      // (at least the worst one)
      const double share = allowed / intervals.size();
      std::vector<Interval> keep;
      bounds.clear();
      const auto worst = std::max_element(
         intervals.begin(), intervals.end(),
         [](auto const &x, auto const &y) { return x.error < y.error; });
      for (auto it = intervals.begin(); it != intervals.end(); ++it) {
         if (it->error > share || it == worst) {
            const double mid = 0.5 * (it->a + it->b);
            bounds.emplace_back(it->a, mid);
            bounds.emplace_back(mid, it->b);
         } else {
            keep.push_back(*it);
         }
      }
      auto refined = evaluate(bounds, evaluations);
      keep.insert(keep.end(), refined.begin(), refined.end());
      intervals = std::move(keep);
   }
}

Result adaptive_gauss_kronrod(std::function<double(double)> const &f, double a,
                              double b, double rel_tol, int initial_intervals,
                              int max_intervals, double l1_tol) {
   auto batch = [&](std::vector<double> const &xs) {
      std::vector<double> values(xs.size());
      std::transform(xs.begin(), xs.end(), values.begin(), f);
      return values;
   };
   return adaptive_gauss_kronrod(batch, a, b, rel_tol, initial_intervals,
                                 max_intervals, l1_tol);
}

extern "C" void _gfortran_flush_i4(int *unit) __attribute__((weak));

namespace {

/// writes out everything buffered for stdout and stderr (C++ streams, C stdio
/// and, if linked, the gfortran units): a forked child must not inherit
/// buffered output, or the output appears twice when the child flushes
void flush_all_output() {
   std::cout.flush();
   std::cerr.flush();
   std::fflush(nullptr);
   if (_gfortran_flush_i4 != nullptr) {
      _gfortran_flush_i4(nullptr);
   }
}

} // anonymous namespace

std::vector<double> map_in_processes(std::vector<double> const &xs,
                                     std::function<double(double)> const &f,
                                     int nproc) {
   std::vector<double> result(xs.size());
   nproc = std::min<int>(nproc, static_cast<int>(xs.size()));
   if (nproc <= 1) {
      std::transform(xs.begin(), xs.end(), result.begin(), f);
      return result;
   }
   struct Child {
      pid_t pid;
      int fd;
      std::size_t begin, end;
   };
   std::vector<Child> children;
   flush_all_output();
   for (int p = 0; p < nproc; ++p) {
      const std::size_t begin = xs.size() * p / nproc,
                        end = xs.size() * (p + 1) / nproc;
      int fds[2];
      if (pipe(fds) != 0) {
         throw std::runtime_error("map_in_processes: pipe failed");
      }
      const pid_t pid = fork();
      if (pid < 0) {
         throw std::runtime_error("map_in_processes: fork failed");
      }
      if (pid == 0) {
         close(fds[0]);
         std::vector<double> part(end - begin);
         for (std::size_t i = begin; i < end; ++i) {
            part[i - begin] = f(xs[i]);
         }
         const char *data = reinterpret_cast<const char *>(part.data());
         std::size_t left = part.size() * sizeof(double);
         while (left > 0) {
            const ssize_t w = write(fds[1], data, left);
            if (w <= 0) {
               _exit(1);
            }
            data += w;
            left -= static_cast<std::size_t>(w);
         }
         close(fds[1]);
         _exit(0);
      }
      close(fds[1]);
      children.push_back({pid, fds[0], begin, end});
   }
   bool ok = true;
   for (auto const &c : children) {
      char *data = reinterpret_cast<char *>(result.data() + c.begin);
      std::size_t left = (c.end - c.begin) * sizeof(double);
      while (left > 0) {
         const ssize_t r = read(c.fd, data, left);
         if (r <= 0) {
            ok = false;
            break;
         }
         data += r;
         left -= static_cast<std::size_t>(r);
      }
      close(c.fd);
      int status = 0;
      waitpid(c.pid, &status, 0);
      ok = ok && WIFEXITED(status) && WEXITSTATUS(status) == 0;
   }
   if (!ok) {
      throw std::runtime_error("map_in_processes: a worker process failed");
   }
   return result;
}

int number_of_processes() {
   if (const char *env = std::getenv("CUBACORES")) {
      return std::atoi(env);
   }
   return static_cast<int>(std::thread::hardware_concurrency());
}

} // namespace quadrature
