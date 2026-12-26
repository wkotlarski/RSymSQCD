#include "models/sgluon_pair_correlations.hpp"

#include "constants.hpp"

#include <array>
#include <cmath>
#include <numeric>
#include <vector>

namespace sgluon_pair {
namespace {

using catani_seymour::Vec4;

double dot(Vec4 const &a, Vec4 const &b) {
   return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
}

/// the correlators as quadratic forms of the two colour coefficients
class GluonColour {
 public:
   GluonColour() {
      std::array<std::array<std::array<double, 8>, 8>, 8> f{};
      auto set = [&](int a, int b, int c, double v) {
         --a, --b, --c;
         f[a][b][c] = f[b][c][a] = f[c][a][b] = v;
         f[b][a][c] = f[a][c][b] = f[c][b][a] = -v;
      };
      const double h = std::sqrt(3.) / 2.;
      set(1, 2, 3, 1.), set(1, 4, 7, .5), set(1, 5, 6, -.5), set(2, 4, 6, .5);
      set(2, 5, 7, .5), set(3, 4, 5, .5), set(3, 6, 7, -.5), set(4, 5, 8, h);
      set(6, 7, 8, h);
      using Tensor = std::vector<double>; // [a][b][c][d]
      constexpr int N = 4096;
      std::array<Tensor, 2> M{Tensor(N), Tensor(N)};
      auto digit = [](int n, int leg) { return (n >> (3 * (3 - leg))) & 7; };
      for (int n = 0; n < N; ++n) {
         const int a = digit(n, 0), b = digit(n, 1), c = digit(n, 2),
                   d = digit(n, 3);
         for (int e = 0; e < 8; ++e) {
            M[0][n] -= f[a][c][e] * f[b][e][d];
            M[1][n] -= f[b][c][e] * f[a][e][d];
         }
      }
      // T^x on a leg: i f_{a x a'}
      std::array<std::array<std::vector<Tensor>, 4>, 2> TM;
      for (int i = 0; i < 2; ++i) {
         for (int leg = 0; leg < 4; ++leg) {
            TM[i][leg].assign(8, Tensor(N));
            for (int x = 0; x < 8; ++x) {
               for (int n = 0; n < N; ++n) {
                  const int shift = 3 * (3 - leg), a = digit(n, leg);
                  for (int a2 = 0; a2 < 8; ++a2) {
                     TM[i][leg][x][n] +=
                        f[a][x][a2] * M[i][n + ((a2 - a) << shift)];
                  }
               }
            }
         }
      }
      auto product = [](Tensor const &x, Tensor const &y) {
         return std::inner_product(x.begin(), x.end(), y.begin(), 0.);
      };
      for (int i = 0; i < 2; ++i) {
         for (int j = 0; j < 2; ++j) {
            form[0][i][j] = product(M[i], M[j]);
            constexpr std::array<std::array<int, 2>, 4> pairs{
               {{0, 1}, {0, 2}, {0, 3}, {2, 3}}};
            for (int k = 0; k < 4; ++k) {
               for (int x = 0; x < 8; ++x) {
                  form[k + 1][i][j] +=
                     product(TM[i][pairs[k][0]][x], TM[j][pairs[k][1]][x]);
               }
            }
         }
      }
   }
   ColourCorrelators operator()(double t1, double u1) const {
      std::array<double, 5> r{};
      for (int k = 0; k < 5; ++k) {
         r[k] = form[k][0][0] * u1 * u1 + 2. * form[k][0][1] * u1 * t1 +
                form[k][1][1] * t1 * t1;
      }
      const double a3 = r[2] / r[0], a4 = r[3] / r[0]; // = b4, b3
      return {r[1] / r[0], r[4] / r[0], {{{a3, a4}, {a4, a3}}}};
   }

 private:
   std::array<std::array<std::array<double, 2>, 2>, 5> form{};
};

} // namespace

ColourCorrelators qqbar_correlators() {
   constexpr double fi = -CA / 4.;
   return {CA / 2. - CF, -CA / 2., {{{fi, fi}, {fi, fi}}}};
}

ColourCorrelators gg_correlators(double s, double T, double m2) {
   static const GluonColour colour;
   return colour(T - m2, m2 - s - T);
}

double gg_polarisation(CorrelatedBorn::Momenta const &p, int leg, Vec4 const &e,
                       double m2) {
   Vec4 const &a = p[leg], &b = p[1 - leg];
   const double ab = dot(a, b), s = 2. * ab;
   const double t1 = -2. * dot(a, p[2]), u1 = -s - t1;
   const double r1 = -m2 * s / (t1 * u1); // s pT^2/(t1 u1) - 1
   const double ep = dot(e, p[2]) - dot(e, b) / ab * dot(a, p[2]);
   return (1. + 4. * r1 * s / (t1 * u1) * ep * ep) / (1. + 2. * (1. + r1) * r1);
}

} // namespace sgluon_pair
