#include "loop_functions.hpp"

#include "looptools_backend.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include <fcntl.h>
#include <unistd.h>

#if !defined(RSYMSQCD_WITH_COLLIER) && !defined(RSYMSQCD_WITH_LOOPTOOLS)
#error "No library for the one-loop integrals"
#endif

namespace loop_functions {

namespace {

/// Sends the standard output to /dev/null while it exists: the libraries print
/// a banner when they are initialised and have no option to switch it off
class SilencedStdout {
 public:
   SilencedStdout() : saved_{dup(STDOUT_FILENO)} {
      std::fflush(stdout);
      if (const int null = open("/dev/null", O_WRONLY); null >= 0) {
         if (saved_ >= 0) {
            dup2(null, STDOUT_FILENO);
         }
         close(null);
      }
   }
   ~SilencedStdout() {
      if (saved_ >= 0) {
         std::fflush(stdout);
         dup2(saved_, STDOUT_FILENO);
         close(saved_);
      }
   }
   SilencedStdout(SilencedStdout const &) = delete;
   SilencedStdout &operator=(SilencedStdout const &) = delete;

 private:
   int saved_; ///< duplicate of the standard output, < 0 if that failed
};

// without set_library: LoopTools if it is built in (the unit tests' reference)
#ifdef RSYMSQCD_WITH_LOOPTOOLS
Library library = Library::LoopTools;
#else
Library library = Library::Collier;
#endif
bool library_chosen = false;
bool initialized = false;

} // namespace

#ifdef RSYMSQCD_WITH_COLLIER

extern "C" {
void rsym_collier_init();
void rsym_collier_set_mu2(double mu2);
void rsym_collier_set_deltas(double duv, double d1, double d2);
void rsym_collier_a(std::complex<double> *A, std::complex<double> *Auv,
                    const std::complex<double> *m02);
void rsym_collier_b(std::complex<double> *B, std::complex<double> *Buv,
                    const std::complex<double> *p10,
                    const std::complex<double> *m02,
                    const std::complex<double> *m12);
void rsym_collier_db(std::complex<double> *DB, std::complex<double> *DBuv,
                     const std::complex<double> *p10,
                     const std::complex<double> *m02,
                     const std::complex<double> *m12);
void rsym_collier_c(std::complex<double> *C, std::complex<double> *Cuv,
                    const std::complex<double> *p10,
                    const std::complex<double> *p21,
                    const std::complex<double> *p20,
                    const std::complex<double> *m02,
                    const std::complex<double> *m12,
                    const std::complex<double> *m22);
void rsym_collier_d(
   std::complex<double> *D, std::complex<double> *Duv,
   const std::complex<double> *p10, const std::complex<double> *p21,
   const std::complex<double> *p32, const std::complex<double> *p30,
   const std::complex<double> *p20, const std::complex<double> *p31,
   const std::complex<double> *m02, const std::complex<double> *m12,
   const std::complex<double> *m22, const std::complex<double> *m32);
}

namespace collier {

/*
 * Collier's results are linear in Delta_UV, Delta_IR1 and Delta_IR2, so three
 * evaluations per integral give all pole coefficients: with (Delta_UV,
 * Delta_IR1, Delta_IR2) = (0, 0, k) the finite part, with (1, 1, k) and (0, 0,
 * k + 1) the coefficients of 1/eps (UV and IR, as LoopTools' lambda = -1) and
 * of 1/eps^2 by difference. (Collier's separate Delta_UV coefficients can't
 * replace the second: Collier 1.2.10 gives 0 for DB00(0;0,0), whose value is
 * (Delta_IR1 - Delta_UV)/12.) Collier normalises
 * the integrals with Gamma(1 + eps), LoopTools with r_Gamma = Gamma(1 - eps)^2
 * Gamma(1 + eps)/Gamma(1 - 2 eps), which differ at O(eps^2): the finite parts
 * differ by a multiple k of the 1/eps^2 coefficient, which Delta_IR2 = k puts
 * into the finite part.
 */
// k = pi^2/6: checked against LoopTools (finite parts of IR-divergent C and D
// functions)
constexpr double ir2_shift = 1.6449340668482264; // pi^2/6

constexpr int rmax = 3;
constexpr int n0max = rmax / 2 + 1;
constexpr std::size_t nA = 1;
constexpr std::size_t nB = n0max * (rmax + 1);
constexpr std::size_t nDB = 2 * 3;
constexpr std::size_t nC = n0max * (rmax + 1) * (rmax + 1);
constexpr std::size_t nD = n0max * (rmax + 1) * (rmax + 1) * (rmax + 1);

// offsets of the coefficients in Collier's (column-major) arrays, in the order
// of loop_coefficients.def; B and DB share the enumeration, DB entries flagged
struct BIndex {
   std::size_t offset;
   bool derivative;
};
constexpr std::array b_offset{
#define LOOP_COEFF_B(name, n0, n1)                                             \
   BIndex{static_cast<std::size_t>((n0) + n0max * (n1)), false},
#define LOOP_COEFF_DB(name, n0, n1)                                            \
   BIndex{static_cast<std::size_t>((n0) + 2 * (n1)), true},
#include "loop_coefficients.def"
};
constexpr std::array c_offset{
#define LOOP_COEFF_C(name, n0, n1, n2)                                         \
   static_cast<std::size_t>((n0) + n0max * ((n1) + (rmax + 1) * (n2))),
#include "loop_coefficients.def"
};
constexpr std::array d_offset{
#define LOOP_COEFF_D(name, n0, n1, n2, n3)                                     \
   static_cast<std::size_t>(                                                   \
      (n0) + n0max * ((n1) + (rmax + 1) * ((n2) + (rmax + 1) * (n3)))),
#include "loop_coefficients.def"
};

/// which of the three Collier settings of (Delta_UV, Delta_IR1, Delta_IR2)
enum Setting : int { finite, single_pole, double_pole, n_settings };

int lambda = 0;
double mu2 = -1.;
int current_setting = -1;

void use_setting(int s) {
   if (s == current_setting) {
      return;
   }
   switch (s) {
   case finite:
      rsym_collier_set_deltas(0., 0., ir2_shift);
      break;
   case single_pole:
      rsym_collier_set_deltas(1., 1., ir2_shift);
      break;
   case double_pole:
      rsym_collier_set_deltas(0., 0., ir2_shift + 1.);
      break;
   default:
      break;
   }
   current_setting = s;
}

template <std::size_t M> struct KeyHash {
   std::size_t operator()(const std::array<double, M> &k) const noexcept {
      std::uint64_t h = 1469598103934665603ULL;
      for (double x : k) {
         std::uint64_t bits;
         std::memcpy(&bits, &x, sizeof bits);
         h ^= bits;
         h *= 1099511628211ULL;
      }
      return h;
   }
};

/// coefficients of one integral (all ranks) at the settings evaluated so far
template <std::size_t N> struct Entry {
   std::array<std::array<std::complex<double>, N>, n_settings> value{};
   std::array<bool, n_settings> done{};
};

/// cache of one kind of integral with M kinematic arguments and N coefficients;
/// Eval(T*, T* uv, const std::array<double, M>&) calls Collier
template <std::size_t M, std::size_t N, typename Eval> class Cache {
 public:
   explicit Cache(Eval e) : eval_(e) {}
   std::complex<double> get(const std::array<double, M> &args,
                            std::size_t offset) {
      Entry<N> &e = map_[args];
      const auto need = [&](int s) {
         if (!e.done[s]) {
            use_setting(s);
            std::array<std::complex<double>, N> uv; // unused, see above
            eval_(e.value[s].data(), uv.data(), args);
            e.done[s] = true;
         }
      };
      need(finite);
      switch (lambda) {
      case 0:
         return e.value[finite][offset];
      case -1:
         need(single_pole);
         return e.value[single_pole][offset] - e.value[finite][offset];
      case -2:
         need(double_pole);
         return e.value[double_pole][offset] - e.value[finite][offset];
      default:
         throw std::invalid_argument(
            "loop_functions: lambda must be 0, -1 or -2");
      }
   }
   void clear() { map_.clear(); }

 private:
   Eval eval_;
   std::unordered_map<std::array<double, M>, Entry<N>, KeyHash<M>> map_;
};

template <std::size_t M, std::size_t N, typename Eval>
Cache<M, N, Eval> make_cache(Eval e) {
   return Cache<M, N, Eval>(e);
}

template <std::size_t M>
std::array<std::complex<double>, M> to_complex(const std::array<double, M> &a) {
   std::array<std::complex<double>, M> c;
   for (std::size_t i = 0; i < M; ++i) {
      c[i] = a[i];
   }
   return c;
}

auto a_cache =
   make_cache<1, nA>([](auto *v, auto *uv, const std::array<double, 1> &a) {
      const auto c = to_complex(a);
      rsym_collier_a(v, uv, &c[0]);
   });
auto b_cache =
   make_cache<3, nB>([](auto *v, auto *uv, const std::array<double, 3> &a) {
      const auto c = to_complex(a);
      rsym_collier_b(v, uv, &c[0], &c[1], &c[2]);
   });
auto db_cache =
   make_cache<3, nDB>([](auto *v, auto *uv, const std::array<double, 3> &a) {
      const auto c = to_complex(a);
      rsym_collier_db(v, uv, &c[0], &c[1], &c[2]);
   });
auto c_cache =
   make_cache<6, nC>([](auto *v, auto *uv, const std::array<double, 6> &a) {
      const auto c = to_complex(a);
      rsym_collier_c(v, uv, &c[0], &c[1], &c[2], &c[3], &c[4], &c[5]);
   });
auto d_cache =
   make_cache<10, nD>([](auto *v, auto *uv, const std::array<double, 10> &a) {
      const auto c = to_complex(a);
      rsym_collier_d(v, uv, &c[0], &c[1], &c[2], &c[3], &c[4], &c[5], &c[6],
                     &c[7], &c[8], &c[9]);
   });

void clear_cache() {
   a_cache.clear();
   b_cache.clear();
   db_cache.clear();
   c_cache.clear();
   d_cache.clear();
}

void init() {
   rsym_collier_init();
   current_setting = -1;
   use_setting(finite);
}

void set_mudim(double m2) {
   if (m2 != mu2) {
      rsym_collier_set_mu2(m2);
      mu2 = m2;
      clear_cache();
   }
}

void set_lambda(int l) { lambda = l; }

std::complex<double> b0i(int i, double p, double m1, double m2) {
   const auto [offset, derivative] = b_offset[i];
   return derivative ? db_cache.get({p, m1, m2}, offset)
                     : b_cache.get({p, m1, m2}, offset);
}

} // namespace collier

#endif // RSYMSQCD_WITH_COLLIER

bool collier_available() {
#ifdef RSYMSQCD_WITH_COLLIER
   return true;
#else
   return false;
#endif
}

bool looptools_available() {
#ifdef RSYMSQCD_WITH_LOOPTOOLS
   return true;
#else
   return false;
#endif
}

void set_library(Library l) {
   if (l == Library::Collier && !collier_available()) {
      throw std::runtime_error("RSymSQCD was compiled without Collier");
   }
   if (l == Library::LoopTools && !looptools_available()) {
      throw std::runtime_error("RSymSQCD was compiled without LoopTools");
   }
   if (initialized && l != library) {
      throw std::logic_error(
         "loop_functions: the library can't change after the first use");
   }
   library = l;
   library_chosen = true;
}

Library get_library() { return library; }

// Collier is faster and stays stable for very heavy sgluons, where LoopTools'
// integrals lose all digits (gluino pairs at m_O >~ 30 m_gluino)
Library default_library() {
   return collier_available() ? Library::Collier : Library::LoopTools;
}

Library library_from_name(const std::string &name) {
   if (name == "LoopTools") {
      return Library::LoopTools;
   }
   if (name == "Collier") {
      return Library::Collier;
   }
   throw std::invalid_argument("unknown loop library '" + name +
                               "' (LoopTools or Collier)");
}

const char *library_name(Library l) {
   return l == Library::Collier ? "Collier" : "LoopTools";
}

const char *library_credits(Library l) {
   return l == Library::Collier
             ? "A. Denner, S. Dittmaier, L. Hofer, arXiv:1604.06792"
             : "T. Hahn, M. Perez-Victoria, hep-ph/9807565; based on FF by "
               "G. J. van Oldenborgh";
}

// returns the result of the first expression if Collier is selected, else of
// the second; compiles only the ones whose library is built in
#if defined(RSYMSQCD_WITH_COLLIER) && defined(RSYMSQCD_WITH_LOOPTOOLS)
#define RSYM_CALL(with_collier, with_looptools)                                \
   return library == Library::Collier ? with_collier : with_looptools
#elif defined(RSYMSQCD_WITH_COLLIER)
#define RSYM_CALL(with_collier, with_looptools) return with_collier
#else
#define RSYM_CALL(with_collier, with_looptools) return with_looptools
#endif

void initialize() {
   if (initialized) {
      return;
   }
   // without set_library (e.g. in the unit tests) the environment chooses
   if (!library_chosen) {
      if (const char *env = std::getenv("RSYMSQCD_LOOP_LIBRARY");
          env != nullptr && *env != 0) {
         set_library(library_from_name(env));
      }
   }
   initialized = true;
   const SilencedStdout silenced;
   RSYM_CALL(collier::init(), looptools::init());
}

void setmudim(double mu2) {
   initialize();
   RSYM_CALL(collier::set_mudim(mu2), looptools::set_mudim(mu2));
}

void setlambda(int lambda) {
   initialize();
   RSYM_CALL(collier::set_lambda(lambda), looptools::set_lambda(lambda));
}

void finish() {
   if (!initialized) {
      return;
   }
   RSYM_CALL(void(), looptools::finish());
}

void clearcache() {
   initialize();
   RSYM_CALL(collier::clear_cache(), looptools::clear_cache());
}

std::complex<double> A0(double m2) {
   initialize();
   RSYM_CALL(collier::a_cache.get({m2}, 0), looptools::a0(m2));
}

std::complex<double> B0i(Bcoeff i, double p, double m1, double m2) {
   initialize();
   RSYM_CALL(collier::b0i(i, p, m1, m2), looptools::b0i(i, p, m1, m2));
}

std::complex<double> C0i(Ccoeff i, double p1, double p2, double p1p2, double m1,
                         double m2, double m3) {
   initialize();
   RSYM_CALL(collier::c_cache.get({p1, p2, p1p2, m1, m2, m3},
                                  collier::c_offset[i]),
             looptools::c0i(i, p1, p2, p1p2, m1, m2, m3));
}

std::complex<double> D0i(Dcoeff i, double p1, double p2, double p3, double p4,
                         double p1p2, double p2p3, double m1, double m2,
                         double m3, double m4) {
   initialize();
   RSYM_CALL(collier::d_cache.get({p1, p2, p3, p4, p1p2, p2p3, m1, m2, m3, m4},
                                  collier::d_offset[i]),
             looptools::d0i(i, p1, p2, p3, p4, p1p2, p2p3, m1, m2, m3, m4));
}

#undef RSYM_CALL

} // namespace loop_functions
