#include "looptools_backend.hpp"

#include "clooptools.h"

#include <array>
#include <complex>

// libgfortran's flush subroutine; null if LoopTools was built with another
// compiler
extern "C" void _gfortran_flush_i4(const int *unit) __attribute__((weak));

namespace loop_functions::looptools {

namespace {

// LoopTools' index of each coefficient, in the order of loop_coefficients.def
// (the macros of clooptools.h expand the names to LoopTools' indices)
constexpr std::array b_index{
#define LOOP_COEFF_B(name, n0, n1) name,
#define LOOP_COEFF_DB(name, n0, n1) name,
#include "loop_coefficients.def"
};
constexpr std::array c_index{
#define LOOP_COEFF_C(name, n0, n1, n2) name,
#include "loop_coefficients.def"
};
constexpr std::array d_index{
#define LOOP_COEFF_D(name, n0, n1, n2, n3) name,
#include "loop_coefficients.def"
};

} // namespace

void init() {
   ltini();
   // writes the banner now, while the caller has silenced the standard output:
   // Fortran buffers it if the output goes to a file
   if (_gfortran_flush_i4 != nullptr) {
      constexpr int standard_output = 6;
      _gfortran_flush_i4(&standard_output);
   }
   // the coefficient of 1/eps (lambda = -1) contains the UV pole too
   ::setuvdiv(1);
}

void set_mudim(double mu2) { ::setmudim(mu2); }
void set_lambda(int lambda) { ::setlambda(lambda); }
void clear_cache() { ::clearcache(); }
void finish() { ltexi(); }

std::complex<double> a0(double m2) { return ::A0(m2); }

std::complex<double> b0i(int i, double p, double m1, double m2) {
   return ::B0i(b_index[i], p, m1, m2);
}

std::complex<double> c0i(int i, double p1, double p2, double p1p2, double m1,
                         double m2, double m3) {
   return ::C0i(c_index[i], p1, p2, p1p2, m1, m2, m3);
}

std::complex<double> d0i(int i, double p1, double p2, double p3, double p4,
                         double p1p2, double p2p3, double m1, double m2,
                         double m3, double m4) {
   return ::D0i(d_index[i], p1, p2, p3, p4, p1p2, p2p3, m1, m2, m3, m4);
}

} // namespace loop_functions::looptools
