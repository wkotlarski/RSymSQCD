#ifndef LOOPTOOLS_BACKEND_H_
#define LOOPTOOLS_BACKEND_H_

// LoopTools backend of loop_functions.hpp, in its own translation unit because
// clooptools.h defines the coefficient names (bb0, cc0, ...) and Re as macros.
// Coefficient arguments are the positions in loop_coefficients.def (the
// enumerators of loop_functions.hpp).

#include <complex>

namespace loop_functions::looptools {

void init();
void set_mudim(double mu2);
void set_lambda(int lambda);
void clear_cache();
void finish();
std::complex<double> a0(double m2);
std::complex<double> b0i(int i, double p, double m1, double m2);
std::complex<double> c0i(int i, double p1, double p2, double p1p2, double m1,
                         double m2, double m3);
std::complex<double> d0i(int i, double p1, double p2, double p3, double p4,
                         double p1p2, double p2p3, double m1, double m2,
                         double m3, double m4);

} // namespace loop_functions::looptools

#endif // LOOPTOOLS_BACKEND_H_
