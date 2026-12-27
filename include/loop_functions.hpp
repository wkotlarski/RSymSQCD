#ifndef LOOP_FUNCTIONS_H_
#define LOOP_FUNCTIONS_H_

// One-loop integrals for the generated virtual matrix elements, with LoopTools'
// C++ interface (A0, B0i, C0i, D0i with LoopTools' coefficient names, setmudim,
// setlambda, clearcache) and conventions, computed by LoopTools or by Collier
// (chosen with set_library before the first call). Results follow LoopTools'
// conventions with either library: the integrals are normalised with r_Gamma =
// Gamma(1-eps)^2 Gamma(1+eps)/Gamma(1-2eps), setlambda(0, -1, -2) selects the
// finite part, the coefficient of 1/eps (UV and IR) or of 1/eps^2. The
// libraries keep global state: don't call these functions from several threads.

#include <complex>
#include <string>

namespace loop_functions {

enum class Library { LoopTools, Collier };

/// selects the library; throws if it isn't compiled in. Call before any other
/// function.
void set_library(Library);
Library get_library();
Library library_from_name(
   const std::string &); ///< "LoopTools" or "Collier"; throws otherwise
const char *library_name(Library);
const char *library_credits(Library); ///< authors and reference
bool collier_available();   ///< built with ENABLE_COLLIER
bool looptools_available(); ///< built with ENABLE_LOOPTOOLS
/// default of the program: Collier if it is built in, else LoopTools
Library default_library();

/// initialises the selected library (once; called by the first use)
void initialize();
void setmudim(double mu2);
/// 0: finite part, -1: coefficient of 1/eps, -2: coefficient of 1/eps^2
void setlambda(int lambda);
/// LoopTools: prints its summary of warnings and errors (ltexi); Collier:
/// nothing
void finish();
/// forgets cached integrals (call after each phase-space point)
void clearcache();

enum Bcoeff : int {
#define LOOP_COEFF_B(name, n0, n1) name,
#define LOOP_COEFF_DB(name, n0, n1) name,
#include "loop_coefficients.def"
   n_B_coeffs
};
enum Ccoeff : int {
#define LOOP_COEFF_C(name, n0, n1, n2) name,
#include "loop_coefficients.def"
   n_C_coeffs
};
enum Dcoeff : int {
#define LOOP_COEFF_D(name, n0, n1, n2, n3) name,
#include "loop_coefficients.def"
   n_D_coeffs
};

std::complex<double> A0(double m2);
/// arguments in LoopTools' order: p^2, m1^2, m2^2
std::complex<double> B0i(Bcoeff i, double p, double m1, double m2);
/// p1^2, p2^2, (p1+p2)^2, m1^2, m2^2, m3^2
std::complex<double> C0i(Ccoeff i, double p1, double p2, double p1p2, double m1,
                         double m2, double m3);
/// p1^2, p2^2, p3^2, p4^2, (p1+p2)^2, (p2+p3)^2, m1^2, ..., m4^2
std::complex<double> D0i(Dcoeff i, double p1, double p2, double p3, double p4,
                         double p1p2, double p2p3, double m1, double m2,
                         double m3, double m4);

inline double Re(const std::complex<double> &z) { return z.real(); }
inline double Re(double x) { return x; }

} // namespace loop_functions

#endif // LOOP_FUNCTIONS_H_
