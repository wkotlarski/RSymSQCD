#include "XSections/XSection_SC.hpp"
#include "constants.hpp"
#include "mathematica_wrapper.hpp"
#include "Li2.hpp"

#include <boost/math/special_functions/pow.hpp>

#include "cuba.h"
#include "LHAPDF/LHAPDF.h"

#include <thread>
#include <vector>

using boost::math::pow;

namespace {

int forwarder_sc(const int *, const double xx[],
   const int *, double ff[], void *userdata) {
   ff[0] = static_cast<XSection_SC*>(userdata)->integrand_sc(xx);
   return 0.;
}
int forwarder_c1(const int *, const double xx[],
   const int *, double ff[], void *userdata) {
    ff[0] = static_cast<XSection_SC*>(userdata)->integrand_c1(xx);
    return 0;
}
int forwarder_c2A(const int *, const double xx[],
   const int *, double ff[], void *userdata) {
    ff[0] = static_cast<XSection_SC*>(userdata)->integrand_c2A(xx);
    return 0.;
}
int forwarder_c2B(const int *, const double xx[],
   const int *, double ff[], void *userdata) {
    ff[0] = static_cast<XSection_SC*>(userdata)->integrand_c2B(xx);
    return 0.;
}

} // anonymous

std::array<double, 3> XSection_SC::integrate() {
   if (kinematically_closed()) {
      return {};
   }

   // integrals dimensions, number of integrands
   static constexpr int ncomp = 1;
   // accuraccy
   const double accuracy_rel_sc {std::pow(10., -integration_precision_)};
   const double accuracy_rel_c  {std::pow(10., -integration_precision_)};
   static constexpr double accuracy_abs {1e-12};

   static constexpr int neval_min = 10'000;
   long long int neval;
   static constexpr long long int neval_max {1'000'000'000};

   int nregions, fail;

   alphas_ = pdf_->alphasQ(muR_);

   const char* env_cubacores = std::getenv("CUBACORES");
   const int ncores = env_cubacores ? std::atoi(env_cubacores) : std::thread::hardware_concurrency();
   const int pn = 10'000; // this is Cuba's default, see arXiv:1408.6373
   cubacores(&ncores, &pn);

   double integral_sc[ncomp] {0.};
   double error_sc[ncomp]    {0.};
   double prob_sc[ncomp]     {0.};
   if (f_soft_.has_value()) {
      llCuhre(3, ncomp, forwarder_sc, this, 1,
         accuracy_rel_sc, accuracy_abs, integration_verbosity_,
         neval_min, neval_max, 1, nullptr, nullptr,
         &nregions, &neval, &fail, integral_sc, error_sc, prob_sc);
   }

   double integral_c1[ncomp] {0.};
   double error_c1[ncomp]    {0.};
   double prob_c1[ncomp]     {0.};
   if (sp_.at(0).first == SplittingKernel::Pqq || sp_.at(0).first == SplittingKernel::Pgg ||
       sp_.at(1).first == SplittingKernel::Pgg || sp_.at(1).first == SplittingKernel::Pgg) {
      llCuhre(3, ncomp, forwarder_c1, this, 1,
         accuracy_rel_c, accuracy_abs, integration_verbosity_,
         neval_min, neval_max, 1, nullptr, nullptr,
         &nregions, &neval, &fail, integral_c1, error_c1, prob_c1);
   }

   // c2A and c2B are finite in the dS->0 limit
   double integral_c2A[ncomp], error_c2A[ncomp], prob_c2A[ncomp];
   llCuhre(4, ncomp, forwarder_c2A, this, 1,
      accuracy_rel_c, accuracy_abs, integration_verbosity_,
      neval_min, neval_max, 1, nullptr, nullptr,
      &nregions, &neval, &fail, integral_c2A, error_c2A, prob_c2A);

   double integral_c2B[ncomp], error_c2B[ncomp], prob_c2B[ncomp];
   llCuhre(4, ncomp, forwarder_c2B, this, 1,
      accuracy_rel_c, accuracy_abs, integration_verbosity_,
      neval_min, neval_max, 1, nullptr, nullptr,
      &nregions, &neval, &fail, integral_c2B, error_c2B, prob_c2B);

   std::array <double, 3> result_finite {
      integral_sc[0]  + integral_c1[0] + integral_c2A[0] + integral_c2B[0],
      std::sqrt(pow<2>(error_sc[0]) + pow<2>(error_c1[0]) + pow<2>(error_c2A[0]) + pow<2>(error_c2B[0])),
      prob_sc[0]  + prob_c1[0] + prob_c2A[0] + prob_c2B[0]
   };

  return result_finite;
}

double XSection_SC::integrand_sc(const double xx[]) {

   const double x1min = s_threshold()/pow<2>(sqrtS_);
   static constexpr double xmax = 1.;
   const double x1 = x1min + (xmax-x1min)*xx[0];
   const double x2min = x1min/x1;
   const double x2 = x2min + (xmax-x2min)*xx[1];

   const double pdf_flux = parton_luminosity(x1, x2);

   const double s12 = x1 * x2 * pow<2>(sqrtS_);
   const double th = xx[2] * pi;
   const double alphas = alphas_;
   double result = pdf_flux * f_soft_.value()(alphas, s12, th, dS_, muR_);
   result *= to_fb;
   result *= 0.5/s12 * 1/(16.*pi) * std::sin(th) * beta(s12);

   // jacobian
   const double jacobian = pi*(1.-x1min)*(1.-x2min);
   result *= jacobian;
   return result;
}

double XSection_SC::integrand_c1(const double xx[]) {

   const double x1min = s_threshold()/pow<2>(sqrtS_);
   static constexpr double xmax = 1.;
   const double x1 = x1min + (xmax-x1min)*xx[0];
   const double x2min = x1min/x1;
   const double x2 = x2min + (xmax-x2min)*xx[1];

   const double s12 = x1 * x2 * pow<2>(sqrtS_);

   const auto [Tmin, Tmax] = t_range(s12);
   const double T = Tmin + (Tmax-Tmin)*xx[2];

   const double pdf_flux = parton_luminosity(x1, x2);

   const double alphas = alphas_;
   const double a = s12/pow<2>(muF_)*0.5*dC_;
   static constexpr int Nf = 5;
   double result = 0.;
   if (sp_.at(0).second) {
      const double xsec_ord0 = sp_.at(0).second.value()(alphas, s12, T, 0);
      const double xsec_ordEps = sp_.at(0).second.value()(alphas, s12, T, 1);
      if (sp_.at(0).first == SplittingKernel::Pqq) {
         result += CF*(2.*std::log(dS_) + 1.5)*(std::log(pow<2>(muR_/muF_))*xsec_ord0 - 2.*xsec_ordEps) +
            2.*CF*(
               -0.5*pow<2>(std::log(1 - dS_)) + 2*std::log(1 - dS_)*std::log(dS_) - pow<2>(std::log(dS_)) + pow<2>(std::log(1 - x1)) + (std::log(x1)*(-2*std::log(pow<2>(-1 + x1)) + std::log(x1)))/2. +
                std::log(a)*(std::log((-1 + dS_)*(-1 + x1)) - std::log(dS_*x1)) + polylogarithm::Li2(dS_) - polylogarithm::Li2(1 - x1)
			    )*xsec_ord0;
      }
      else if (sp_.at(0).first == SplittingKernel::Pgg) {
         result += (2.*CA*std::log(dS_) + (11*CA - 2*Nf)/6.)*(std::log(pow<2>(muR_/muF_))*xsec_ord0 - 2.*xsec_ordEps) +
            2.*CA*(
               -0.5*pow<2>(std::log(1 - dS_)) + 2*std::log(1 - dS_)*std::log(dS_) - pow<2>(std::log(dS_)) + pow<2>(std::log(1 - x1)) + (std::log(x1)*(-2*std::log(pow<2>(-1 + x1)) + std::log(x1)))/2. +
                std::log(a)*(std::log((-1 + dS_)*(-1 + x1)) - std::log(dS_*x1)) + polylogarithm::Li2(dS_) - polylogarithm::Li2(1 - x1)
			    )*xsec_ord0;
      }
   }
   if (sp_.at(1).second) {
      const double xsec_ord0 = sp_.at(1).second.value()(alphas, s12, T, 0);
      const double xsec_ordEps = sp_.at(1).second.value()(alphas, s12, T, 1);
      if (sp_.at(1).first == SplittingKernel::Pqq) {
         result += CF*(2.*std::log(dS_) + 1.5)*(std::log(pow<2>(muR_/muF_))*xsec_ord0 - 2.*xsec_ordEps) +
            2.*CF*(
            -0.5*pow<2>(std::log(1 - dS_)) + 2*std::log(1 - dS_)*std::log(dS_) - pow<2>(std::log(dS_)) + pow<2>(std::log(1 - x2)) + (std::log(x2)*(-2*std::log(pow<2>(-1 + x2)) + std::log(x2)))/2. +
             std::log(a)*(std::log((-1 + dS_)*(-1 + x2)) - std::log(dS_*x2)) + polylogarithm::Li2(dS_) - polylogarithm::Li2(1 - x2)
			    )*xsec_ord0;
      }
      else if (sp_.at(1).first == SplittingKernel::Pgg) {
         result += (2.*CA*std::log(dS_) + (11*CA - 2*Nf)/6.)*(std::log(pow<2>(muR_/muF_))*xsec_ord0 - 2.*xsec_ordEps) +
            2*CA*(
            -0.5*pow<2>(std::log(1 - dS_)) + 2*std::log(1 - dS_)*std::log(dS_) - pow<2>(std::log(dS_)) + pow<2>(std::log(1 - x2)) + (std::log(x2)*(-2*std::log(pow<2>(-1 + x2)) + std::log(x2)))/2. +
             std::log(a)*(std::log((-1 + dS_)*(-1 + x2)) - std::log(dS_*x2)) + polylogarithm::Li2(dS_) - polylogarithm::Li2(1 - x2)
			    )*xsec_ord0;
      }
   }

   const double jacobian = (xmax-x1min)*(xmax-x2min)*(Tmax-Tmin);
   result *= alphas/two_pi;

   return result*jacobian*pdf_flux*to_fb/(16.*pi*pow<2>(s12));
}

double XSection_SC::integrand_c2A(const double xx[]) {

   const double x1min = s_threshold()/pow<2>(sqrtS_);
   static constexpr double xmax = 1.;
   const double x1 = x1min + (xmax-x1min)*xx[0];
   const double x2min = x1min/x1;
   const double x2 = x2min + (xmax-x2min)*xx[1];

   const double s12 = x1 * x2 * pow<2>(sqrtS_);

   const double z = x1 + (1-dS_-x1)*xx[2];

   const auto [Tmin, Tmax] = t_range(s12);
   const double T = Tmin + (Tmax-Tmin)*xx[3];

   const double phaseFlux= 1/(16.*pi*pow<2>(s12));
   if (x1/z > 1.) {
      return 0.;
   }

   if (!sp_.at(0).second) {
      return 0.;
   }
   const double alphas = alphas_;
   const SplittingKernel kernel = sp_.at(0).first;
   const auto P = get_sp(kernel, z);
   const double born = sp_.at(0).second.value()(alphas, s12, T, 0);
   const double log_coll = std::log(0.5*dC_ * s12/pow<2>(muF_) * pow<2>(1 - z)/z);
   // the z -> 1 subtraction of the diagonal kernels
   const double c_rem = kernel == SplittingKernel::Pqq ? 2*CF/(1-z)
                      : kernel == SplittingKernel::Pgg ? 2*CA/(1-z) : 0.;
   // PDFs of all partons at x1, x1/z and x2, one LHAPDF call each
   thread_local std::vector<double> fa(13), fa_z(13), fb(13);
   xfx_all(x1, fa);
   xfx_all(x1/z, fa_z);
   xfx_all(x2, fb);
   double result = 0.;
   for (const auto& f : flav_) {
      const int pa = pdf_index(f.at(0)), pb = pdf_index(f.at(1));
      const double fz = fa_z[pa]/(x1/z);
      const double rem = c_rem*fa[pa]/x1;
      result += f.at(2) * fb[pb]/x2 * ((fz*P.at(0) - rem)*log_coll - fz*P.at(1));
   }
   result *= born*phaseFlux;

   result *= alphas/two_pi * 1/z * to_fb;

   // multiply by jakobian of integration variable transformation
   const double jacobian = (1.-x1min)*(1.-x2min)*(Tmax-Tmin)*(1-dS_-x1);
   result *= jacobian;

   return result;
}

double XSection_SC::integrand_c2B(const double xx[]) {

   const double x1min = s_threshold()/pow<2>(sqrtS_);
   static constexpr double xmax = 1.;
   const double x1 = x1min + (xmax-x1min)*xx[0];
   const double x2min = x1min/x1;
   const double x2 = x2min + (xmax-x2min)*xx[1];

   const double s12 = x1 * x2 * pow<2>(sqrtS_);

   const double z = x2 + (1-dS_-x2)*xx[2];

   const auto [Tmin, Tmax] = t_range(s12);
   const double T = Tmin + (Tmax-Tmin)*xx[3];

   const double phaseFlux= 1/(16.*pi*pow<2>(s12));
   if (x2/z > 1.) {
      return 0.;
   }

   if (!sp_.at(1).second) {
      return 0.;
   }
   const double alphas = alphas_;
   const SplittingKernel kernel = sp_.at(1).first;
   const auto P = get_sp(kernel, z);
   const double born = sp_.at(1).second.value()(alphas, s12, T, 0);
   const double log_coll = std::log(0.5*dC_ * s12/pow<2>(muF_) * pow<2>(1 - z)/z);
   // the z -> 1 subtraction of the diagonal kernels
   const double c_rem = kernel == SplittingKernel::Pqq ? 2*CF/(1-z)
                      : kernel == SplittingKernel::Pgg ? 2*CA/(1-z) : 0.;
   // PDFs of all partons at x2, x2/z and x1, one LHAPDF call each
   thread_local std::vector<double> fa(13), fa_z(13), fb(13);
   xfx_all(x2, fa);
   xfx_all(x2/z, fa_z);
   xfx_all(x1, fb);
   double result = 0.;
   for (const auto& f : flav_) {
      const int pa = pdf_index(f.at(1)), pb = pdf_index(f.at(0));
      const double fz = fa_z[pa]/(x2/z);
      const double rem = c_rem*fa[pa]/x2;
      result += f.at(2) * fb[pb]/x1 * ((fz*P.at(0) - rem)*log_coll - fz*P.at(1));
   }
   result *= born*phaseFlux;

   result *= alphas/two_pi * 1/z * to_fb;

   // multiply by jakobian of integration variable transformation
   const double jacobian = (1.-x1min)*(1.-x2min)*(Tmax-Tmin)*(1-dS_-x2);
   result *= jacobian;

   return result;
}
