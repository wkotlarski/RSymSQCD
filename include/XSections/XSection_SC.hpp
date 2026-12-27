#ifndef SRC_XSECTION_SC_H_
#define SRC_XSECTION_SC_H_

#include "XSection.hpp"

#include "splitting_kernels.hpp"

#include <optional>

/// Soft and hard-collinear parts of the two-cutoff slicing (Harris-Owens,
/// hep-ph/0102128). All parts are computed as int dtau of partonic cross
/// sections at s = tau S (2 -> 2 Born or soft matrix elements integrated over
/// the scattering angle) times luminosities, which carry all dependence on the
/// momentum fractions and on z.
class XSection_SC: public XSection {
public:
   XSection_SC(
      XSectionParameters const& parameters,
      double m1, double m2,
      std::optional<std::function<double(double, double, double, double, double)>> f_soft,
      double dS, double dC,
      std::vector<std::array<int, 3>> flav,
      std::array<std::pair<SplittingKernel, std::optional<std::function<double(double, double, double, int)>>>, 2> sp,
      int integration_precision, int integration_verbosity
   ) : XSection{parameters, m1, m2, flav, integration_precision, integration_verbosity}, f_soft_{f_soft}, dS_{dS}, dC_{dC}, sp_{sp}
   {};

   std::array<double, 3> integrate();

private:
  /// partonic cross sections at s, which don't depend on the PDFs
  struct Partonic {
     double soft{};
     std::array<double, 2> born{};     ///< of the splitting on leg 0, 1
     std::array<double, 2> born_eps{}; ///< its O(eps) part (diagonal kernels)
  };
  /// d sigma/d tau of the soft and collinear parts in GeV^-2, for every PDF
  /// table
  std::vector<double> dsigma_dtau(double tau) const;
  double dsigma_dtau(PDFTable const &pdf, double tau, Partonic const &) const;
  /// soft partonic cross section at s
  double sigmahat_soft(double s) const;
  /// Born of the splitting on leg 0 or 1 at O(eps^order), integrated over T
  double sigmahat_born(int leg, double s, int order) const;
  /// end-point (z = 1 - dS) collinear part of leg 0 or 1 (diagonal kernels
  /// only)
  double collinear_endpoint(PDFTable const &pdf, int leg, double tau,
                            double lumi, Partonic const &) const;
  /// luminosity weighted with the x-dependent end-point terms of leg 0 or 1
  double luminosity_endpoint(PDFTable const &pdf, int leg, double tau,
                             double log_a) const;
  /// int dx/x int dz/z (PDFs x splitting kernel) of leg 0 or 1 (the
  /// hard-collinear part)
  double luminosity_collinear(PDFTable const &pdf, int leg, double tau,
                              double log_a) const;

  double alphas_{}; ///< alpha_s(muR), set in integrate()
  std::optional<std::function<double(double, double, double, double, double)>>
     f_soft_;
  const double dS_;
  const double dC_;
  std::array<std::pair<SplittingKernel, std::optional<std::function<double(
                                           double, double, double, int)>>>,
             2>
     sp_;
};

#endif // SRC_XSECTION_SC_H_
