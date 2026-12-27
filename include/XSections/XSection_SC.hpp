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
  std::vector<double> dsigma_dtau(Tables, double tau, Partonic const &,
                                  Rule) const;
  /// soft partonic cross section at s
  double sigmahat_soft(double s) const;
  /// Born of the splitting on leg 0 or 1 at O(eps^order), integrated over T
  double sigmahat_born(int leg, double s, int order) const;
  /// The parts below are for each of the PDF tables; log_a = ln(dC s/(2 muF^2))
  /// of each. End-point (z = 1 - dS) terms of the collinear splitting on leg 0
  /// or 1, times 2 pi/alpha_s; lumi: the luminosities
  std::vector<double> collinear_endpoint(Tables, int leg, double tau,
                                         std::vector<double> const &lumi,
                                         std::vector<double> const &log_a,
                                         Partonic const &, Rule) const;
  /// luminosity weighted with the x-dependent end-point terms of leg 0 or 1
  std::vector<double> luminosity_endpoint(Tables, int leg, double tau,
                                          std::vector<double> const &log_a,
                                          Rule) const;
  /// int dx/x int dz/z (PDFs x splitting kernel) of leg 0 or 1 (the
  /// hard-collinear part)
  std::vector<double> luminosity_collinear(Tables, int leg, double tau,
                                           std::vector<double> const &log_a,
                                           Rule) const;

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
