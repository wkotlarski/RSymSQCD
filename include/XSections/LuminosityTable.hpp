#ifndef LUMINOSITYTABLE_HPP
#define LUMINOSITYTABLE_HPP

#include <functional>
#include <vector>

/// Interpolation table of a parton luminosity L(tau) from tau_min to 1: the
/// 2 -> 3 matrix elements don't depend on the boost of the partonic system, so
/// the integral over its rapidity is done once, in the luminosity
class LuminosityTable {
 public:
   LuminosityTable() = default;
   /// luminosity is called from several threads; verbose: logs the accuracy
   LuminosityTable(std::function<double(double)> const &luminosity,
                   double tau_min, bool verbose);
   double operator()(double tau) const;

 private:
   /// L on nodes equidistant in logit(tau) = ln(tau/(1 - tau)), in which ln L
   /// is nearly linear at both ends (L ~ tau^-a for small tau, (1 - tau)^b near
   /// 1), and ln L (0 where L <= 0)
   std::vector<double> lumi_, log_lumi_;
   /// whether ln L is interpolated between nodes i and i + 1 (all 4 nodes
   /// around positive and of similar size), otherwise L
   std::vector<char> interpolate_log_;
   double logit_min_{}, logit_step_{};
};

#endif // LUMINOSITYTABLE_HPP
