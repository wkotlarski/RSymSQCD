#ifndef LUMINOSITYTABLE_HPP
#define LUMINOSITYTABLE_HPP

#include <array>
#include <cstddef>
#include <functional>
#include <vector>

/// Interpolation tables of a parton luminosity L(tau) from tau_min to 1: the
/// 2 -> 3 matrix elements don't depend on the boost of the partonic system, so
/// the integral over its rapidity is done once, in the luminosity
class LuminosityTable {
 public:
   /// One table for each luminosity (of different PDFs) that the function
   /// returns; it is called from several threads
   static std::vector<LuminosityTable>
   build(std::function<std::vector<double>(double)> const &luminosities,
         std::size_t n_tables, double tau_min);

   /// position of tau, the same for all tables of one build(): the node i below
   /// tau and the coefficients of the nodes i - 1 to i + 2; i = 0: L = 0 (above
   /// the last)
   struct Position {
      int i{};
      std::array<double, 4> coefficients{};
   };
   Position locate(double tau) const;
   double at(Position const &) const;

   /// logs the accuracy of the interpolation; exact: the tabulated L(tau)
   void log_accuracy(std::function<double(double)> const &exact) const;

 private:
   /// tau at t steps from the first node
   double tau_at(double t) const;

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
