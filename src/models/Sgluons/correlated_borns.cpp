#include "correlated_borns.hpp"
#include "models/Sgluons.hpp"

#include <vector>

// the functions are written by generate_soft_eikonal.wl
template <>
std::vector<CorrelatedBornMEs<Sgluons>> const &correlated_borns<Sgluons>() {
   constexpr auto q = ParticleKind::Quark;
   constexpr auto g = ParticleKind::Gluon;
   constexpr auto O = ParticleKind::Sgluon;
   static const std::vector<CorrelatedBornMEs<Sgluons>> borns{
      {&Sgluons::matrixTree_uubar_OO,
       &Sgluons::matrixCorrelated_uubar_OO,
       nullptr,
       {q, q, O, O}},
      {&Sgluons::matrixTree_gg_OO,
       &Sgluons::matrixCorrelated_gg_OO,
       &Sgluons::matrixPolarisation_gg_OO,
       {g, g, O, O}},
   };
   return borns;
}
