#include "correlated_borns.hpp"
#include "models/MRSSM.hpp"

#include <vector>

// the functions are written by generate_soft_eikonal.wl
template <>
std::vector<CorrelatedBornMEs<MRSSM>> const &correlated_borns<MRSSM>() {
   constexpr auto q = ParticleKind::Quark;
   constexpr auto g = ParticleKind::Gluon;
   constexpr auto sq = ParticleKind::Squark;
   constexpr auto gl = ParticleKind::Gluino;
   constexpr auto O = ParticleKind::Sgluon;
   static const std::vector<CorrelatedBornMEs<MRSSM>> borns{
      {&MRSSM::matrixTree_uu_suLsuR,
       &MRSSM::matrixCorrelated_uu_suLsuR,
       nullptr,
       {q, q, sq, sq}},
      {&MRSSM::matrixTree_uubar_suLsuLdagger,
       &MRSSM::matrixCorrelated_uubar_suLsuLdagger,
       nullptr,
       {q, q, sq, sq}},
      {&MRSSM::matrixTree_ddbar_suLsuLdagger,
       &MRSSM::matrixCorrelated_ddbar_suLsuLdagger,
       nullptr,
       {q, q, sq, sq}},
      {&MRSSM::matrixTree_gg_suLsuLdagger,
       &MRSSM::matrixCorrelated_gg_suLsuLdagger,
       &MRSSM::matrixPolarisation_gg_suLsuLdagger,
       {g, g, sq, sq}},
      {&MRSSM::matrixTree_udbar_suLsdLdagger,
       &MRSSM::matrixCorrelated_udbar_suLsdLdagger,
       nullptr,
       {q, q, sq, sq}},
      {&MRSSM::matrixTree_uubar_glglbar,
       &MRSSM::matrixCorrelated_uubar_glglbar,
       nullptr,
       {q, q, gl, gl}},
      {&MRSSM::matrixTree_gg_glglbar,
       &MRSSM::matrixCorrelated_gg_glglbar,
       &MRSSM::matrixPolarisation_gg_glglbar,
       {g, g, gl, gl}},
      {&MRSSM::matrixTree_ug_suLglbar,
       &MRSSM::matrixCorrelated_ug_suLglbar,
       &MRSSM::matrixPolarisation_ug_suLglbar,
       {q, g, sq, gl}},
      {&MRSSM::matrixTree_uubar_sigmaOsigmaO,
       &MRSSM::matrixCorrelated_uubar_sigmaOsigmaO,
       nullptr,
       {q, q, O, O}},
      {&MRSSM::matrixTree_gg_sigmaOsigmaO,
       &MRSSM::matrixCorrelated_gg_sigmaOsigmaO,
       &MRSSM::matrixPolarisation_gg_sigmaOsigmaO,
       {g, g, O, O}},
   };
   return borns;
}
