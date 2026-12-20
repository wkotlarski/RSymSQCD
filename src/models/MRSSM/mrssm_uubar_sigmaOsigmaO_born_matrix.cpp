double MRSSM::matrixTree_uubar_sigmaOsigmaO(const double alphas, const double S, const double T, const int Dminus4SeriesCoeff) const {
   const double MasssigmaO2 = pow<2>(MasssigmaO);
   const double U = MasssigmaO2 + MasssigmaO2 - S - T;
   double res = 0.;
   if (Dminus4SeriesCoeff == 0) {
      res = (-64*(alphas*alphas)*(pi*pi)*(pow<2>(MasssigmaO2) - T*U))/(3.*(S*S));
   }
   else if (Dminus4SeriesCoeff == 1) {
      res = 0;
   }
   else if (Dminus4SeriesCoeff == 2) {
      res = 0;
   }
   if(std::isinf(res)) {
      const double beta = std::abs(1 - pow<2>(MasssigmaO + MasssigmaO)/S);
      if (beta < 1e-10) {
         spdlog::get("console")->warn("Infinity in the 2->2 |ME|^2 at threshold (β = {}). Returning 0.", beta);
         return 0.;
      }
      else {
         spdlog::get("console")->error("Infinity in the 2->2 |ME|^2 for β = {}", beta);
         return res;
      }
   }
   else {
      return res;
   }
}
