double MSSM::matrixTree_uubar_glgl(const double alphas, const double S, const double T, const int Dminus4SeriesCoeff) const {
   const double MassGlu2 = pow<2>(MassGlu);
   const double MassSq2 = pow<2>(MassSq);
   const double U = MassGlu2 + MassGlu2 - S - T;
   double res = 0.;
   if (Dminus4SeriesCoeff == 0) {
      res = (16*(alphas*alphas)*(pi*pi)*((4*pow<2>(S + T - U))/pow<2>(MassSq2 - U) + (4*pow<2>(S - T + U))/pow<2>(MassSq2 - T) + (2*S*(S + T + U))/((MassSq2 - T)*(MassSq2 - U)) + (18*(3*(S*S) + pow<2>(T - U) + 2*S*(T + U)))/(S*S) + (9*(3*(S*S)*(T + U) + pow<2>(T - U)*(T + U) + 4*S*(T*T + U*U) - 2*MassSq2*(3*(S*S) + pow<2>(T - U) + 2*S*(T + U))))/(S*(MassSq2 - T)*(MassSq2 - U))))/27.;
   }
   else if (Dminus4SeriesCoeff == 1) {
      res = (16*(alphas*alphas)*(pi*pi)*(2*pow<2>(MassSq2) + T*T + U*U + S*(T + U) - 2*MassSq2*(S + T + U)))/(3.*(MassSq2 - T)*(MassSq2 - U));
   }
   else if (Dminus4SeriesCoeff == 2) {
      res = 0;
   }
   if(std::isinf(res)) {
      const double beta = std::abs(1 - pow<2>(MassGlu + MassGlu)/S);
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
