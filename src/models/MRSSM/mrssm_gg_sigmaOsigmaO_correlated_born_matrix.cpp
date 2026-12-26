std::array<double, 3> MRSSM::matrixCorrelated_gg_sigmaOsigmaO(const double alphas, const double S, const double T, const int Dminus4SeriesCoeff) const {
   const double MasssigmaO2 = pow<2>(MasssigmaO);
   const double f = pow<2>(alphas*pi);
   if (Dminus4SeriesCoeff == 0) {
      return {f*((18*(MasssigmaO2*MasssigmaO2 + S*S + S*T + T*T - MasssigmaO2*(S + 2*T))*(pow<4>(MasssigmaO2) - 4*pow<3>(MasssigmaO2)*T - 4*MasssigmaO2*(T*T)*(S + T) + T*T*pow<2>(S + T) + MasssigmaO2*MasssigmaO2*(S*S + 2*S*T + 6*(T*T))))/(S*S*pow<2>(MasssigmaO2 - T)*pow<2>(-MasssigmaO2 + S + T))),
              f*((-27*(2*(MasssigmaO2*MasssigmaO2) + S*S + 2*S*T + 2*(T*T) - 2*MasssigmaO2*(S + 2*T))*(pow<4>(MasssigmaO2) - 4*pow<3>(MasssigmaO2)*T - 4*MasssigmaO2*(T*T)*(S + T) + T*T*pow<2>(S + T) + MasssigmaO2*MasssigmaO2*(S*S + 2*S*T + 6*(T*T))))/(2.*(S*S)*pow<2>(MasssigmaO2 - T)*pow<2>(-MasssigmaO2 + S + T))),
              f*((-27*(MasssigmaO2*MasssigmaO2 + 2*(S*S) + 2*S*T + T*T - 2*MasssigmaO2*(S + T))*(pow<4>(MasssigmaO2) - 4*pow<3>(MasssigmaO2)*T - 4*MasssigmaO2*(T*T)*(S + T) + T*T*pow<2>(S + T) + MasssigmaO2*MasssigmaO2*(S*S + 2*S*T + 6*(T*T))))/(2.*(S*S)*pow<2>(MasssigmaO2 - T)*pow<2>(-MasssigmaO2 + S + T)))};
   }
   if (Dminus4SeriesCoeff == 1) {
      return {0., 0., 0.};
   }
   if (Dminus4SeriesCoeff == 2) {
      return {0., 0., 0.};
   }
   throw std::invalid_argument("matrixCorrelated_gg_sigmaOsigmaO: Dminus4SeriesCoeff must be 0, 1 or 2");
}

double MRSSM::matrixPolarisation_gg_sigmaOsigmaO(const double S, const double T, const int leg) const {
   const double MasssigmaO2 = pow<2>(MasssigmaO);
   if (leg == 0) {
      return (2*S*(pow<3>(MasssigmaO2) - 2*(MasssigmaO2*MasssigmaO2)*T + MasssigmaO2*T*(S + T)))/(pow<4>(MasssigmaO2) - 4*pow<3>(MasssigmaO2)*T - 4*MasssigmaO2*(T*T)*(S + T) + T*T*pow<2>(S + T) + MasssigmaO2*MasssigmaO2*(S*S + 2*S*T + 6*(T*T)));
   }
   if (leg == 1) {
      return (2*S*(pow<3>(MasssigmaO2) - 2*(MasssigmaO2*MasssigmaO2)*T + MasssigmaO2*T*(S + T)))/(pow<4>(MasssigmaO2) - 4*pow<3>(MasssigmaO2)*T - 4*MasssigmaO2*(T*T)*(S + T) + T*T*pow<2>(S + T) + MasssigmaO2*MasssigmaO2*(S*S + 2*S*T + 6*(T*T)));
   }
   throw std::invalid_argument("matrixPolarisation_gg_sigmaOsigmaO: not a gluon");
}
