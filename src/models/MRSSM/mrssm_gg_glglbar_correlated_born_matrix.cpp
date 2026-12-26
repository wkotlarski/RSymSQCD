std::array<double, 3> MRSSM::matrixCorrelated_gg_glglbar(const double alphas, const double S, const double T, const int Dminus4SeriesCoeff) const {
   const double MassGlu2 = pow<2>(MassGlu);
   const double f = pow<2>(alphas*pi);
   if (Dminus4SeriesCoeff == 0) {
      return {f*((-36*(MassGlu2*MassGlu2 + S*S + S*T + T*T - MassGlu2*(S + 2*T))*(2*pow<4>(MassGlu2) - 8*pow<3>(MassGlu2)*T + MassGlu2*MassGlu2*(3*(S*S) + 4*S*T + 12*(T*T)) + T*(pow<3>(S) + 3*(S*S)*T + 4*S*(T*T) + 2*pow<3>(T)) - MassGlu2*(pow<3>(S) + 2*(S*S)*T + 8*S*(T*T) + 8*pow<3>(T))))/(S*S*pow<2>(MassGlu2 - T)*pow<2>(-MassGlu2 + S + T))),
              f*((27*(2*(MassGlu2*MassGlu2) + S*S + 2*S*T + 2*(T*T) - 2*MassGlu2*(S + 2*T))*(2*pow<4>(MassGlu2) - 8*pow<3>(MassGlu2)*T + MassGlu2*MassGlu2*(3*(S*S) + 4*S*T + 12*(T*T)) + T*(pow<3>(S) + 3*(S*S)*T + 4*S*(T*T) + 2*pow<3>(T)) - MassGlu2*(pow<3>(S) + 2*(S*S)*T + 8*S*(T*T) + 8*pow<3>(T))))/(S*S*pow<2>(MassGlu2 - T)*pow<2>(-MassGlu2 + S + T))),
              f*((27*(MassGlu2*MassGlu2 + 2*(S*S) + 2*S*T + T*T - 2*MassGlu2*(S + T))*(2*pow<4>(MassGlu2) - 8*pow<3>(MassGlu2)*T + MassGlu2*MassGlu2*(3*(S*S) + 4*S*T + 12*(T*T)) + T*(pow<3>(S) + 3*(S*S)*T + 4*S*(T*T) + 2*pow<3>(T)) - MassGlu2*(pow<3>(S) + 2*(S*S)*T + 8*S*(T*T) + 8*pow<3>(T))))/(S*S*pow<2>(MassGlu2 - T)*pow<2>(-MassGlu2 + S + T)))};
   }
   if (Dminus4SeriesCoeff == 1) {
      return {0., 0., 0.};
   }
   if (Dminus4SeriesCoeff == 2) {
      return {0., 0., 0.};
   }
   throw std::invalid_argument("matrixCorrelated_gg_glglbar: Dminus4SeriesCoeff must be 0, 1 or 2");
}

double MRSSM::matrixPolarisation_gg_glglbar(const double S, const double T, const int leg) const {
   const double MassGlu2 = pow<2>(MassGlu);
   if (leg == 0) {
      return (-4*S*(pow<3>(MassGlu2) - 2*(MassGlu2*MassGlu2)*T + MassGlu2*T*(S + T)))/(-2*pow<4>(MassGlu2) + 8*pow<3>(MassGlu2)*T - MassGlu2*MassGlu2*(3*(S*S) + 4*S*T + 12*(T*T)) - T*(pow<3>(S) + 3*(S*S)*T + 4*S*(T*T) + 2*pow<3>(T)) + MassGlu2*(pow<3>(S) + 2*(S*S)*T + 8*S*(T*T) + 8*pow<3>(T)));
   }
   if (leg == 1) {
      return (-4*S*(pow<3>(MassGlu2) - 2*(MassGlu2*MassGlu2)*T + MassGlu2*T*(S + T)))/(-2*pow<4>(MassGlu2) + 8*pow<3>(MassGlu2)*T - MassGlu2*MassGlu2*(3*(S*S) + 4*S*T + 12*(T*T)) - T*(pow<3>(S) + 3*(S*S)*T + 4*S*(T*T) + 2*pow<3>(T)) + MassGlu2*(pow<3>(S) + 2*(S*S)*T + 8*S*(T*T) + 8*pow<3>(T)));
   }
   throw std::invalid_argument("matrixPolarisation_gg_glglbar: not a gluon");
}
