std::array<double, 3> Sgluons::matrixCorrelated_gg_OO(const double alphas, const double S, const double T, const int Dminus4SeriesCoeff) const {
   const double MassO2 = pow<2>(MassO);
   const double f = pow<2>(alphas*pi);
   if (Dminus4SeriesCoeff == 0) {
      return {f*((18*(MassO2*MassO2 + S*S + S*T + T*T - MassO2*(S + 2*T))*(pow<4>(MassO2) - 4*pow<3>(MassO2)*T - 4*MassO2*(T*T)*(S + T) + T*T*pow<2>(S + T) + MassO2*MassO2*(S*S + 2*S*T + 6*(T*T))))/(S*S*pow<2>(MassO2 - T)*pow<2>(-MassO2 + S + T))),
              f*((-27*(2*(MassO2*MassO2) + S*S + 2*S*T + 2*(T*T) - 2*MassO2*(S + 2*T))*(pow<4>(MassO2) - 4*pow<3>(MassO2)*T - 4*MassO2*(T*T)*(S + T) + T*T*pow<2>(S + T) + MassO2*MassO2*(S*S + 2*S*T + 6*(T*T))))/(2.*(S*S)*pow<2>(MassO2 - T)*pow<2>(-MassO2 + S + T))),
              f*((-27*(MassO2*MassO2 + 2*(S*S) + 2*S*T + T*T - 2*MassO2*(S + T))*(pow<4>(MassO2) - 4*pow<3>(MassO2)*T - 4*MassO2*(T*T)*(S + T) + T*T*pow<2>(S + T) + MassO2*MassO2*(S*S + 2*S*T + 6*(T*T))))/(2.*(S*S)*pow<2>(MassO2 - T)*pow<2>(-MassO2 + S + T)))};
   }
   if (Dminus4SeriesCoeff == 1) {
      return {0., 0., 0.};
   }
   if (Dminus4SeriesCoeff == 2) {
      return {0., 0., 0.};
   }
   throw std::invalid_argument("matrixCorrelated_gg_OO: Dminus4SeriesCoeff must be 0, 1 or 2");
}

double Sgluons::matrixPolarisation_gg_OO(const double S, const double T, const int leg) const {
   const double MassO2 = pow<2>(MassO);
   if (leg == 0) {
      return (2*S*(pow<3>(MassO2) - 2*(MassO2*MassO2)*T + MassO2*T*(S + T)))/(pow<4>(MassO2) - 4*pow<3>(MassO2)*T - 4*MassO2*(T*T)*(S + T) + T*T*pow<2>(S + T) + MassO2*MassO2*(S*S + 2*S*T + 6*(T*T)));
   }
   if (leg == 1) {
      return (2*S*(pow<3>(MassO2) - 2*(MassO2*MassO2)*T + MassO2*T*(S + T)))/(pow<4>(MassO2) - 4*pow<3>(MassO2)*T - 4*MassO2*(T*T)*(S + T) + T*T*pow<2>(S + T) + MassO2*MassO2*(S*S + 2*S*T + 6*(T*T)));
   }
   throw std::invalid_argument("matrixPolarisation_gg_OO: not a gluon");
}
