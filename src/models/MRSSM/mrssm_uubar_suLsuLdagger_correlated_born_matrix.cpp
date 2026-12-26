std::array<double, 3> MRSSM::matrixCorrelated_uubar_suLsuLdagger(const double alphas, const double S, const double T, const int Dminus4SeriesCoeff) const {
   const double MassGlu2 = pow<2>(MassGlu);
   const double MassSq2 = pow<2>(MassSq);
   const double f = pow<2>(alphas*pi);
   if (Dminus4SeriesCoeff == 0) {
      return {f*((-32*(6*(MassGlu2*MassGlu2) + 3*(S*S) + 2*MassGlu2*(S - 6*T) - 2*S*T + 6*(T*T))*(MassSq2*MassSq2 - 2*MassSq2*T + T*(S + T)))/(27.*(S*S)*pow<2>(MassGlu2 - T))),
              f*((16*(-6*(MassGlu2*MassGlu2) + 21*(S*S) - 2*MassGlu2*(S - 6*T) + 2*S*T - 6*(T*T))*(MassSq2*MassSq2 - 2*MassSq2*T + T*(S + T)))/(81.*(S*S)*pow<2>(MassGlu2 - T))),
              f*((16*(MassSq2*MassSq2 - 2*MassSq2*T + T*(S + T))*(42*(MassGlu2*MassGlu2) - 3*(S*S) + 2*S*T + 42*(T*T) - 2*MassGlu2*(S + 42*T)))/(81.*(S*S)*pow<2>(MassGlu2 - T)))};
   }
   if (Dminus4SeriesCoeff == 1) {
      return {0., 0., 0.};
   }
   if (Dminus4SeriesCoeff == 2) {
      return {0., 0., 0.};
   }
   throw std::invalid_argument("matrixCorrelated_uubar_suLsuLdagger: Dminus4SeriesCoeff must be 0, 1 or 2");
}
