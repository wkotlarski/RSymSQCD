std::array<double, 3> MRSSM::matrixCorrelated_uu_suLsuR(const double alphas, const double S, const double T, const int Dminus4SeriesCoeff) const {
   const double MassGlu2 = pow<2>(MassGlu);
   const double MassSq2 = pow<2>(MassSq);
   const double f = pow<2>(alphas*pi);
   if (Dminus4SeriesCoeff == 0) {
      return {f*((-32*(2*(MassGlu2*MassGlu2) + 4*(MassSq2*MassSq2) + S*S + MassGlu2*(-4*MassSq2 + 2*S) + 2*S*T + 2*(T*T) - 4*MassSq2*(S + T))*(MassSq2*MassSq2 - 2*MassSq2*T + T*(S + T)))/(9.*pow<2>(MassGlu2 - T)*pow<2>(MassGlu2 - 2*MassSq2 + S + T))),
              f*((32*(2*(MassGlu2*MassGlu2) + 4*(MassSq2*MassSq2) + S*S + MassGlu2*(-4*MassSq2 + 2*S) + 2*S*T + 2*(T*T) - 4*MassSq2*(S + T))*(MassSq2*MassSq2 - 2*MassSq2*T + T*(S + T)))/(27.*pow<2>(MassGlu2 - T)*pow<2>(MassGlu2 - 2*MassSq2 + S + T))),
              f*((-16*(MassSq2*MassSq2 - 2*MassSq2*T + T*(S + T))*(-6*(MassGlu2*MassGlu2) + 4*(MassSq2*MassSq2) + S*S + 2*S*T - 6*(T*T) - 4*MassSq2*(S + T) + 2*MassGlu2*(-2*MassSq2 + S + 8*T)))/(27.*pow<2>(MassGlu2 - T)*pow<2>(MassGlu2 - 2*MassSq2 + S + T)))};
   }
   if (Dminus4SeriesCoeff == 1) {
      return {0., 0., 0.};
   }
   if (Dminus4SeriesCoeff == 2) {
      return {0., 0., 0.};
   }
   throw std::invalid_argument("matrixCorrelated_uu_suLsuR: Dminus4SeriesCoeff must be 0, 1 or 2");
}
