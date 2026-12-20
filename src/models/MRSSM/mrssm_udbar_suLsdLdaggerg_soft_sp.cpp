double MRSSM::matrixSoft_udbar_suLsdLdaggerg_sp(const double alphas, const double S, const double th, const double dS, const double mu) const {
   const double b = std::sqrt(1. - 4.*pow<2>(MassSq)/S);
   const double lndS = std::log(dS);
   const double cth = std::cos(th);
   const double MassGlu2 = pow<2>(MassGlu);
   const double mu2 = pow<2>(mu);
   const double res = (16*pow<2>(S)*(-pow<2>(b) + pow<2>(b)*cos(2*th))*(7*(1 + pow<2>(b))*log((1 + b)/(1 - b)) + 2*b*(-8 + 16*lndS + log(-(1/((-1 + pow<2>(b))*pow<2>(-1 + b*cth)))) + 4*log(1 + b*cth) - 8*log(mu2) + 8*log(S))))/(27.*b*pow<2>(pi)*pow<2>(4*MassGlu2 + S + pow<2>(b)*S - 2*b*cth*S));
   return pow<3>(alphas*pi)*res;
}