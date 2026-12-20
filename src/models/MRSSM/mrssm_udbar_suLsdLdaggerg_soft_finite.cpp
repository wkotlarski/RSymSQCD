double MRSSM::matrixSoft_udbar_suLsdLdaggerg_finite(const double alphas, const double S, const double th, const double dS, const double mu) const {
   const double b = std::sqrt(1. - 4.*pow<2>(MassSq)/S);
   const double lndS = std::log(dS);
   const double cth = std::cos(th);
   const double MassGlu2 = pow<2>(MassGlu);
   const double mu2 = pow<2>(mu);
   const double res = (8*pow<2>(S)*(-pow<2>(b) + pow<2>(b)*cos(2*th))*(28*(1 + pow<2>(b))*polylogarithm::Li2((2*b)/(1 + b)) + 8*b*(-2*polylogarithm::Li2((b*(1 + cth))/(-1 + b)) + polylogarithm::Li2((b - b*cth)/(-1 + b)) - polylogarithm::Li2((b*(1 + cth))/(-1 + b*cth)) + 2*polylogarithm::Li2((b*(-1 + cth))/(1 + b*cth))) + 8*b*lndS*(8 - 8*lndS + log(1 - pow<2>(b))) + 4*(8 + 7*(1 + pow<2>(b))*lndS)*log(-1 + 2/(1 + b)) + (7 + 2*b + 7*pow<2>(b))*pow<2>(log(-1 + 2/(1 + b))) + 4*(7*(1 + pow<2>(b))*atanh(b)*log(mu2/S) + b*(pow<2>(log((-1 + b)/(-1 + b*cth))) - 2*pow<2>(log((1 - b)/(1 + b*cth))) - log(mu2/S)*(log(1 - pow<2>(b)) + 4*log(mu2/(pow<4>(dS)*S))) + 8*log(S/mu2) + 2*(log(1 - b*cth) - 2*log(1 + b*cth))*log((pow<2>(dS)*S)/mu2)))))/(27.*b*pow<2>(pi)*pow<2>(4*MassGlu2 + S + pow<2>(b)*S - 2*b*cth*S));
   return pow<3>(alphas*pi)*res;
}