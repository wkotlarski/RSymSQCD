double MRSSM::matrixSoft_uubar_sigmaOsigmaOg_finite(const double alphas, const double S, const double th, const double dS, const double mu) const {
   const double b = std::sqrt(1. - 4.*pow<2>(MasssigmaO)/S);
   const double lndS = std::log(dS);
   const double cth = std::cos(th);
   const double mu2 = pow<2>(mu);
   const double res = ((-pow<2>(b) + pow<2>(b)*cos(2*th))*(36*(1 + pow<2>(b))*polylogarithm::Li2((2*b)/(1 + b)) - 36*b*(polylogarithm::Li2((b*(1 + cth))/(-1 + b)) + polylogarithm::Li2((b - b*cth)/(-1 + b)) - polylogarithm::Li2((b*(1 + cth))/(-1 + b*cth)) - polylogarithm::Li2((b*(-1 + cth))/(1 + b*cth))) + 36*(2 + (1 + pow<2>(b))*lndS)*log(-1 + 2/(1 + b)) + 9*(1 + 2*b + pow<2>(b))*pow<2>(log(-1 + 2/(1 + b))) + 36*(1 + pow<2>(b))*atanh(b)*log(mu2/S) - 2*b*(8*lndS*(-9 + 4*lndS) + 9*(pow<2>(log((-1 + b)/(-1 + b*cth))) + pow<2>(log((1 - b)/(1 + b*cth))) + log(pow<2>(-1 + pow<2>(b)*pow<2>(cth))/pow<2>(-1 + pow<2>(b)))*log((pow<2>(dS)*S)/mu2)) + 4*log(mu2/S)*(9 - 2*log((pow<4>(dS)*S)/mu2)))))/(9.*b*pow<2>(pi));
   return pow<3>(alphas*pi)*res;
}