double MRSSM::matrixSoft_gg_glglbarg_dp(const double alphas, const double S, const double th) const {
   const double b = std::sqrt(1. - 4.*pow<2>(MassGlu)/S);
   const double cth = std::cos(th);
   const double res = (-54*(3 + pow<2>(b)*pow<2>(cth))*(-1 - 2*pow<2>(b) + 2*pow<4>(b) - 2*pow<2>(b)*(-1 + pow<2>(b))*pow<2>(cth) + pow<4>(b)*pow<4>(cth)))/(pow<2>(-1 + pow<2>(b)*pow<2>(cth))*pow<2>(pi));
   return pow<3>(alphas*pi)*res;
}