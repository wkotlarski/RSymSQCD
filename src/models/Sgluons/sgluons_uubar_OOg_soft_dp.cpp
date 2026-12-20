double Sgluons::matrixSoft_uubar_OOg_dp(const double alphas, const double S, const double th) const {
   const double b = std::sqrt(1. - 4.*pow<2>(MassO)/S);
   const double cth = std::cos(th);
   const double res = (64*(pow<2>(b) - pow<2>(b)*pow<2>(cth)))/(9.*pow<2>(pi));
   return pow<3>(alphas*pi)*res;
}