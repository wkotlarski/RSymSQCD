#ifndef RSYMSQCD_IR_METHOD_HPP
#define RSYMSQCD_IR_METHOD_HPP

/// treatment of the soft and collinear singularities
enum class IRMethod {
   Slicing, ///< phase-space slicing with two cutoffs
   Dipoles  ///< Catani-Seymour subtraction
};

#endif // RSYMSQCD_IR_METHOD_HPP
