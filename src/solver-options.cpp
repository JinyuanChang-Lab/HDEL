#include "config.h"

// Run the same schema and consistency checks before R evaluates user moments.
// [[Rcpp::export(rng = false)]]
void validate_solver_options_cpp(const Rcpp::List& options) {
  SolverOpts opt;
  fill_from_list(opt, options, true);
  finalize_solver_opts(opt);
}
