#include "ecos_bridge.h"

#include <string>

using namespace Rcpp;


typedef SEXP (*ecos_csolve_t)(SEXP, SEXP, SEXP, SEXP,
              SEXP, SEXP, SEXP,
              SEXP, SEXP, SEXP,
              SEXP, SEXP, SEXP,
              SEXP, SEXP, SEXP);


inline ecos_csolve_t get_ecos_csolve_ptr() {
  static ecos_csolve_t fnptr = NULL;
  if (!fnptr) {
    fnptr = (ecos_csolve_t) R_FindSymbol("ecos_csolve", "ECOSolveR", NULL);
    if (!fnptr) {
      Rcpp::stop("Cannot find ECOSolveR::ecos_csolve");
    }
  }
  return fnptr;
}

inline SEXP call_ecos_csolve(SEXP sMNP, SEXP sl, SEXP sq, SEXP se,
                             SEXP sGpr, SEXP sGjc, SEXP sGir,
                             SEXP sApr, SEXP sAjc, SEXP sAir,
                             SEXP sc, SEXP sh, SEXP sb,
                             SEXP sbool_vars, SEXP sint_vars, SEXP control) {

  ecos_csolve_t fp = get_ecos_csolve_ptr();

  return fp(sMNP, sl, sq, se,
            sGpr, sGjc, sGir,
            sApr, sAjc, sAir,
            sc, sh, sb,
            sbool_vars, sint_vars, control);
}

inline Rcpp::S4 make_dgC_from_arma(const arma::sp_mat& A) {
  IntegerVector p(A.n_cols + 1);
  IntegerVector i(A.n_nonzero);
  NumericVector x(A.n_nonzero);

  // Preserve zero-based CSC indexing for dgCMatrix.
  arma::uword idx = 0;
  for (arma::uword col = 0; col < A.n_cols; ++col) {
    p[col] = idx;
    for (arma::sp_mat::const_col_iterator it = A.begin_col(col);
         it != A.end_col(col); ++it) {
      i[idx] = it.row();      // row index 0-based
      x[idx] = (*it);         // value
      idx++;
    }
  }
  p[A.n_cols] = idx; // end pointer

  Environment Matrix("package:Matrix");
  S4 dgC("dgCMatrix");

  dgC.slot("i") = i;
  dgC.slot("p") = p;
  dgC.slot("x") = x;
  dgC.slot("Dim") = IntegerVector::create(A.n_rows, A.n_cols);
  dgC.slot("Dimnames") = List::create(R_NilValue, R_NilValue);
  dgC.slot("factors") = R_NilValue;

  return dgC;
}

EcosStaticProblem EcosStaticProblem::prepare(const arma::mat& grad_mat, SEXP ecos_control) {
    EcosStaticProblem prob;

    prob.control = ecos_control;
    prob.r  = grad_mat.n_rows; // r
    prob.p  = grad_mat.n_cols; // p
    prob.nC = 2 * prob.r;
    prob.mG = 3 * prob.r + 2 * prob.p;
    prob.mA = 0;

    int nnz_u_cols = (2 + 2*prob.p); // per u_j col
    int nnz_t_cols = 3;              // per t_j col
    int nnz_total  = prob.r * nnz_u_cols + prob.r * nnz_t_cols; // r*(5+2p)

    prob.Gp = IntegerVector(prob.nC + 1);
    prob.Gi = IntegerVector(nnz_total);
    prob.Gx = NumericVector(nnz_total);

    // Assemble the inequality blocks in CSC order.
    int offset = 0;
    for (int j = 0; j < prob.r; ++j) {
      prob.Gp[j] = offset;

      // block1: row j, +1
      prob.Gi[offset]   = j;
      prob.Gx[offset++] = 1.0;

      // block2: row r+j, -1
      prob.Gi[offset]   = prob.r + j;
      prob.Gx[offset++] = -1.0;

      // block4: rows 3r+i, coeff grad_mat(j,i)
      for (int i = 0; i < prob.p; ++i) {
        prob.Gi[offset]   = 3*prob.r + i;
        prob.Gx[offset++] = grad_mat(j, i);
      }

      // block5: rows 3r+p+i, coeff -grad_mat(j,i)
      for (int i = 0; i < prob.p; ++i) {
        prob.Gi[offset]   = 3*prob.r + prob.p + i;
        prob.Gx[offset++] = -grad_mat(j, i);
      }

      // The nonnegativity block involves t only.
    }

    // t-part columns
    for (int j = 0; j < prob.r; ++j) {
      int col = prob.r + j;
      prob.Gp[col] = offset;

      // block1: row j,      -1
      prob.Gi[offset]   = j;
      prob.Gx[offset++] = -1.0;

      // block2: row r+j,    -1
      prob.Gi[offset]   = prob.r + j;
      prob.Gx[offset++] = -1.0;

      // block3: row 2r+j,   -1
      prob.Gi[offset]   = 2*prob.r + j;
      prob.Gx[offset++] = -1.0;
    }

    prob.Gp[prob.nC] = offset;

    // ECOS requires CSC column pointers even with no equality constraints.
    prob.Ax = NumericVector(0);
    prob.Ai = IntegerVector(0);
    prob.Ap = IntegerVector(prob.nC + 1);
    std::fill(prob.Ap.begin(), prob.Ap.end(), 0);

    // ---- objective c = [0_r ; 1_r]
    prob.c_vec = NumericVector(prob.nC);
    for (int j = 0; j < prob.r; ++j) {
      prob.c_vec[j]             = 0.0;
      prob.c_vec[prob.r + j]    = 1.0;
    }

    prob.b_vec = NumericVector(0);

    prob.MNP   = IntegerVector::create(prob.mG, prob.nC, prob.mA);
    prob.l_vec = IntegerVector::create(prob.mG);
    prob.q_vec = IntegerVector(); // empty
    prob.e_val = IntegerVector::create(0);

    prob.bool_vars = IntegerVector();
    prob.int_vars  = IntegerVector();

    return prob;
  }

arma::vec EcosStaticProblem::solve_with_rhs(const arma::vec& xi_k, double zeta) const {
    arma::vec h_k(mG, arma::fill::zeros);
    for (int i = 0; i < p; ++i) {
      h_k[3*r + i]         = zeta + xi_k[i]; // block4 rhs
      h_k[3*r + p + i]     = zeta - xi_k[i]; // block5 rhs
    }
    NumericVector hh(h_k.begin(), h_k.end());


    SEXP ans = call_ecos_csolve(
      MNP,
      l_vec, q_vec, e_val,
      Gx, Gp, Gi,        // ECOS expects values, column pointers, then row indices.
      Ax, Ap, Ai,        // sApr,sAjc,sAir
      c_vec, hh, b_vec,
      bool_vars, int_vars,
      control
    );

    List ans_list = as<List>(ans);
    if (!ans_list.containsElementNamed("retcodes") ||
        !ans_list.containsElementNamed("x")) {
      Rcpp::stop("ECOS returned an incomplete direction-solver result.");
    }
    IntegerVector retcodes = ans_list["retcodes"];
    if (retcodes.size() < 1) {
      Rcpp::stop("ECOS returned no direction-solver status code.");
    }
    const int retcode = retcodes[0];
    if (retcode != 0 && retcode != 10) {
      std::string reason = "non-optimal status";
      if (retcode == 1 || retcode == 11) {
        reason = "primal infeasible";
      } else if (retcode == 2 || retcode == 12) {
        reason = "dual infeasible";
      } else if (retcode == -1) {
        reason = "maximum iterations reached";
      } else if (retcode == -2) {
        reason = "numerical failure";
      } else if (retcode == -3) {
        reason = "solution outside the cone";
      } else if (retcode == -4) {
        reason = "interrupted";
      } else if (retcode == -7) {
        reason = "fatal solver failure";
      }
      Rcpp::stop(
        "ECOS direction solve failed: " + reason +
        " (retcode " + std::to_string(retcode) + ")."
      );
    }
    NumericVector x_sol = ans_list["x"]; // full (u,t)
    if (x_sol.size() < nC) {
      Rcpp::stop("ECOS returned an incomplete direction vector.");
    }
    arma::vec u_hat(r);
    for (int j = 0; j < r; ++j) {
      u_hat[j] = x_sol[j];
    }
    if (!u_hat.is_finite()) {
      Rcpp::stop("ECOS returned a non-finite direction vector.");
    }
    return u_hat;
  }
