#ifndef ADAPTUTILS_main_utils_H
#define ADAPTUTILS_main_utils_H

#include <RcppArmadillo.h>
#define BOOST_DISABLE_ASSERTS

#include <LefkoUtils.h>
#include <boost/math/special_functions/gamma.hpp>
#include <boost/math/special_functions/beta.hpp>

using namespace Rcpp;
using namespace arma;
using namespace LefkoUtils;





// Index of functions
// 1. void Amat_alter Alter MPM A Matrices with Trait Axis Inputs, Standard Matrix Format
// 2. void UFmat_alter Alter MPM U and F Matrices with Trait Axis Inputs, Standard Matrix Format
// 3. void sp_Amat_alter Alter MPM A Matrices with Trait Axis Inputs, Sparse Matrix Format
// 4. void sp_UFmat_alter Alter MPM U and F Matrices with Trait Axis Inputs, Sparse Matrix Format
// 
// 5. arma::mat exp_grid_single  Create Expanded Matrix Giving Permutations with Replacement
// 6. void fastLm_sl  Fast Linear Regression, Slopes Only
// 7. arma::vec survival_col_sums  Sum Survival Transitions in Each Column of a Projection Matrix
// 8. RObject find_F_mat  Extract Fecundity Matrix from an MPM
// 9. void proj3dens_ad  Project Forward By One Time Step
// 10. void proj3dens_inv  Project Forward By One Time Step in Invasion Run
// 
// 11. void Lyapunov_df_maker  Create Data Frame to Hold Fitness Output from Function invade3()
// 12. DataFrame ta_reassess  Expand Trait Axis Table Given User Input
// 13. void pop_error2  Standardized Error Messages
// 14. List df_indices  Subset A Data Frame By Row Index
// 
// 15. double log_growth_rate  Estimate Long-term Exponential Growth Rate from Population Size Series
// 16. void Lyapunov_creator  Creates Final Table of Lyapunov Estimates
// 17. double elast_value  Calculate Trait Value of Invader in Elasticity Analysis
// 18. void optim_ta_setup  Create Trait Axis Reassessed for Trait Optimization
// 19. void density_prep  Format All Density-related Variables Based on Density Inputs
// 
// 20. Nullable<RObject> supplements_replacer  Create New Supplements List With Old Supplements Input and New Data Frame
// 21. void leslie_stageframe_updater  Update Leslie MPM Info for VRM Input with Stageframe
// 22. void batch_supplement_alterator  Adjust Supplement Data Frame for Batch Projection
// 
// 23. CharacterVector vrm_indcov_names  Find Names of Categorical Individual Covariate Levels
// 24. CharacterVector all_groups  Create Vector of All Stage Groups Starting From 0
// 25. bool vrm_uses_effects  Test Whether Any Coefficient Is Set for Given Main Effects
// 26. void annucov_warning  Warn If Annual Covariate Coefficients Are Used
// 27. IntegerVector poppatch_indices  Find Matrices of a Single Population and Patch
// 28. int step_index  Find Index of Cycled Input Value for a Time Step


namespace AdaptUtils {
  
  //' Alter MPM A Matrices with Trait Axis Inputs, Standard Matrix Format
  //' 
  //' This function alters A matrices in lefkoMat objects with information
  //' supplied in \code{adaptAxis} objects.
  //' 
  //' @name Amat_alter
  //' 
  //' @param Amat The A matrix to modify, in arma::mat format.
  //' @param stageexpansion The input trait_axis data frame, post processing by
  //' function \code{thenewpizzle}.
  //' 
  //' @return This function alters object \code{Amat} by reference, and so does
  //' not return any objects.
  //' 
  //' @keywords internal
  //' @noRd
  inline void Amat_alter (arma::mat& Amat, DataFrame& stageexpansion) {
    
    NumericVector tagiven_t = as<NumericVector>(stageexpansion["tagiven_t"]);
    NumericVector tagiven_f = as<NumericVector>(stageexpansion["tagiven_f"]);
    NumericVector taoffset_t = as<NumericVector>(stageexpansion["taoffset_t"]);
    NumericVector taoffset_f = as<NumericVector>(stageexpansion["taoffset_f"]);
    NumericVector tasurvmult = as<NumericVector>(stageexpansion["tasurvmult"]);
    NumericVector tafecmult = as<NumericVector>(stageexpansion["tafecmult"]);
    IntegerVector aliveequal = as<IntegerVector>(stageexpansion["aliveandequal"]);
    IntegerVector aliveequal_proxy = as<IntegerVector>(stageexpansion["aliveandequal_proxy"]);
    IntegerVector taeststage3 = as<IntegerVector>(stageexpansion["eststage3"]);
    IntegerVector taconvtype = as<IntegerVector>(stageexpansion["taconvtype"]);
    IntegerVector index321 = as<IntegerVector>(stageexpansion["index321"]);
    IntegerVector mpm_altered = as<IntegerVector>(stageexpansion["mpm_altered"]);
    int num_alterations = static_cast<int>(stageexpansion.nrows());
    
    for (int i = 0; i < num_alterations; i++) {
      if (mpm_altered(i) > 0) {
        if(aliveequal(i) > -1) {
          unsigned int properindex = static_cast<unsigned int>(aliveequal(i));
          
          if (!NumericVector::is_na(tagiven_t(i))) {
            if (tagiven_t(i) > -1.) {
              Amat(properindex) = tagiven_t(i);
            }
          }
          if (!NumericVector::is_na(tagiven_f(i))) {
            if (tagiven_f(i) > -1.) {
              Amat(properindex) = tagiven_f(i);
            }
          }
          
          if (!NumericVector::is_na(taoffset_t(i))) {
            if (taoffset_t(i) != 0.) {
              Amat(properindex) = Amat(properindex) + taoffset_t(i);
            }
          }
          if (!NumericVector::is_na(taoffset_f(i))) {
            if (taoffset_f(i) != 0.) {
              Amat(properindex) = Amat(properindex) + taoffset_f(i);
            }
          }
          
          if (!NumericVector::is_na(tasurvmult(i))) {
            if (tasurvmult(i) > -1.) {
              Amat(properindex) = Amat(properindex) * tasurvmult(i);
            }
          }
          if (!NumericVector::is_na(tafecmult(i))) {
            if (tafecmult(i) > -1.) {
              Amat(properindex) = Amat(properindex) * tafecmult(i);
            }
          }
          
          if (!IntegerVector::is_na(taeststage3(i)) && aliveequal_proxy(i) > -1) {
            unsigned int proxyindex = static_cast<unsigned int>(aliveequal_proxy(i));
            if (taeststage3(i) > 0) {
              Amat(properindex) = Amat(proxyindex);
            }
          }
        }
      }
    }
  }

  //' Alter MPM U and F Matrices with Trait Axis Inputs, Standard Matrix Format
  //' 
  //' This function alters U and F matrices in lefkoMat objects with information
  //' supplied in \code{adaptAxis} objects.
  //' 
  //' @name UFmat_alter
  //' 
  //' @param Amat The A matrix to modify, in arma::mat format.
  //' @param Umat The U matrix to modify, in arma::mat format.
  //' @param Fmat The F matrix to modify, in arma::mat format.
  //' @param stageexpansion The input trait_axis data frame, post processing by
  //' function \code{thenewpizzle}.
  //' 
  //' @return This function alters objects \code{Amat}, \code{Umat}, and
  //' \code{Fmat} by reference, and so does not return any objects.
  //' 
  //' @keywords internal
  //' @noRd
  inline void UFmat_alter (arma::mat& Amat, arma::mat& Umat, arma::mat& Fmat,
    DataFrame& stageexpansion) {
    
    NumericVector tagiven_t = as<NumericVector>(stageexpansion["tagiven_t"]);
    NumericVector tagiven_f = as<NumericVector>(stageexpansion["tagiven_f"]);
    NumericVector taoffset_t = as<NumericVector>(stageexpansion["taoffset_t"]);
    NumericVector taoffset_f = as<NumericVector>(stageexpansion["taoffset_f"]);
    NumericVector tasurvmult = as<NumericVector>(stageexpansion["tasurvmult"]);
    NumericVector tafecmult = as<NumericVector>(stageexpansion["tafecmult"]);
    IntegerVector aliveequal = as<IntegerVector>(stageexpansion["aliveandequal"]);
    IntegerVector aliveequal_proxy = as<IntegerVector>(stageexpansion["aliveandequal_proxy"]);
    IntegerVector taeststage3 = as<IntegerVector>(stageexpansion["eststage3"]);
    IntegerVector taconvtype = as<IntegerVector>(stageexpansion["taconvtype"]);
    IntegerVector index321 = as<IntegerVector>(stageexpansion["index321"]);
    IntegerVector mpm_altered = as<IntegerVector>(stageexpansion["mpm_altered"]);
    int num_alterations = static_cast<int>(stageexpansion.nrows());
    
    for (int i = 0; i < num_alterations; i++) {
      if (mpm_altered(i) > 0) {
        if(aliveequal(i) > -1) {
          unsigned int properindex = static_cast<unsigned int>(aliveequal(i));
          
          if (!NumericVector::is_na(tagiven_t(i))) {
            if (tagiven_t(i) > -1.) {
              Umat(properindex) = tagiven_t(i);
            }
          }
          if (!NumericVector::is_na(tagiven_f(i))) {
            if (tagiven_f(i) > -1.) {
              Fmat(properindex) = tagiven_f(i);
            }
          }
          
          if (!NumericVector::is_na(taoffset_t(i))) {
            if (taoffset_t(i) != 0.) {
              Umat(properindex) = Umat(properindex) + taoffset_t(i);
            }
          }
          if (!NumericVector::is_na(taoffset_f(i))) {
            if (taoffset_f(i) != 0.) {
              Fmat(properindex) = Fmat(properindex) + taoffset_f(i);
            }
          }
          
          if (!NumericVector::is_na(tasurvmult(i))) {
            if (tasurvmult(i) > -1.) {
              Umat(properindex) = Umat(properindex) * tasurvmult(i);
            }
          }
          if (!NumericVector::is_na(tafecmult(i))) {
            if (tafecmult(i) > -1.) {
              Fmat(properindex) = Fmat(properindex) * tafecmult(i);
            }
          }
          
          if (!IntegerVector::is_na(taeststage3(i)) && aliveequal_proxy(i) > -1) {
            unsigned int proxyindex = static_cast<unsigned int>(aliveequal_proxy(i));
            if (taeststage3(i) > 0) {
              if (taconvtype(i) == 1) {
                Umat(properindex) = Umat(proxyindex);
              } else {
                Fmat(properindex) = Fmat(proxyindex);
              }
            }
          }
        }
      }
    }
    arma::mat A_final = Umat + Fmat;
    Amat = A_final;
  }

  //' Alter MPM A Matrices with Trait Axis Inputs, Sparse Matrix Format
  //' 
  //' This function alters A matrices in lefkoMat objects with information
  //' supplied in \code{adaptAxis} objects.
  //' 
  //' @name sp_Amat_alter
  //' 
  //' @param Amat The A matrix to modify, in arma::sp_mat format.
  //' @param stageexpansion The input trait_axis data frame, post processing by
  //' function \code{thenewpizzle}.
  //' 
  //' @return This function alters object \code{Amat} by reference, and so does
  //' not return any objects.
  //' 
  //' @keywords internal
  //' @noRd
  inline void sp_Amat_alter (arma::sp_mat& Amat, DataFrame& stageexpansion) {
    
    NumericVector tagiven_t = as<NumericVector>(stageexpansion["tagiven_t"]);
    NumericVector tagiven_f = as<NumericVector>(stageexpansion["tagiven_f"]);
    NumericVector taoffset_t = as<NumericVector>(stageexpansion["taoffset_t"]);
    NumericVector taoffset_f = as<NumericVector>(stageexpansion["taoffset_f"]);
    NumericVector tasurvmult = as<NumericVector>(stageexpansion["tasurvmult"]);
    NumericVector tafecmult = as<NumericVector>(stageexpansion["tafecmult"]);
    IntegerVector aliveequal = as<IntegerVector>(stageexpansion["aliveandequal"]);
    IntegerVector aliveequal_proxy = as<IntegerVector>(stageexpansion["aliveandequal_proxy"]);
    IntegerVector taeststage3 = as<IntegerVector>(stageexpansion["eststage3"]);
    IntegerVector taconvtype = as<IntegerVector>(stageexpansion["taconvtype"]);
    IntegerVector index321 = as<IntegerVector>(stageexpansion["index321"]);
    IntegerVector mpm_altered = as<IntegerVector>(stageexpansion["mpm_altered"]);
    int num_alterations = static_cast<int>(stageexpansion.nrows());
    
    for (int i = 0; i < num_alterations; i++) {
      if (mpm_altered(i) > 0) {
        if(aliveequal(i) > -1) {
          unsigned int properindex = static_cast<unsigned int>(aliveequal(i));
          
          if (!NumericVector::is_na(tagiven_t(i))) {
            if (tagiven_t(i) > -1.) {
              Amat(properindex) = tagiven_t(i);
            }
          }
          if (!NumericVector::is_na(tagiven_f(i))) {
            if (tagiven_f(i) > -1.) {
              Amat(properindex) = tagiven_f(i);
            }
          }
          
          if (!NumericVector::is_na(taoffset_t(i))) {
            if (taoffset_t(i) != 0.) {
              Amat(properindex) = Amat(properindex) + taoffset_t(i);
            }
          }
          if (!NumericVector::is_na(taoffset_f(i))) {
            if (taoffset_f(i) != 0.) {
              Amat(properindex) = Amat(properindex) + taoffset_f(i);
            }
          }
          
          if (!NumericVector::is_na(tasurvmult(i))) {
            if (tasurvmult(i) > -1.) {
              Amat(properindex) = Amat(properindex) * tasurvmult(i);
            }
          }
          if (!NumericVector::is_na(tafecmult(i))) {
            if (tafecmult(i) > -1.) {
              Amat(properindex) = Amat(properindex) * tafecmult(i);
            }
          }
          
          if (!IntegerVector::is_na(taeststage3(i)) && aliveequal_proxy(i) > -1) {
            unsigned int proxyindex = static_cast<unsigned int>(aliveequal_proxy(i));
            if (taeststage3(i) > 0) {
              Amat(properindex) = Amat(proxyindex);
            }
          }
        }
      }
    }
  }
  
  //' Alter MPM U and F Matrices with Trait Axis Inputs, Sparse Matrix Format
  //' 
  //' This function alters U and F matrices in lefkoMat objects with information
  //' supplied in \code{adaptAxis} objects.
  //' 
  //' @name sp_UFmat_alter
  //' 
  //' @param Amat The A matrix to modify, in arma::sp_mat format.
  //' @param Umat The U matrix to modify, in arma::sp_mat format.
  //' @param Fmat The F matrix to modify, in arma::sp_mat format.
  //' @param stageexpansion The input trait_axis data frame, post processing by
  //' function \code{thenewpizzle}.
  //' 
  //' @return This function alters objects \code{Amat}, \code{Umat}, and
  //' \code{Fmat} by reference, and so does not return any objects.
  //' 
  //' @keywords internal
  //' @noRd
  inline void sp_UFmat_alter (arma::sp_mat& Amat, arma::sp_mat& Umat, arma::sp_mat& Fmat,
    DataFrame& stageexpansion) {
    
    NumericVector tagiven_t = as<NumericVector>(stageexpansion["tagiven_t"]);
    NumericVector tagiven_f = as<NumericVector>(stageexpansion["tagiven_f"]);
    NumericVector taoffset_t = as<NumericVector>(stageexpansion["taoffset_t"]);
    NumericVector taoffset_f = as<NumericVector>(stageexpansion["taoffset_f"]);
    NumericVector tasurvmult = as<NumericVector>(stageexpansion["tasurvmult"]);
    NumericVector tafecmult = as<NumericVector>(stageexpansion["tafecmult"]);
    IntegerVector aliveequal = as<IntegerVector>(stageexpansion["aliveandequal"]);
    IntegerVector aliveequal_proxy = as<IntegerVector>(stageexpansion["aliveandequal_proxy"]);
    IntegerVector taeststage3 = as<IntegerVector>(stageexpansion["eststage3"]);
    IntegerVector taconvtype = as<IntegerVector>(stageexpansion["taconvtype"]);
    IntegerVector index321 = as<IntegerVector>(stageexpansion["index321"]);
    IntegerVector mpm_altered = as<IntegerVector>(stageexpansion["mpm_altered"]);
    int num_alterations = static_cast<int>(stageexpansion.nrows());
    
    for (int i = 0; i < num_alterations; i++) {
      if (mpm_altered(i) > 0) {
        if(aliveequal(i) > -1) {
          unsigned int properindex = static_cast<unsigned int>(aliveequal(i));
          
          if (!NumericVector::is_na(tagiven_t(i))) {
            if (tagiven_t(i) > -1.) {
              Umat(properindex) = tagiven_t(i);
            }
          }
          if (!NumericVector::is_na(tagiven_f(i))) {
            if (tagiven_f(i) > -1.) {
              Fmat(properindex) = tagiven_f(i);
            }
          }
          
          if (!NumericVector::is_na(taoffset_t(i))) {
            if (taoffset_t(i) != 0.) {
              Umat(properindex) = Umat(properindex) + taoffset_t(i);
            }
          }
          if (!NumericVector::is_na(taoffset_f(i))) {
            if (taoffset_f(i) != 0.) {
              Fmat(properindex) = Fmat(properindex) + taoffset_f(i);
            }
          }
          
          if (!NumericVector::is_na(tasurvmult(i))) {
            if (tasurvmult(i) > -1.) {
              Umat(properindex) = Umat(properindex) * tasurvmult(i);
            }
          }
          if (!NumericVector::is_na(tafecmult(i))) {
            if (tafecmult(i) > -1.) {
              Fmat(properindex) = Fmat(properindex) * tafecmult(i);
            }
          }
          
          if (!IntegerVector::is_na(taeststage3(i)) && aliveequal_proxy(i) > -1) {
            unsigned int proxyindex = static_cast<unsigned int>(aliveequal_proxy(i));
            if (taeststage3(i) > 0) {
              if (taconvtype(i) == 1) {
                Umat(properindex) = Umat(proxyindex);
              } else {
                Fmat(properindex) = Fmat(proxyindex);
              }
            }
          }
        }
      }
    }
    Amat = Umat + Fmat;
  }
  
  //' Create Expanded Matrix Giving Permutations with Replacement
  //' 
  //' @name exp_grid_single
  //' 
  //' Function \code{exp_grid_single()} creates a matrix in which a series of
  //' indices populate the columns. A vector is created of sequential integer
  //' indices starting from 0 and going to the length given in the first
  //' argument. All permutations with replacement of the number of these indices
  //' given in the second argument are then created, laid out by row in the
  //' resulting matrix.
  //' 
  //' @param num_indices An integer giving the numer of indices. Results in an
  //' integer vector of indices, starting with 0.
  //' @param num_cols An integer giving the number of columns to prepagate the
  //' values in the vector generated.
  //' 
  //' @return An arma::mat matrix with \code{num_cols} columns and number of rows
  //' equal to \code{num_indices} to the power of \code{num_cols}.
  //' 
  //' @keywords internal
  //' @noRd
  inline arma::mat exp_grid_single (int num_indices, int num_cols) {
    IntegerVector int_limits (num_cols);
    IntegerVector int_minlimits (num_cols);
    double exp_permutes = pow(num_indices, num_cols);
    
    arma::mat exp_mat = arma::mat(static_cast<int>(exp_permutes), num_cols); // Rows = runs, Cols = variants
    
    int var_counter {0};
    int base_num {0};
    
    for (int i = 0; i < num_cols; i++) {
      int_minlimits(i) = static_cast<int>(pow(num_indices, (i)));
      int_limits(i) = static_cast<int>(pow(num_indices, (i+1)));
      
      for (int j = 0; j < static_cast<int>(exp_permutes); j++) {
        if (var_counter >= int_limits(i) || j == 0) var_counter = 0;
        base_num = floor(var_counter / int_minlimits(i));
        if (base_num >= int_limits(i)) {
          var_counter = 0;
          base_num = floor(var_counter / int_minlimits(i));
        }
        exp_mat(j, i) = base_num;
        var_counter++;
      }
    }
    return exp_mat;
  }

  //' Fast Linear Regression, Slopes Only
  //' 
  //' This function performs a simple linear / multiple regression quickly and
  //' accurately using RcppArmadillo. Based on code by Dirk Eddelbuettel,
  //' derived from 
  //' https://gallery.rcpp.org/articles/fast-linear-model-with-armadillo/
  //' 
  //' @name fastLm_sl
  //' 
  //' @param slopes A column vector to hold the slope coefficients.
  //' @param y A column vector holding the values of the response variable, in
  //' order.
  //' @param x A matrix holding the values of the independent variables, with the
  //' first column corresponding to the y-intercept.
  //' 
  //' @return A vector named holding the values of the slope coefficients in the
  //' order of the columns in the \code{x} matrix.
  //' 
  //' @keywords internal
  //' @noRd
  inline void fastLm_sl(arma::colvec& slopes, const arma::vec & y,
    const arma::mat & X) {
    
    arma::colvec coef = arma::solve(X, y);
    slopes = coef;
  }
  
  //' Sum Survival Transitions in Each Column of a Projection Matrix
  //' 
  //' @name survival_col_sums
  //' 
  //' @param A_mat The projection matrix used in the current time step, after any
  //' alteration due to trait values.
  //' @param F_mat The associated fecundity matrix, or \code{NULL} if not
  //' available. If not available, then fecundity is included in the sums.
  //' @param A_original The projection matrix prior to alteration.
  //' 
  //' @return A vector with the sum of positive survival transitions in each
  //' column. Wherever an element includes fecundity, the proportion due to
  //' fecundity in the original matrix is excluded.
  //' 
  //' @keywords internal
  //' @noRd
  inline arma::vec survival_col_sums(const arma::mat& A_mat,
    const RObject& F_mat, const RObject& A_original) {
    
    arma::vec sums(A_mat.n_cols, fill::zeros);
    arma::mat used_A;
    arma::mat used_F;
    bool F_used = is<NumericMatrix>(F_mat);
    if (F_used) {
      used_F = as<arma::mat>(F_mat);
      used_A = as<arma::mat>(A_original);
    }
    
    for (arma::uword j = 0; j < A_mat.n_cols; j++) {
      for (arma::uword i = 0; i < A_mat.n_rows; i++) {
        double element = A_mat(i, j);
        if (element <= 0.0) continue;
        if (F_used && used_F(i, j) > 0.0 && used_A(i, j) > 0.0) {
          element *= (1.0 - used_F(i, j) / used_A(i, j));
        }
        sums(j) += element;
      }
    }
    return sums;
  }
  
  inline arma::vec survival_col_sums(const arma::sp_mat& A_mat,
    const RObject& F_mat, const RObject& A_original) {
    
    arma::vec sums(A_mat.n_cols, fill::zeros);
    for (arma::sp_mat::const_iterator it = A_mat.begin(); it != A_mat.end(); ++it) {
      if (*it > 0.0) sums(it.col()) += *it;
    }
    
    if (is<S4>(F_mat) || is<NumericMatrix>(F_mat)) {
      // Dense input matrices may be projected in sparse format
      const arma::sp_mat used_F = is<S4>(F_mat) ? as<arma::sp_mat>(F_mat) :
        arma::sp_mat(as<arma::mat>(F_mat));
      const arma::sp_mat used_A = is<S4>(A_original) ? as<arma::sp_mat>(A_original) :
        arma::sp_mat(as<arma::mat>(A_original));
      for (arma::sp_mat::const_iterator it = used_F.begin(); it != used_F.end(); ++it) {
        double original = used_A.at(it.row(), it.col());
        double element = A_mat.at(it.row(), it.col());
        if (*it > 0.0 && original > 0.0 && element > 0.0) {
          sums(it.col()) -= element * (*it / original);
        }
      }
    }
    return sums;
  }
  
  //' Extract Fecundity Matrix from an MPM
  //' 
  //' @name find_F_mat
  //' 
  //' @param mpm A list that may include element \code{F}, which may be either a
  //' matrix or a list of matrices.
  //' @param index The index of the matrix, if element \code{F} is a list.
  //' 
  //' @return The fecundity matrix, or \code{NULL} if not available.
  //' 
  //' @keywords internal
  //' @noRd
  inline RObject find_F_mat(const List& mpm, const int index = 0) {
    
    if (!mpm.containsElementNamed("F")) return R_NilValue;
    
    RObject F_element = as<RObject>(mpm["F"]);
    if (is<List>(F_element)) {
      List F_list = as<List>(F_element);
      if (index >= static_cast<int>(F_list.length())) return R_NilValue;
      return as<RObject>(F_list(index));
    }
    return F_element;
  }
  
  //' Project Forward By One Time Step
  //' 
  //' This function projects the community forward by one time step.
  //' 
  //' @name proj3dens_ad
  //' 
  //' @param proj_vec The output projected vector.
  //' @param prophesized_mat The projection matrix modified for density
  //' dependence, in standard matrix format.
  //' @param prophesized_sp The projection matrix modified for density
  //' dependence, in sparse matrix format.
  //' @param start_vec The starting population vector for the projection.
  //' @param core_list A list of full projection matrices, corresponding to the 
  //' \code{A} list within a \code{lefkoMat} object.
  //' @param the_foreseen The C++ integer index of the appropriate A matrix.
  //' @param delay_N The total number of individuals across all populations, after
  //' accounting for equivalency of individuals in different populations. Should
  //' be a single double-precision floating point value.
  //' @param growthonly A logical value stating whether to output only a matrix
  //' showing the change in population size from one year to the next for use in
  //' stochastic population growth rate estimation (TRUE), or a larger matrix also
  //' containing the w and v projections for stochastic perturbation analysis,
  //' stage distribution estimation, and reproductive value estimation.
  //' @param integeronly A logical value indicating whether to round all projected
  //' numbers of individuals to the nearest integer.
  //' @param substoch An integer value indicating whether to force survival-
  //' transition matrices to be substochastic in density dependent simulations.
  //' Defaults to \code{0}, which does not force substochasticity. Alternatively,
  //' \code{1} forces all survival-transition elements to range from 0.0 to 1.0
  //' and fecundity to be non-negative, and \code{2} forces all column rows to
  //' total no more than 1.0.
  //' @param dens_input The original \code{lefkoDens} data frame supplied through
  //' the \code{\link{density_input}()} function.
  //' @param dens_index A list giving the indices of elements in object
  //' \code{dens_input}.
  //' @param sparse_auto A logical value indicating whether to determine whether
  //' to use sparse matrix encoding automatically.
  //' @param sparse A logical value indicating whether to use sparse matrix
  //' encoding if \code{sparse_auto = FALSE}.
  //' @param sparse_input A logical value indicating whether matrices in the input
  //' MPM are in sparse format (class \code{dgCMatrix}). If so, then all
  //' projection will be handled in sparse format. Defaults to \code{FALSE}.
  //' @param allow_warnings A logical value indicating whether the function should
  //' send warnings if estimated values fall outside of the realm of possibility.
  //' @param err_check A Boolean value indicating whether to store projection
  //' matrices themselves in memory.
  //' @param F_mat The fecundity matrix associated with the A matrix used. If
  //' provided, then fecundity is excluded when limiting survival under
  //' \code{substoch = 2}. Defaults to \code{NULL}.
  //' 
  //' @return A one-column matrix in which showing the number of individuals in
  //' each stage across time.
  //' 
  //' @section Notes:
  //' There is no option to standardize population vectors here, because density
  //' dependence requires the full population size to be tracked.
  //' 
  //' @keywords internal
  //' @noRd
  inline void proj3dens_ad(arma::vec& proj_vec, arma::mat& prophesized_mat,
    arma::sp_mat& prophesized_sp, const arma::vec& start_vec,
    const List& core_list, const double delay_N, const int the_foreseen,
    bool integeronly, int substoch, const Rcpp::DataFrame& dens_input,
    const Rcpp::List& dens_index, bool sparse_auto, bool sparse,
    bool sparse_input = false, bool allow_warnings = false,
    bool err_check = false, const RObject F_mat = R_NilValue) {
    
    int sparse_switch {0};
    int time_delay {1};
    double pop_size {0.};
    bool warn_trigger_neg = false;
    bool warn_trigger_1 = false;
    
    int nostages = static_cast<int>(start_vec.n_elem);
    arma::vec theseventhson;
    arma::mat theprophecy;
    arma::sp_mat theprophecy_sp;
    
    // Density dependence
    arma::uvec dyn_index321 = as<arma::uvec>(dens_index["index321"]);
    arma::uvec dyn_index_col = as<arma::uvec>(dens_index[1]);
    arma::uvec dyn_index_s3 = as<arma::uvec>(dens_index[0]);
    arma::uvec dyn_style = as<arma::uvec>(dens_input["style"]);
    arma::vec dyn_alpha = as<arma::vec>(dens_input["alpha"]);
    arma::vec dyn_beta = as<arma::vec>(dens_input["beta"]);
    arma::vec dyn_gamma = as<arma::vec>(dens_input["gamma"]);
    arma::uvec dyn_delay = as<arma::uvec>(dens_input["time_delay"]);
    arma::uvec dyn_type = as<arma::uvec>(dens_input["type"]);
    int n_dyn_elems = static_cast<int>(dyn_index321.n_elem);
    
    arma::vec popproj(nostages, fill::zeros); // Population vector
    theseventhson = start_vec;
    
    // Check if matrix is large and sparse
    if (sparse_auto && !sparse_input) {
      int test_elems = static_cast<int>(as<arma::mat>(core_list(0)).n_elem);
      arma::uvec nonzero_elems = find(as<arma::mat>(core_list(0)));
      int all_nonzeros = static_cast<int>(nonzero_elems.n_elem);
      double sparse_check = static_cast<double>(all_nonzeros) /
        static_cast<double>(test_elems);
      if (sparse_check <= 0.5 && theseventhson.n_elem > 50) {
        sparse_switch = 1;
      } else sparse_switch = 0;
    } else sparse_switch = sparse;
    
    double changing_element {0.0};
    
    // Column sums of survival transitions, used to limit survival if substoch = 2
    bool cap_survival = (substoch == 2 && any(dyn_type == 1));
    arma::vec surv_sums;
    
    bool additive_limit_enforced {false};
    
    if (sparse_switch == 0 && !sparse_input) {
      // Dense matrix projection
      theprophecy = as<arma::mat>(core_list[(the_foreseen)]);
      
      if (cap_survival) {
        surv_sums = survival_col_sums(theprophecy, F_mat, as<RObject>(core_list[the_foreseen]));
      }
      
      for (int j = 0; j < n_dyn_elems; j++) { // Density dependence
        time_delay = dyn_delay(j);
        if (time_delay > 0) time_delay = time_delay - 1;
        
        pop_size = delay_N;
        
        if (dyn_style(j) == 1) { // Ricker
          changing_element = theprophecy(dyn_index321(j)) * 
            dyn_alpha(j) * exp((-1*dyn_beta(j)) * pop_size); // Fi*ALPHA*exp(-BETA*n)
          
        } else if (dyn_style(j) == 2) { // Beverton-Holt
          changing_element = theprophecy(dyn_index321(j)) * 
            dyn_alpha(j) / (1 + dyn_beta(j) * pop_size); // Fi*ALPHA/(1+BETA*n)
          
        } else if (dyn_style(j) == 3) { // Usher function
          changing_element = theprophecy(dyn_index321(j)) * 
            (1 / (1 + exp(dyn_alpha(j) * pop_size + dyn_beta(j)))); // Fi*(1 / (1 + exp(alpha*N+b)))
          
        } else if (dyn_style(j) == 4) { // Logistic function
          double used_popsize = pop_size;
          if (dyn_beta(j) > 0.0 && pop_size > dyn_alpha(j)) {
            used_popsize = dyn_alpha(j);
          }
          changing_element = theprophecy(dyn_index321(j)) * 
            (1 - used_popsize / dyn_alpha(j)); // Fi*(1 - ALPHA/n)
        } else if (dyn_style(j) == 5) { // Additive limit function
          additive_limit_enforced = true;
          
          changing_element = theprophecy(dyn_index321(j));
        } else if (dyn_style(j) == 6) {
          additive_limit_enforced = true;
          
          changing_element = theprophecy(dyn_index321(j));
        }
        
        if (substoch == 1 && dyn_type(j) == 1) {
          if (changing_element > 1.0) {
            changing_element = 1.0;
          } else if (changing_element < 0.0) {
            changing_element = 0.0;
          }
        } else if (substoch == 2 && dyn_type(j) == 1) {
          double other_survival = surv_sums(dyn_index_col(j)) - theprophecy(dyn_index321(j));
          if (other_survival < 0.0) other_survival = 0.0;
          double barnyard_antics = other_survival + changing_element;
          
          if (barnyard_antics > 1.0 && changing_element > 0.0) {
            double proposed_element = changing_element - (barnyard_antics - 1.0);
            
            if (proposed_element >= 0.0) {
              changing_element = proposed_element;
            } else {
              changing_element = 0.0;
            }
          } else if (changing_element < 0.0) {
            changing_element = 0.0;
          }
          surv_sums(dyn_index_col(j)) = other_survival + changing_element;
        } else if (substoch > 0 && dyn_type(j) == 2) {
          if (changing_element < 0.0) {
            changing_element = 0.0;
          }
        }
        theprophecy(dyn_index321(j)) = changing_element;
        
        if (allow_warnings) {
          if (dyn_type(j) == 1 && theprophecy(dyn_index321(j)) > 1.0 && !warn_trigger_1) {
            warn_trigger_1 = true;
            Rf_warningcall(R_NilValue,
              "Some probabilities with value > 1.0 produced during density adjustment.");
            
          } else if (theprophecy(dyn_index321(j)) < 0.0 && !warn_trigger_neg) {
            warn_trigger_neg = true;
            Rf_warningcall(R_NilValue,
              "Some matrix elements with value < 0.0 produced during density adjustment.");
          }
        }
      }
      
      theseventhson = theprophecy * theseventhson;
      if (integeronly) {
        theseventhson = floor(theseventhson);
      }
      
      // Adjust pop size for additive limit
      if (additive_limit_enforced) {
        for (int j = 0; j < n_dyn_elems; j++) { // Density dependence
          double current_alpha = dyn_alpha(j);
          double current_beta = dyn_beta(j);
          double current_gamma = dyn_gamma(j);
          double Nsum = sum(theseventhson);
          double K_limit = current_alpha;
          unsigned int current_stage = dyn_index_s3(j);
          double current_stage_inds = theseventhson(current_stage);
          double NK_diff = Nsum - current_stage_inds;
          double max_limit = K_limit - NK_diff;
          
          if (dyn_style(j) == 5) { // Additive limit function
            pop_size = delay_N;
            
            double proposed_s3_total = current_beta * (current_alpha - pop_size);
            
            if (proposed_s3_total < current_gamma) {
              proposed_s3_total = current_gamma;
            } else if (proposed_s3_total > max_limit && max_limit > current_gamma) {
              proposed_s3_total = max_limit;
            }
            theseventhson(current_stage) = proposed_s3_total;
            
          } else if (dyn_style(j) == 6) {
            double proposed_s3_total = current_stage_inds;
            if (proposed_s3_total < current_gamma) {
              proposed_s3_total = current_gamma;
            } else if (proposed_s3_total > max_limit && current_alpha > current_beta) {
              proposed_s3_total = max_limit;
            }
            theseventhson(current_stage) = proposed_s3_total;
          }
        }
      }
      
      if (err_check) prophesized_mat = theprophecy;
      proj_vec = theseventhson;
      
    } else {
      // Sparse matrix projection
      arma::sp_mat sparse_seventhson = arma::sp_mat(theseventhson);
      int matlist_length = static_cast<int>(core_list.size());
      Rcpp::List sparse_list(matlist_length);
      
      if (!sparse_input) {
        arma::mat first_mat = core_list(0);
        arma::sp_mat new_sparse = arma::sp_mat(first_mat);
        sparse_list(0) = new_sparse;
        
        if(matlist_length > 1) {
          for (int i = 1; i < matlist_length; i++) {
            first_mat = as<arma::mat>(core_list(i));
            new_sparse = arma::sp_mat(first_mat);
            sparse_list(i) = new_sparse;
          }
        }
      } else sparse_list = core_list;
      
      arma::sp_mat sparse_prophecy;
      sparse_prophecy = as<arma::sp_mat>(sparse_list[the_foreseen]);
      
      if (cap_survival) {
        surv_sums = survival_col_sums(sparse_prophecy, F_mat, as<RObject>(core_list[the_foreseen]));
      }
      
      // Matrix elements are altered directly in compressed column format, because
      // repeated element access forces armadillo to rebuild the whole matrix
      sparse_prophecy.sync();
      const arma::uword sp_n_rows = sparse_prophecy.n_rows;
      const arma::uword* sp_col_ptrs = sparse_prophecy.col_ptrs;
      const arma::uword* sp_row_indices = sparse_prophecy.row_indices;
      double* sp_values = arma::access::rwp(sparse_prophecy.values);
      
      for (int j = 0; j < n_dyn_elems; j++) { // Density dependence
        const arma::uword elem_col = dyn_index321(j) / sp_n_rows;
        const arma::uword elem_row = dyn_index321(j) % sp_n_rows;
        const arma::uword* col_start = sp_row_indices + sp_col_ptrs[elem_col];
        const arma::uword* col_end = sp_row_indices + sp_col_ptrs[elem_col + 1];
        const arma::uword* found_elem = std::lower_bound(col_start, col_end, elem_row);
        
        const bool elem_exists = (found_elem != col_end && *found_elem == elem_row);
        const arma::uword elem_pos = found_elem - sp_row_indices;
        const double current_element = elem_exists ? sp_values[elem_pos] : 0.0;
        
        time_delay = dyn_delay(j);
        if (time_delay > 0) time_delay = time_delay - 1;
        
        pop_size = delay_N;
        
        if (dyn_style(j) == 1) { // Ricker
          changing_element = current_element * 
            dyn_alpha(j) * exp((-1*dyn_beta(j)) * pop_size); // Fi*ALPHA*exp(-BETA*n)
          
        } else if (dyn_style(j) == 2) { // Beverton-Holt
          changing_element = current_element * 
            dyn_alpha(j) / (1 + dyn_beta(j) * pop_size); // Fi*ALPHA/(1+BETA*n)
          
        } else if (dyn_style(j) == 3) { // Usher function
          changing_element = current_element * 
            (1 / (1 + exp(dyn_alpha(j) * pop_size + dyn_beta(j)))); // Fi*(1 / (1 + exp(alpha*N+b)))
          
        } else if (dyn_style(j) == 4) { // Logistic function
          double used_popsize = pop_size;
          if (dyn_beta(j) > 0.0 && pop_size > dyn_alpha(j)) {
            used_popsize = dyn_alpha(j);
          }
          changing_element = current_element * 
            (1 - used_popsize / dyn_alpha(j)); // Fi*(1 - ALPHA/n)
        } else if (dyn_style(j) == 5) { // Additive limit function
          additive_limit_enforced = true;
          
          changing_element = current_element; 
        } else if (dyn_style(j) == 6) {
          additive_limit_enforced = true;
          
          changing_element = current_element; 
        }
        
        if (substoch == 1 && dyn_type(j) == 1) {
          if (changing_element > 1.0) {
            changing_element = 1.0;
          } else if (changing_element < 0.0) {
            changing_element = 0.0;
          }
        } else if (substoch == 2 && dyn_type(j) == 1) {
          double other_survival = surv_sums(dyn_index_col(j)) - current_element;
          if (other_survival < 0.0) other_survival = 0.0;
          double barnyard_antics = other_survival + changing_element;
          
          if (barnyard_antics > 1.0 && changing_element > 0.0) {
            double proposed_element = changing_element - (barnyard_antics - 1.0);
            
            if (proposed_element >= 0.0) {
              changing_element = proposed_element;
            } else {
              changing_element = 0.0;
            }
          } else if (changing_element < 0.0) {
            changing_element = 0.0;
          }
          surv_sums(dyn_index_col(j)) = other_survival + changing_element;
        } else if (substoch > 0 && dyn_type(j) == 2) {
          if (changing_element < 0.0) {
            changing_element = 0.0;
          }
        }
        if (elem_exists) sp_values[elem_pos] = changing_element;
        
        if (allow_warnings) {
          if (dyn_type(j) == 1 && changing_element > 1.0 && !warn_trigger_1) {
            warn_trigger_1 = true;
            Rf_warningcall(R_NilValue,
              "Some probabilities with value > 1.0 produced during density adjustment.");
              
          } else if (changing_element < 0.0 && !warn_trigger_neg) {
            warn_trigger_neg = true;
            Rf_warningcall(R_NilValue,
              "Some matrix elements with value < 0.0 produced during density adjustment.");
          }
        }
      }
      
      sparse_seventhson = sparse_prophecy * sparse_seventhson;
      if (integeronly) {
        sparse_seventhson = floor(sparse_seventhson);
      }
      
      // Adjust pop size for additive limit
      if (additive_limit_enforced) {
        for (int j = 0; j < n_dyn_elems; j++) { // Density dependence
          double current_alpha = dyn_alpha(j);
          double current_beta = dyn_beta(j);
          double current_gamma = dyn_gamma(j);
          double Nsum = accu(sparse_seventhson);
          double K_limit = current_alpha;
          unsigned int current_stage = dyn_index_s3(j);
          double current_stage_inds = sparse_seventhson(current_stage);
          double NK_diff = Nsum - current_stage_inds;
          double max_limit = K_limit - NK_diff;
          
          if (dyn_style(j) == 5) { // Additive limit function
            pop_size = delay_N;
            
            double proposed_s3_total = current_beta * (current_alpha - pop_size);
            
            if (proposed_s3_total < current_gamma) {
              proposed_s3_total = current_gamma;
            } else if (proposed_s3_total > max_limit && max_limit > current_gamma) {
              proposed_s3_total = max_limit;
            }
            sparse_seventhson(current_stage) = proposed_s3_total;
            
          } else if (dyn_style(j) == 6) {
            double proposed_s3_total = current_stage_inds;
            if (proposed_s3_total < current_gamma) {
              proposed_s3_total = current_gamma;
            } else if (proposed_s3_total > max_limit && current_alpha > current_beta) {
              proposed_s3_total = max_limit;
            }
            sparse_seventhson(current_stage) = proposed_s3_total;
          }
        }
      }
      if (err_check) prophesized_sp = sparse_prophecy;
      popproj = arma::vec(arma::mat(sparse_seventhson));
      proj_vec = popproj;
    }
  }
  
  //' Project Forward By One Time Step in Invasion Run
  //' 
  //' This function projects the community forward by one time step.
  //' 
  //' @name proj3dens_inv
  //' 
  //' @param proj_vec The output projected vector.
  //' @param prophesized_mat The projection matrix modified for density
  //' dependence, in standard matrix format.
  //' @param prophesized_sp The projection matrix modified for density
  //' dependence, in sparse matrix format.
  //' @param start_vec The starting population vector for the projection.
  //' @param core_list A list of full projection matrices, corresponding to the 
  //' \code{A} list within a \code{lefkoMat} object.
  //' @param the_foreseen The C++ integer index of the appropriate A matrix.
  //' @param delay_N The total number of individuals across all populations, after
  //' accounting for equivalency of individuals in different populations. Should
  //' be a single double-precision floating point value.
  //' @param growthonly A logical value stating whether to output only a matrix
  //' showing the change in population size from one year to the next for use in
  //' stochastic population growth rate estimation (TRUE), or a larger matrix also
  //' containing the w and v projections for stochastic perturbation analysis,
  //' stage distribution estimation, and reproductive value estimation.
  //' @param integeronly A logical value indicating whether to round all projected
  //' numbers of individuals to the nearest integer.
  //' @param substoch An integer value indicating whether to force survival-
  //' transition matrices to be substochastic in density dependent simulations.
  //' Defaults to \code{0}, which does not force substochasticity. Alternatively,
  //' \code{1} forces all survival-transition elements to range from 0.0 to 1.0
  //' and fecundity to be non-negative, and \code{2} forces all column rows to
  //' total no more than 1.0.
  //' @param dens_input The original \code{lefkoDens} data frame supplied through
  //' the \code{\link{density_input}()} function.
  //' @param dens_index A list giving the indices of elements in object
  //' \code{dens_input}.
  //' @param sparse_auto A logical value indicating whether to determine whether
  //' to use sparse matrix encoding automatically.
  //' @param sparse A logical value indicating whether to use sparse matrix
  //' encoding if \code{sparse_auto = FALSE}.
  //' @param sparse_input A logical value indicating whether matrices in the input
  //' MPM are in sparse format (class \code{dgCMatrix}). If so, then all
  //' projection will be handled in sparse format. Defaults to \code{FALSE}.
  //' @param allow_warnings A logical value indicating whether the function should
  //' send warnings if estimated values fall outside of the realm of possibility.
  //' @param err_check A Boolean value indicating whether to store projection
  //' matrices themselves in memory.
  //' @param F_mat The fecundity matrix associated with the A matrix used. If
  //' provided, then fecundity is excluded when limiting survival under
  //' \code{substoch = 2}. Defaults to \code{NULL}.
  //' 
  //' @return A one-column matrix in which showing the number of individuals in
  //' each stage across time.
  //' 
  //' @section Notes:
  //' There is no option to standardize population vectors here, because density
  //' dependence requires the full population size to be tracked.
  //' 
  //' @keywords internal
  //' @noRd
  inline void proj3dens_inv(arma::vec& proj_vec, arma::mat& prophesized_mat,
    arma::sp_mat& prophesized_sp, const arma::vec& start_vec,
    DataFrame& sge_current, const List& core_list, const double delay_N,
    const int the_foreseen, bool integeronly, int substoch,
    const Rcpp::DataFrame& dens_input, const Rcpp::List& dens_index,
    bool sparse_auto, bool sparse, bool sparse_input = false,
    bool allow_warnings = false, bool err_check = false,
    const RObject F_mat = R_NilValue) {
    
    int sparse_switch {0};
    int time_delay {1};
    double pop_size {0};
    bool warn_trigger_neg = false;
    bool warn_trigger_1 = false;
    
    int nostages = static_cast<int>(start_vec.n_elem);
    arma::vec theseventhson;
    arma::mat theprophecy;
    arma::sp_mat theprophecy_sp;
    
    // Density dependence
    arma::uvec dyn_index321 = as<arma::uvec>(dens_index["index321"]);
    arma::uvec dyn_index_col = as<arma::uvec>(dens_index[1]);
    arma::uvec dyn_index_s3 = as<arma::uvec>(dens_index[0]);
    arma::uvec dyn_style = as<arma::uvec>(dens_input["style"]);
    arma::vec dyn_alpha = as<arma::vec>(dens_input["alpha"]);
    arma::vec dyn_beta = as<arma::vec>(dens_input["beta"]);
    arma::vec dyn_gamma = as<arma::vec>(dens_input["gamma"]);
    arma::uvec dyn_delay = as<arma::uvec>(dens_input["time_delay"]);
    arma::uvec dyn_type = as<arma::uvec>(dens_input["type"]);
    int n_dyn_elems = static_cast<int>(dyn_index321.n_elem);
    
    arma::vec popproj(nostages, fill::zeros); // Population vector
    theseventhson = start_vec;
    
    // Check if matrix is large and sparse
    if (sparse_auto && !sparse_input) {
      int test_elems = static_cast<int>(as<arma::mat>(core_list(0)).n_elem);
      arma::uvec nonzero_elems = find(as<arma::mat>(core_list(0)));
      int all_nonzeros = static_cast<int>(nonzero_elems.n_elem);
      double sparse_check = static_cast<double>(all_nonzeros) /
        static_cast<double>(test_elems);
      if (sparse_check <= 0.5 && theseventhson.n_elem > 50) {
        sparse_switch = 1;
      } else sparse_switch = 0;
    } else sparse_switch = sparse;
    
    double changing_element {0.0};
    
    // Column sums of survival transitions, used to limit survival if substoch = 2
    bool cap_survival = (substoch == 2 && any(dyn_type == 1));
    arma::vec surv_sums;
    
    bool additive_limit_enforced {false};
    
    if (sparse_switch == 0 && !sparse_input) {
      // Dense matrix projection
      theprophecy = as<arma::mat>(core_list[(the_foreseen)]);
      Amat_alter(theprophecy, sge_current);
      
      if (cap_survival) {
        surv_sums = survival_col_sums(theprophecy, F_mat, as<RObject>(core_list[the_foreseen]));
      }
      
      for (int j = 0; j < n_dyn_elems; j++) { // Density dependence
        time_delay = dyn_delay(j);
        if (time_delay > 0) time_delay = time_delay - 1;
        
        pop_size = delay_N;
        
        if (dyn_style(j) == 1) { // Ricker
          changing_element = theprophecy(dyn_index321(j)) * 
            dyn_alpha(j) * exp((-1*dyn_beta(j)) * pop_size); // Fi*ALPHA*exp(-BETA*n)
          
        } else if (dyn_style(j) == 2) { // Beverton-Holt
          changing_element = theprophecy(dyn_index321(j)) * 
            dyn_alpha(j) / (1 + dyn_beta(j) * pop_size); // Fi*ALPHA/(1+BETA*n)
          
        } else if (dyn_style(j) == 3) { // Usher function
          changing_element = theprophecy(dyn_index321(j)) * 
            (1 / (1 + exp(dyn_alpha(j) * pop_size + dyn_beta(j)))); // Fi*(1 / (1 + exp(alpha*N+b)))
          
        } else if (dyn_style(j) == 4) { // Logistic function
          double used_popsize = pop_size;
          if (dyn_beta(j) > 0.0 && pop_size > dyn_alpha(j)) {
            used_popsize = dyn_alpha(j);
          }
          changing_element = theprophecy(dyn_index321(j)) * 
            (1 - used_popsize / dyn_alpha(j)); // Fi*(1 - ALPHA/n)
        } else if (dyn_style(j) == 5) { // Additive limit function
          additive_limit_enforced = true;
          
          changing_element = theprophecy(dyn_index321(j));
        } else if (dyn_style(j) == 6) {
          additive_limit_enforced = true;
          
          changing_element = theprophecy(dyn_index321(j));
        }
        
        if (substoch == 1 && dyn_type(j) == 1) {
          if (changing_element > 1.0) {
            changing_element = 1.0;
          } else if (changing_element < 0.0) {
            changing_element = 0.0;
          }
        } else if (substoch == 2 && dyn_type(j) == 1) {
          double other_survival = surv_sums(dyn_index_col(j)) - theprophecy(dyn_index321(j));
          if (other_survival < 0.0) other_survival = 0.0;
          double barnyard_antics = other_survival + changing_element;
          
          if (barnyard_antics > 1.0 && changing_element > 0.0) {
            double proposed_element = changing_element - (barnyard_antics - 1.0);
            
            if (proposed_element >= 0.0) {
              changing_element = proposed_element;
            } else {
              changing_element = 0.0;
            }
          } else if (changing_element < 0.0) {
            changing_element = 0.0;
          }
          surv_sums(dyn_index_col(j)) = other_survival + changing_element;
        } else if (substoch > 0 && dyn_type(j) == 2) {
          if (changing_element < 0.0) {
            changing_element = 0.0;
          }
        }
        theprophecy(dyn_index321(j)) = changing_element;
        
        if (allow_warnings) {
          if (dyn_type(j) == 1 && theprophecy(dyn_index321(j)) > 1.0 && !warn_trigger_1) {
            warn_trigger_1 = true;
            Rf_warningcall(R_NilValue,
              "Some probabilities with value > 1.0 produced during density adjustment.");
            
          } else if (theprophecy(dyn_index321(j)) < 0.0 && !warn_trigger_neg) {
            warn_trigger_neg = true;
            Rf_warningcall(R_NilValue,
              "Some matrix elements with value < 0.0 produced during density adjustment.");
          }
        }
      }
      
      // Adjust pop size for additive limit
      if (additive_limit_enforced) {
        for (int j = 0; j < n_dyn_elems; j++) {
          double current_alpha = dyn_alpha(j);
          double current_beta = dyn_beta(j);
          double current_gamma = dyn_gamma(j);
          double Nsum = sum(theseventhson);
          double K_limit = current_alpha;
          unsigned int current_stage = dyn_index_s3(j);
          double current_stage_inds = theseventhson(current_stage);
          double NK_diff = Nsum - current_stage_inds;
          double max_limit = K_limit - NK_diff;
          
          if (dyn_style(j) == 5) { // Additive limit function
            pop_size = delay_N;
            
            double proposed_s3_total = current_beta * (current_alpha - pop_size);
            
            if (proposed_s3_total < current_gamma) {
              proposed_s3_total = current_gamma;
            } else if (proposed_s3_total > max_limit && max_limit > current_gamma) {
              proposed_s3_total = max_limit;
            }
            theseventhson(current_stage) = proposed_s3_total;
          } else if (dyn_style(j) == 6) {
            double proposed_s3_total = current_stage_inds;
            if (proposed_s3_total < current_gamma) {
              proposed_s3_total = current_gamma;
            } else if (proposed_s3_total > max_limit && current_alpha > current_beta) {
              proposed_s3_total = max_limit;
            }
            theseventhson(current_stage) = proposed_s3_total;
          }
        }
      }
      theseventhson = theprophecy * theseventhson;
      if (integeronly) {
        theseventhson = floor(theseventhson);
      }
      
      if (err_check) prophesized_mat = theprophecy;
      proj_vec = theseventhson;
      
    } else {
      // Sparse matrix projection
      arma::sp_mat sparse_seventhson = arma::sp_mat(theseventhson);
      int matlist_length = static_cast<int>(core_list.size());
      Rcpp::List sparse_list(matlist_length);
      
      if (!sparse_input) {
        arma::mat first_mat = core_list(0);
        arma::sp_mat new_sparse = arma::sp_mat(first_mat);
        sparse_list(0) = new_sparse;
        
        if(matlist_length > 1) {
          for (int i = 1; i < matlist_length; i++) {
            first_mat = as<arma::mat>(core_list(i));
            new_sparse = arma::sp_mat(first_mat);
            sparse_list(i) = new_sparse;
          }
        }
      } else sparse_list = core_list;
      
      arma::sp_mat sparse_prophecy;
      sparse_prophecy = as<arma::sp_mat>(sparse_list[the_foreseen]);
      sp_Amat_alter(sparse_prophecy, sge_current);
      
      if (cap_survival) {
        surv_sums = survival_col_sums(sparse_prophecy, F_mat, as<RObject>(core_list[the_foreseen]));
      }
      
      // Matrix elements are altered directly in compressed column format, because
      // repeated element access forces armadillo to rebuild the whole matrix
      sparse_prophecy.sync();
      const arma::uword sp_n_rows = sparse_prophecy.n_rows;
      const arma::uword* sp_col_ptrs = sparse_prophecy.col_ptrs;
      const arma::uword* sp_row_indices = sparse_prophecy.row_indices;
      double* sp_values = arma::access::rwp(sparse_prophecy.values);
      
      for (int j = 0; j < n_dyn_elems; j++) { // Density dependence
        const arma::uword elem_col = dyn_index321(j) / sp_n_rows;
        const arma::uword elem_row = dyn_index321(j) % sp_n_rows;
        const arma::uword* col_start = sp_row_indices + sp_col_ptrs[elem_col];
        const arma::uword* col_end = sp_row_indices + sp_col_ptrs[elem_col + 1];
        const arma::uword* found_elem = std::lower_bound(col_start, col_end, elem_row);
        
        const bool elem_exists = (found_elem != col_end && *found_elem == elem_row);
        const arma::uword elem_pos = found_elem - sp_row_indices;
        const double current_element = elem_exists ? sp_values[elem_pos] : 0.0;
        
        time_delay = dyn_delay(j);
        if (time_delay > 0) time_delay = time_delay - 1;
        
        pop_size = delay_N;
        
        if (dyn_style(j) == 1) { // Ricker
          changing_element = current_element * 
            dyn_alpha(j) * exp((-1*dyn_beta(j)) * pop_size); // Fi*ALPHA*exp(-BETA*n)
          
        } else if (dyn_style(j) == 2) { // Beverton-Holt
          changing_element = current_element * 
            dyn_alpha(j) / (1 + dyn_beta(j) * pop_size); // Fi*ALPHA/(1+BETA*n)
          
        } else if (dyn_style(j) == 3) { // Usher function
          changing_element = current_element * 
            (1 / (1 + exp(dyn_alpha(j) * pop_size + dyn_beta(j)))); // Fi*(1 / (1 + exp(alpha*N+b)))
          
        } else if (dyn_style(j) == 4) { // Logistic function
          double used_popsize = pop_size;
          if (dyn_beta(j) > 0.0 && pop_size > dyn_alpha(j)) {
            used_popsize = dyn_alpha(j);
          }
          changing_element = current_element * 
            (1 - used_popsize / dyn_alpha(j)); // Fi*(1 - ALPHA/n)
        } else if (dyn_style(j) == 5) { // Additive limit function
          additive_limit_enforced = true;
          
          changing_element = current_element;
        } else if (dyn_style(j) == 6) {
          additive_limit_enforced = true;
          
          changing_element = current_element;
        }
        
        if (substoch == 1 && dyn_type(j) == 1) {
          if (changing_element > 1.0) {
            changing_element = 1.0;
          } else if (changing_element < 0.0) {
            changing_element = 0.0;
          }
        } else if (substoch == 2 && dyn_type(j) == 1) {
          double other_survival = surv_sums(dyn_index_col(j)) - current_element;
          if (other_survival < 0.0) other_survival = 0.0;
          double barnyard_antics = other_survival + changing_element;
          
          if (barnyard_antics > 1.0 && changing_element > 0.0) {
            double proposed_element = changing_element - (barnyard_antics - 1.0);
            
            if (proposed_element >= 0.0) {
              changing_element = proposed_element;
            } else {
              changing_element = 0.0;
            }
          } else if (changing_element < 0.0) {
            changing_element = 0.0;
          }
          surv_sums(dyn_index_col(j)) = other_survival + changing_element;
        } else if (substoch > 0 && dyn_type(j) == 2) {
          if (changing_element < 0.0) {
            changing_element = 0.0;
          }
        }
        if (elem_exists) sp_values[elem_pos] = changing_element;
        
        if (allow_warnings) {
          if (dyn_type(j) == 1 && changing_element > 1.0 && !warn_trigger_1) {
            warn_trigger_1 = true;
            Rf_warningcall(R_NilValue,
              "Some probabilities with value > 1.0 produced during density adjustment.");
              
          } else if (changing_element < 0.0 && !warn_trigger_neg) {
            warn_trigger_neg = true;
            Rf_warningcall(R_NilValue,
              "Some matrix elements with value < 0.0 produced during density adjustment.");
          }
        }
      }
      
      // Adjust pop size for additive limit
      if (additive_limit_enforced) {
        for (int j = 0; j < n_dyn_elems; j++) { // Density dependence
          double current_alpha = dyn_alpha(j);
          double current_beta = dyn_beta(j);
          double current_gamma = dyn_gamma(j);
          double Nsum = accu(sparse_seventhson);
          double K_limit = current_alpha;
          unsigned int current_stage = dyn_index_s3(j);
          double current_stage_inds = sparse_seventhson(current_stage);
          double NK_diff = Nsum - current_stage_inds;
          double max_limit = K_limit - NK_diff;
          
          if (dyn_style(j) == 5) { // Additive limit function
            pop_size = delay_N;
            
            double proposed_s3_total = current_beta * (current_alpha - pop_size);
            
            if (proposed_s3_total < current_gamma) {
              proposed_s3_total = current_gamma;
            } else if (proposed_s3_total > max_limit && max_limit > current_gamma) {
              proposed_s3_total = max_limit;
            }
            sparse_seventhson(current_stage) = proposed_s3_total;
            
          } else if (dyn_style(j) == 6) {
            double proposed_s3_total = current_stage_inds;
            if (proposed_s3_total < current_gamma) {
              proposed_s3_total = current_gamma;
            } else if (proposed_s3_total > max_limit && current_alpha > current_beta) {
              proposed_s3_total = max_limit;
            }
            sparse_seventhson(current_stage) = proposed_s3_total;
          }
        }
      }
      sparse_seventhson = sparse_prophecy * sparse_seventhson;
      if (integeronly) {
        sparse_seventhson = floor(sparse_seventhson);
      }
      
      if (err_check) prophesized_sp = sparse_prophecy;
      popproj = arma::vec(arma::mat(sparse_seventhson));
      proj_vec = popproj;
    }
  }
  
  //' Create Data Frame to Hold Fitness Output from Function invade3()
  //' 
  //' This function takes the main Lyapunov data, and performs a simple linear /
  //' multiple regression to estimate invasion fitness, quickly and accurately
  //' using RcppArmadillo. Based on code by Dirk Eddelbuettel, derived from
  //' https://gallery.rcpp.org/articles/fast-linear-model-with-armadillo/
  //' 
  //' @name Lyapunov_df_maker
  //' 
  //' @param Lyapunov An empty data frame to be modified.
  //' @param var_run_mat A matrix holding the index order of variants to run,
  //' with columns specifying variants and rows specifying combinations.
  //' @param var_per_run An integer specifying the number of variants to run in
  //' each simulation.
  //' @param axis_variants_unique An integer vector giving the exact integers
  //' that serve as names of variants.
  //' 
  //' @return A data frame with an initial row number vector, followed by
  //' \code{var_per_run} integer vectors specifying the variants run in each
  //' simulation, followed by \code{var_per_run} empty numeric vectors to hold
  //' estimated Lyapunov coefficients.
  //' 
  //' @keywords internal
  //' @noRd
  inline void Lyapunov_df_maker(DataFrame& Lyapunov, const arma::mat& var_run_mat,
    const int var_per_run, const IntegerVector& axis_variants_unique) {
    
    int var_length = static_cast<int>(var_run_mat.n_rows);
    IntegerVector Lyap_rows = seq(1, var_length);
    CharacterVector df_var_names ((2 * var_per_run) + 1);
    
    df_var_names(0) = "simulation_num";
    String var_name_base = "variant";
    String var_fit_base = "fitness_variant";
    
    List output ((2 * var_per_run) + 1);
    output(0) = Lyap_rows;
    
    for (int i = 0; i < var_per_run; i++) {
      String current_call = var_name_base;
      current_call += (i+1);
      df_var_names(1 + i) = current_call;
      
      String next_call = var_fit_base;
      next_call += (i+1);
      df_var_names(1 + var_per_run + i) = next_call;
    }
    
    for (int i = 0; i < var_per_run; i++) {
      IntegerVector Lyap_index_current (var_length);
      NumericVector Lyap_fitness_current (var_length);
      
      for (int j = 0; j < var_length; j++) {
        Lyap_index_current(j) = axis_variants_unique(var_run_mat(j, i));
      }
      
      output(1 + i) = Lyap_index_current;
      output(1 + var_per_run + i) = Lyap_fitness_current;
    }
    
    output.attr("names") = df_var_names;
    output.attr("row.names") = Rcpp::IntegerVector::create(NA_INTEGER, var_length);
    StringVector needed_class {"data.frame"};
    output.attr("class") = needed_class;
    
    Lyapunov = output;
  }
  
  //' Expand Trait Axis Table Given User Input
  //' 
  //' The function takes a supplemental table as input and produces an edited
  //' and expanded version for calculation.
  //' 
  //' @name ta_reassess
  //' 
  //' @param stageframe The stageframe used for assessment.
  //' @param trait_axis The input trait_axis data frame.
  //' @param first_age_int The first age in the MPM, if using Leslie MPMs.
  //' @param historical A Boolean value indicating whether the MPM should be
  //' historical (\code{TRUE}) or not (\code{FALSE}).
  //' @param functionbased A Boolean value indicating whether the MPM is
  //' function-based.
  //' @param pure_leslie A Boolean value indicating that the MPM is a Leslie
  //' MPM.
  //' 
  //' @return This function returns a new data frame that acts as the expanded
  //' supplemental table without shorthand codes. It uses only stage
  //' designations from the stageframe used.
  //' 
  //' @keywords internal
  //' @noRd
  inline Rcpp::DataFrame ta_reassess (DataFrame& stageframe,
    DataFrame& trait_axis, const int first_age_int, const bool historical,
    const bool functionbased, const bool pure_leslie) {
    
    IntegerVector variant_ta;
    StringVector stage3_ta;
    StringVector stage2_ta;
    StringVector stage1_ta;
    IntegerVector age3_ta;
    IntegerVector age2_ta;
    StringVector eststage3_ta;
    StringVector eststage2_ta;
    StringVector eststage1_ta;
    IntegerVector estage3_ta;
    IntegerVector estage2_ta;
    NumericVector givenrate_ta;
    NumericVector offset_ta;
    NumericVector multiplier_ta;
    IntegerVector convtype_ta;
    IntegerVector convtype_t12_ta;
    
    NumericVector surv_dev_ta;
    NumericVector obs_dev_ta;
    NumericVector size_dev_ta;
    NumericVector sizeb_dev_ta;
    NumericVector sizec_dev_ta;
    NumericVector repst_dev_ta;
    NumericVector fec_dev_ta;
    NumericVector jsurv_dev_ta;
    NumericVector jobs_dev_ta;
    NumericVector jsize_dev_ta;
    NumericVector jsizeb_dev_ta;
    NumericVector jsizec_dev_ta;
    NumericVector jrepst_dev_ta;
    NumericVector jmatst_dev_ta;
    NumericVector indcova_dev_ta;
    NumericVector indcovb_dev_ta;
    NumericVector indcovc_dev_ta;
    
    StringVector pop_ta;
    StringVector patch_ta;
    StringVector year2_ta;
    
    variant_ta = as<IntegerVector>(trait_axis["variant"]);
    stage3_ta = as<StringVector>(trait_axis["stage3"]);
    stage2_ta = as<StringVector>(trait_axis["stage2"]);
    stage1_ta = as<StringVector>(trait_axis["stage1"]);
    age3_ta = as<IntegerVector>(trait_axis["age3"]);
    age2_ta = as<IntegerVector>(trait_axis["age2"]);
    eststage3_ta = as<StringVector>(trait_axis["eststage3"]);
    eststage2_ta = as<StringVector>(trait_axis["eststage2"]);
    eststage1_ta = as<StringVector>(trait_axis["eststage1"]);
    estage3_ta = as<IntegerVector>(trait_axis["estage3"]);
    estage2_ta = as<IntegerVector>(trait_axis["estage2"]);
    givenrate_ta = as<NumericVector>(trait_axis["givenrate"]);
    offset_ta = as<NumericVector>(trait_axis["offset"]);
    multiplier_ta = as<NumericVector>(trait_axis["multiplier"]);
    convtype_ta = as<IntegerVector>(trait_axis["convtype"]);
    convtype_t12_ta = as<IntegerVector>(trait_axis["convtype_t12"]);
    
    surv_dev_ta = as<NumericVector>(trait_axis["surv_dev"]);
    obs_dev_ta = as<NumericVector>(trait_axis["obs_dev"]);
    size_dev_ta = as<NumericVector>(trait_axis["size_dev"]);
    sizeb_dev_ta = as<NumericVector>(trait_axis["sizeb_dev"]);
    sizec_dev_ta = as<NumericVector>(trait_axis["sizec_dev"]);
    repst_dev_ta = as<NumericVector>(trait_axis["repst_dev"]);
    fec_dev_ta = as<NumericVector>(trait_axis["fec_dev"]);
    jsurv_dev_ta = as<NumericVector>(trait_axis["jsurv_dev"]);
    jobs_dev_ta = as<NumericVector>(trait_axis["jobs_dev"]);
    jsize_dev_ta = as<NumericVector>(trait_axis["jsize_dev"]);
    jsizeb_dev_ta = as<NumericVector>(trait_axis["jsizeb_dev"]);
    jsizec_dev_ta = as<NumericVector>(trait_axis["jsizec_dev"]);
    jrepst_dev_ta = as<NumericVector>(trait_axis["jrepst_dev"]);
    jmatst_dev_ta = as<NumericVector>(trait_axis["jmatst_dev"]);
    indcova_dev_ta = as<NumericVector>(trait_axis["indcova"]);
    indcovb_dev_ta = as<NumericVector>(trait_axis["indcovb"]);
    indcovc_dev_ta = as<NumericVector>(trait_axis["indcovc"]);
    int ta_rows = static_cast<int>(stage3_ta.length());
    
    // Prep based on stages in stageframe
    StringVector stagevec = as<StringVector>(stageframe["stage"]);
    
    arma::ivec groupvec = as<arma::ivec>(stageframe["group"]);
    int stageframe_length {static_cast<int>(stagevec.length())};
    IntegerVector stage_id = seq(1, stageframe_length);
    
    if (pure_leslie) {
      IntegerVector sf_min_age = as<IntegerVector>(stageframe["min_age"]);
      int base_age = first_age_int;
      
      for (int i = 0; i < stageframe_length; i++) {
        if (IntegerVector::is_na(sf_min_age(i)) || NumericVector::is_na(sf_min_age(i))) {
          sf_min_age(i) = first_age_int + i;
        }
        
        if (StringVector::is_na(stagevec(i))) {
          if (!IntegerVector::is_na(sf_min_age(i)) && !NumericVector::is_na(sf_min_age(i))) {
            base_age = static_cast<int>(sf_min_age(i));
            String base_age_text = "Age";
            base_age_text += base_age;
            
            stagevec(i) = base_age_text;
          }
        }
      }
    }
    
    // Identify all groups
    arma::ivec all_groups = unique(groupvec);
    int no_groups {static_cast<int>(all_groups.n_elem)};
    StringVector group_text(no_groups);
    
    for (int i = 0; i < no_groups; i++) {
      group_text(i) = "group";
      group_text(i) += std::to_string(all_groups(i));
    }
    
    StringVector unique_stages = unique(stagevec);
    StringVector extra_terms = {"rep", "nrep", "immat", "mat", "prop", "npr", "all", "obs", "nobs"};
    
    int no_newstages {static_cast<int>(unique_stages.length())};
    int no_extraterms {static_cast<int>(extra_terms.length())};
    
    StringVector all_possible_stage_terms(no_newstages + no_extraterms + no_groups);
    for (int i = 0; i < no_newstages; i++) {
      all_possible_stage_terms(i) = unique_stages(i);
    }
    for (int i = 0; i < no_extraterms; i++) {
      all_possible_stage_terms(i + no_newstages) = extra_terms(i);
    }
    for (int i = 0; i < no_groups; i++) {
      all_possible_stage_terms(i + no_newstages + no_extraterms) = group_text(i);
    }
    
    if (trait_axis.containsElementNamed("year2")) {
      year2_ta = as<StringVector>(trait_axis["year2"]);
    } else {
      StringVector year2_ta_ (stage2_ta.length(), NA_STRING);
      year2_ta = year2_ta_;
    }
    
    arma::uvec vrm_altered (ta_rows, fill::zeros); // vrm alteration (binary)  by trait axis row
    arma::uvec mpm_altered (ta_rows, fill::zeros); // mpm alteration (binary)  by trait axis row
    
    for (int i = 0; i < ta_rows; i++) {
      if (!StringVector::is_na(eststage3_ta(i))) {
        mpm_altered(i) = 1;
      }
      if (!IntegerVector::is_na(estage2_ta(i))) {
        mpm_altered(i) = 1;
      }
      if (!NumericVector::is_na(givenrate_ta(i))) {
        mpm_altered(i) = 1;
      }
      if (!NumericVector::is_na(offset_ta(i))) {
        if (offset_ta(i) != 0.) mpm_altered(i) = 1;
      }
      if (!NumericVector::is_na(multiplier_ta(i))) {
        if (multiplier_ta(i) != 1.) mpm_altered(i) = 1;
      }
      
      if (!NumericVector::is_na(surv_dev_ta(i))) {
        if (surv_dev_ta(i) != 0.) vrm_altered(i) = 1;
      }
      if (!NumericVector::is_na(obs_dev_ta(i))) {
        if (obs_dev_ta(i) != 0.) vrm_altered(i) = 1;
      }
      if (!NumericVector::is_na(size_dev_ta(i))) {
        if (size_dev_ta(i) != 0.) vrm_altered(i) = 1;
      }
      if (!NumericVector::is_na(sizeb_dev_ta(i))) {
        if (sizeb_dev_ta(i) != 0.) vrm_altered(i) = 1;
      }
      if (!NumericVector::is_na(sizec_dev_ta(i))) {
        if (sizec_dev_ta(i) != 0.) vrm_altered(i) = 1;
      }
      if (!NumericVector::is_na(repst_dev_ta(i))) {
        if (repst_dev_ta(i) != 0.) vrm_altered(i) = 1;
      }
      if (!NumericVector::is_na(fec_dev_ta(i))) {
        if (fec_dev_ta(i) != 0.) vrm_altered(i) = 1;
      }
      
      if (!NumericVector::is_na(jsurv_dev_ta(i))) {
        if (jsurv_dev_ta(i) != 0.) vrm_altered(i) = 1;
      }
      if (!NumericVector::is_na(jobs_dev_ta(i))) {
        if (jobs_dev_ta(i) != 0.) vrm_altered(i) = 1;
      }
      if (!NumericVector::is_na(jsize_dev_ta(i))) {
        if (jsize_dev_ta(i) != 0.) vrm_altered(i) = 1;
      }
      if (!NumericVector::is_na(jsizeb_dev_ta(i))) {
        if (jsizeb_dev_ta(i) != 0.) vrm_altered(i) = 1;
      }
      if (!NumericVector::is_na(jsizec_dev_ta(i))) {
        if (jsizec_dev_ta(i) != 0.) vrm_altered(i) = 1;
      }
      if (!NumericVector::is_na(jrepst_dev_ta(i))) {
        if (jrepst_dev_ta(i) != 0.) vrm_altered(i) = 1;
      }
      if (!NumericVector::is_na(jmatst_dev_ta(i))) {
        if (jmatst_dev_ta(i) != 0.) vrm_altered(i) = 1;
      }
      
      if (!NumericVector::is_na(indcova_dev_ta(i))) {
        if (indcova_dev_ta(i) != 0.) vrm_altered(i) = 1;
      }
      if (!NumericVector::is_na(indcovb_dev_ta(i))) {
        if (indcovb_dev_ta(i) != 0.) vrm_altered(i) = 1;
      }
      if (!NumericVector::is_na(indcovc_dev_ta(i))) {
        if (indcovc_dev_ta(i) != 0.) vrm_altered(i) = 1;
      }
    }
    
    // Check entries in trait_axis table
    for (int i = 0; i < static_cast<int>(ta_rows); i++) {
      int s3ta_count {0};
      int s2ta_count {0};
      int s1ta_count {0};
      
      bool ests3_used {false};
      bool ests2_used {false};
      bool ests1_used {false};
      
      bool s3_used {false};
      bool s2_used {false};
      bool s1_used {false};
      
      for (int j = 0; j < static_cast<int>(all_possible_stage_terms.length()); j++) {
        if (stage3_ta(i) == all_possible_stage_terms(j)) s3ta_count++;
        if (stage2_ta(i) == all_possible_stage_terms(j)) s2ta_count++;
        
        if (!StringVector::is_na(stage3_ta(i))) {
          s3_used = true;
        }
        if (!StringVector::is_na(stage2_ta(i))) {
          s2_used = true;
        }
        
        if (!StringVector::is_na(eststage3_ta(i))) {
          ests3_used = true;
        }
        if (!StringVector::is_na(eststage2_ta(i))) {
          ests2_used = true;
        }
        
        if (historical) {
          if (stage1_ta(i) == all_possible_stage_terms(j)) s1ta_count++;
          if (stage1_ta(i) == "NotAlive") s1ta_count++;
          
          if (!StringVector::is_na(stage1_ta(i))) {
            s1_used = true;
          }
          
          if (!StringVector::is_na(eststage1_ta(i))) {
            ests1_used = true;
          }
        } 
      }
      
      if (pure_leslie) {
        if (!IntegerVector::is_na(age2_ta(i)) && !NumericVector::is_na(age2_ta(i))) {
          if (StringVector::is_na(stage3_ta(i))) {
            String base_age_text = "Age";
            
            if (!IntegerVector::is_na(age3_ta(i)) && !NumericVector::is_na(age3_ta(i))) {
              base_age_text += static_cast<int>(age3_ta(i));
            } else {
              base_age_text += (static_cast<int>(age2_ta(i)) + 1);
            }
            
            bool found_stage3 {false};
            for (int j = 0; j < stageframe_length; j++) {
              if (base_age_text == stagevec(j)) found_stage3 = true;
            }
            
            if (found_stage3) {
              stage3_ta(i) = base_age_text;
              s3ta_count++;
              s3_used = true;
            }
          }
          
          if (StringVector::is_na(stage2_ta(i))) {
            String base_age_text = "Age";
            
            if (!IntegerVector::is_na(age2_ta(i)) && !NumericVector::is_na(age2_ta(i))) {
              base_age_text += static_cast<int>(age2_ta(i));
            } else {
              throw Rcpp::exception("Insufficient age information provided in trait_axis.", false);
            }
            
            bool found_stage2 {false};
            for (int j = 0; j < stageframe_length; j++) {
              if (base_age_text == stagevec(j)) found_stage2 = true;
            }
            
            if (found_stage2) {
              stage2_ta(i) = base_age_text;
              s2ta_count++;
              s2_used = true;
            }
          }
        }
        
        if (!IntegerVector::is_na(estage2_ta(i)) && !NumericVector::is_na(estage2_ta(i))) {
          if (StringVector::is_na(eststage3_ta(i))) {
            String base_age_text = "Age";
            
            if (!IntegerVector::is_na(estage3_ta(i)) && !NumericVector::is_na(estage3_ta(i))) {
              base_age_text += static_cast<int>(estage3_ta(i));
            } else {
              base_age_text += (static_cast<int>(estage2_ta(i)) + 1);
            }
            
            bool found_eststage3 {false};
            for (int j = 0; j < stageframe_length; j++) {
              if (base_age_text == stagevec(j)) found_eststage3 = true;
            }
            
            if (found_eststage3) {
              eststage3_ta(i) = base_age_text;
              s3ta_count++;
              ests3_used = true;
            }
          }
          
          if (StringVector::is_na(eststage2_ta(i))) {
            String base_age_text = "Age";
            
            if (!IntegerVector::is_na(estage2_ta(i)) && !NumericVector::is_na(estage2_ta(i))) {
              base_age_text += static_cast<int>(estage2_ta(i));
            } else {
              throw Rcpp::exception("Insufficient proxy age information provided in trait_axis.", false);
            }
            
            bool found_eststage2 {false};
            for (int j = 0; j < stageframe_length; j++) {
              if (base_age_text == stagevec(j)) found_eststage2 = true;
            }
            
            if (found_eststage2) {
              eststage2_ta(i) = base_age_text;
              s2ta_count++;
              ests2_used = true;
            }
          }
        }
      }
      
      if (s3ta_count == 0 && (s3_used || !functionbased) && mpm_altered(i) > 0) {
        String eat_my_shorts = "Stage names in trait_axis variable ";
        String eat_my_shorts1 = "stage3 must match stageframe.";
        eat_my_shorts += eat_my_shorts1;
        
        throw Rcpp::exception(eat_my_shorts.get_cstring(), false);
      }
      if (s2ta_count == 0 && (s2_used || !functionbased) && mpm_altered(i) > 0) {
        String eat_my_shorts = "Stage names in trait_axis variable ";
        String eat_my_shorts1 = "stage2 must match stageframe.";
        eat_my_shorts += eat_my_shorts1;
        
        throw Rcpp::exception(eat_my_shorts.get_cstring(), false);
      }
      if (ests3_used && mpm_altered(i) > 0) {
        if (s3ta_count == 0) {
          String eat_my_shorts = "Stage names in trait_axis variable ";
          String eat_my_shorts1 = "eststage3 must match stageframe.";
          eat_my_shorts += eat_my_shorts1;
          
          throw Rcpp::exception(eat_my_shorts.get_cstring(), false);
        }
      }
      if (ests2_used && mpm_altered(i) > 0) {
        if (s2ta_count == 0) {
          String eat_my_shorts = "Stage names in trait_axis variable ";
          String eat_my_shorts1 = "eststage2 must match stageframe.";
          eat_my_shorts += eat_my_shorts1;
          
          throw Rcpp::exception(eat_my_shorts.get_cstring(), false);
        }
      }
      if (historical && mpm_altered(i) > 0) {
        if (s1ta_count == 0 && (s1_used || !functionbased)) {
          String eat_my_shorts = "Stage names in trait_axis variable ";
          String eat_my_shorts1 = "stage1 must match stageframe.";
          eat_my_shorts += eat_my_shorts1;
          
          throw Rcpp::exception(eat_my_shorts.get_cstring(), false);
        }
        if (ests1_used && mpm_altered(i) > 0) {
          if (s1ta_count == 0) {
            String eat_my_shorts = "Stage names in trait_axis variable ";
            String eat_my_shorts1 = "eststage1 must match stageframe.";
            eat_my_shorts += eat_my_shorts1;
            
            throw Rcpp::exception(eat_my_shorts.get_cstring(), false);
          }
        }
      }
    }
    
    IntegerVector s1_calls (ta_rows, 1);
    IntegerVector s2_calls (ta_rows, 1);
    IntegerVector s3_calls (ta_rows, 1);
    IntegerVector ests1_calls (ta_rows, 1);
    IntegerVector ests2_calls (ta_rows, 1);
    IntegerVector ests3_calls (ta_rows, 1);
    IntegerVector s3_planned (ta_rows, 1);
    IntegerVector s2_planned (ta_rows, 1);
    IntegerVector s1_planned (ta_rows, 1);
    
    IntegerVector found_est_calls (ta_rows);
    
    IntegerVector s123_calls (ta_rows, 1);
    
    // Create indices for edited trait_axis table
    arma::uvec alive;
    if (stageframe.containsElementNamed("alive")) {
      arma::uvec alive_temp = as<arma::uvec>(stageframe["alive"]);
      alive = alive_temp;
    } else {
      arma::uvec alive_temp (stageframe_length, fill::ones);
      alive = alive_temp;
    }
    
    arma::uvec repvec = as<arma::uvec>(stageframe["repstatus"]);
    arma::uvec obsvec = as<arma::uvec>(stageframe["obsstatus"]);
    arma::uvec propvec = as<arma::uvec>(stageframe["propstatus"]);
    arma::uvec immvec = as<arma::uvec>(stageframe["immstatus"]);
    arma::uvec matvec = as<arma::uvec>(stageframe["matstatus"]);
    arma::uvec indvec = as<arma::uvec>(stageframe["indataset"]);
    
    arma::uvec newprop_stages = find(propvec);
    arma::uvec newprop0_stages = find(propvec == 0);
    arma::uvec newimm_stages = find(immvec);
    arma::uvec newalive_stages = find(alive);
    arma::uvec newmat_stages1 = find(matvec);
    arma::uvec newmat_stages = intersect(newalive_stages, newmat_stages1);
    arma::uvec newrep_stages = find(repvec);
    arma::uvec newrep0_stages = find(repvec == 0);
    arma::uvec newmat_rep0_stages = intersect(newmat_stages, newrep0_stages);
    arma::uvec newobs_stages = find(obsvec);
    arma::uvec newobs0_stages = find(obsvec == 0);
    arma::uvec all_stages = find(alive);
    
    int np_s = static_cast<int>(newprop_stages.n_elem);
    int np0_s = static_cast<int>(newprop0_stages.n_elem);
    int ni_s = static_cast<int>(newimm_stages.n_elem);
    int nm_s = static_cast<int>(newmat_stages.n_elem);
    int nr_s = static_cast<int>(newrep_stages.n_elem);
    int nmr0_s = static_cast<int>(newmat_rep0_stages.n_elem);
    int no_s = static_cast<int>(newobs_stages.n_elem);
    int no0_s = static_cast<int>(newobs0_stages.n_elem);
    int a_s = static_cast<int>(all_stages.n_elem);
    
    // Build expanded trait_axis table
    for (int i = 0; i < ta_rows; i++) {
      s3_calls(i) = LefkoMats::supp_decision1(as<std::string>(stage3_ta(i)),
        np_s, np0_s, ni_s, nm_s, nr_s, nmr0_s, no_s, no0_s, a_s, no_groups,
        groupvec, group_text);
      
      ests3_calls(i) = LefkoMats::supp_decision1(as<std::string>(eststage3_ta(i)),
        np_s, np0_s, ni_s, nm_s, nr_s, nmr0_s, no_s, no0_s, a_s, no_groups,
        groupvec, group_text);
      
      s2_calls(i) = LefkoMats::supp_decision1(as<std::string>(stage2_ta(i)),
        np_s, np0_s, ni_s, nm_s, nr_s, nmr0_s, no_s, no0_s, a_s, no_groups,
        groupvec, group_text);
      
      ests2_calls(i) = LefkoMats::supp_decision1(as<std::string>(eststage2_ta(i)),
        np_s, np0_s, ni_s, nm_s, nr_s, nmr0_s, no_s, no0_s, a_s, no_groups,
        groupvec, group_text);
      
      s1_calls(i) = LefkoMats::supp_decision1(as<std::string>(stage1_ta(i)),
        np_s, np0_s, ni_s, nm_s, nr_s, nmr0_s, no_s, no0_s, a_s, no_groups,
        groupvec, group_text);
      
      ests1_calls(i) = LefkoMats::supp_decision1(as<std::string>(eststage1_ta(i)),
        np_s, np0_s, ni_s, nm_s, nr_s, nmr0_s, no_s, no0_s, a_s, no_groups,
        groupvec, group_text);
      
      String eat_my_shorts_gse = "If stage group shorthand is used to designate ";
      eat_my_shorts_gse += "both a transition and a proxy, then the ";
      eat_my_shorts_gse += "shorthand group must be the same in both cases.";
      
      if (!StringVector::is_na(eststage3_ta(i))) {
        if (eststage3_ta(i) != stage3_ta(i)) {
          if (s3_calls(i) == 1 && ests3_calls(i) > 1) {
            s3_planned(i) = ests3_calls(i);
            found_est_calls(i) = 1;
          } else if (s3_calls(i) > 1 && ests3_calls(i) > 1) {
            throw Rcpp::exception(eat_my_shorts_gse.get_cstring(), false);
          }
        } else {
          s3_planned(i) = s3_calls(i);
        }
      } else {
        s3_planned(i) = s3_calls(i);
      }
      
      if (!StringVector::is_na(eststage2_ta(i))) {
        if (eststage2_ta(i) != stage2_ta(i)) {
          if (s2_calls(i) == 1 && ests2_calls(i) > 1) {
            s2_planned(i) = ests2_calls(i);
          } else if (s2_calls(i) > 1 && ests2_calls(i) > 1) {
            throw Rcpp::exception(eat_my_shorts_gse.get_cstring(), false);
          }
        } else {
          s2_planned(i) = s2_calls(i);
        }
      } else {
        s2_planned(i) = s2_calls(i);
      }
      
      if (!StringVector::is_na(eststage1_ta(i))) {
        if (historical && eststage1_ta(i) != stage1_ta(i)) {
          if (s1_calls(i) == 1 && ests1_calls(i) > 1) {
            s1_planned(i) = ests1_calls(i);
          } else if (s1_calls(i) > 1 && ests1_calls(i) > 1) {
            throw Rcpp::exception(eat_my_shorts_gse.get_cstring(), false);
          }
        } else if (historical) {
          s1_planned(i) = s1_calls(i);
        } else if (!historical) {
          s1_planned(i) = 1;
        }
      } else {
        s1_planned(i) = s1_calls(i);
      }
      
      s123_calls(i) = s3_planned(i) * s2_planned(i) * s1_planned(i);
    }
    
    NumericVector basepoints(ta_rows, 0.0);
    for (int i = 0; i < (ta_rows - 1); i++) {
      basepoints(i+1) = basepoints(i) + s123_calls(i);
    }
    
    // Basic format-checking of vectors - should include check of eststages
    IntegerVector vital_rate_modifiers_by_variant (ta_rows);
    IntegerVector mat_elem_modifiers_by_variant (ta_rows);
    
    for (int i = 0; i < ta_rows; i++) {
      NumericVector mat_elem_dev = {givenrate_ta(i), offset_ta(i),
        multiplier_ta(i)};
      arma::vec mat_elem_dev_arma = as<arma::vec>(mat_elem_dev);
      arma::uvec mat_elem_dev_nonzeros = find(mat_elem_dev_arma);
      int mat_elem_found_nonzeros = static_cast<int>(mat_elem_dev_nonzeros.n_elem);
      mat_elem_modifiers_by_variant(i) = mat_elem_found_nonzeros;
      
      NumericVector current_dev = {surv_dev_ta(i), obs_dev_ta(i), size_dev_ta(i),
        sizeb_dev_ta(i), sizec_dev_ta(i), repst_dev_ta(i), fec_dev_ta(i),
        jsurv_dev_ta(i), jobs_dev_ta(i), jsize_dev_ta(i), jsizeb_dev_ta(i),
        jsizec_dev_ta(i), jrepst_dev_ta(i), jmatst_dev_ta(i), indcova_dev_ta(i),
        indcovb_dev_ta(i), indcovc_dev_ta(i)};
      arma::vec current_dev_arma = as<arma::vec>(current_dev);
      arma::uvec current_dev_nonzeros = find(current_dev_arma);
      int current_found_nonzeros = static_cast<int>(current_dev_nonzeros.n_elem);
      vital_rate_modifiers_by_variant(i) = current_found_nonzeros;
    }
    
    {
      if (!functionbased) {
        IntegerVector check_calls_mpm = mat_elem_modifiers_by_variant + found_est_calls;
        arma::ivec check_calls_mpm_arma = as<arma::ivec>(check_calls_mpm);
        arma::uvec cca_foundzeros_mpm = find(check_calls_mpm_arma == 0);
        int ccafz_length_mpm = cca_foundzeros_mpm.n_elem;
        
        if (ccafz_length_mpm > 0) {
          Rf_warningcall(R_NilValue,
            "Some variants have no alterations to matrices in argument trait_axis");
        }
      }
      
      IntegerVector check_calls = mat_elem_modifiers_by_variant + 
        vital_rate_modifiers_by_variant + found_est_calls;
      arma::ivec check_calls_arma = as<arma::ivec>(check_calls);
      arma::uvec cca_foundzeros = find(check_calls_arma == 0);
      int ccafz_length = cca_foundzeros.n_elem;
      
      if (ccafz_length > 0 && functionbased) {
        Rf_warningcall(R_NilValue,
          "Some variants have no alterations to matrices and vital rate models in argument trait_axis");
      }
    }
    
    // New trait_axis set-up
    int newta_rows = sum(s123_calls);
    
    IntegerVector variant_newta (newta_rows);
    StringVector stage3_newta (newta_rows);
    StringVector stage2_newta (newta_rows);
    StringVector stage1_newta (newta_rows);
    IntegerVector age3_newta (newta_rows);
    IntegerVector age2_newta (newta_rows);
    StringVector eststage3_newta (newta_rows);
    StringVector eststage2_newta (newta_rows);
    StringVector eststage1_newta (newta_rows);
    IntegerVector estage3_newta (newta_rows);
    IntegerVector estage2_newta (newta_rows);
    NumericVector givenrate_newta (newta_rows);
    NumericVector offset_newta (newta_rows);
    NumericVector multiplier_newta (newta_rows);
    IntegerVector convtype_newta (newta_rows);
    IntegerVector convtype_t12_newta (newta_rows);
    NumericVector surv_dev_newta (newta_rows);
    NumericVector obs_dev_newta (newta_rows);
    NumericVector size_dev_newta (newta_rows);
    NumericVector sizeb_dev_newta (newta_rows);
    NumericVector sizec_dev_newta (newta_rows);
    NumericVector repst_dev_newta (newta_rows);
    NumericVector fec_dev_newta (newta_rows);
    NumericVector jsurv_dev_newta (newta_rows);
    NumericVector jobs_dev_newta (newta_rows);
    NumericVector jsize_dev_newta (newta_rows);
    NumericVector jsizeb_dev_newta (newta_rows);
    NumericVector jsizec_dev_newta (newta_rows);
    NumericVector jrepst_dev_newta (newta_rows);
    NumericVector jmatst_dev_newta (newta_rows);
    NumericVector indcova_dev_newta (newta_rows);
    NumericVector indcovb_dev_newta (newta_rows);
    NumericVector indcovc_dev_newta (newta_rows);
    NumericVector mpm_altered_newta (newta_rows);
    NumericVector vrm_altered_newta (newta_rows);
    
    StringVector year2_newta (newta_rows);
    
    int overall_counter {0};
    int group_check {0};
    
    int group_baseline3 {0};
    int group_baseline2 {0};
    int group_baseline1 {0};
    int group_baselinee3 {0};
    int group_baselinee2 {0};
    int group_baselinee1 {0};
    
    int group_ratchet3 {0};
    int group_ratchet2 {0};
    int group_ratchet1 {0};
    int group_ratchete3 {0};
    int group_ratchete2 {0};
    int group_ratchete1 {0};
    
    int prevl3 {0};
    int prevl2 {0};
    int prevl1 {0};
    int prevle3 {0};
    int prevle2 {0};
    int prevle1 {0};
    
    for (int i = 0; i < ta_rows; i++) {
      overall_counter = 0;
      for (int j = 0; j < s1_planned(i); j++) {
        for (int k = 0; k < s2_planned(i); k++) {
          for (int l = 0; l < s3_planned(i); l++) {
            stage3_newta(basepoints(i) + overall_counter) =
              LefkoMats::supp_decision2(as<std::string>(stage3_ta(i)),
                newprop_stages, newprop0_stages, newimm_stages, newmat_stages,
                newrep_stages, newmat_rep0_stages, newobs_stages,
                newobs0_stages, all_stages, no_groups, groupvec, group_text,
                stagevec, l, group_check, group_ratchet3, group_baseline3,
                prevl3);
            
            variant_newta(basepoints(i) + overall_counter) = variant_ta(i);
            givenrate_newta(basepoints(i) + overall_counter) = givenrate_ta(i);
            offset_newta(basepoints(i) + overall_counter) = offset_ta(i);
            multiplier_newta(basepoints(i) + overall_counter) = multiplier_ta(i);
            convtype_newta(basepoints(i) + overall_counter) = convtype_ta(i);
            convtype_t12_newta(basepoints(i) + overall_counter) = convtype_t12_ta(i);
            surv_dev_newta(basepoints(i) + overall_counter) = surv_dev_ta(i);
            obs_dev_newta(basepoints(i) + overall_counter) = obs_dev_ta(i);
            size_dev_newta(basepoints(i) + overall_counter) = size_dev_ta(i);
            sizeb_dev_newta(basepoints(i) + overall_counter) = sizeb_dev_ta(i);
            sizec_dev_newta(basepoints(i) + overall_counter) = sizec_dev_ta(i);
            repst_dev_newta(basepoints(i) + overall_counter) = repst_dev_ta(i);
            fec_dev_newta(basepoints(i) + overall_counter) = fec_dev_ta(i);
            jsurv_dev_newta(basepoints(i) + overall_counter) = jsurv_dev_ta(i);
            jobs_dev_newta(basepoints(i) + overall_counter) = jobs_dev_ta(i);
            jsize_dev_newta(basepoints(i) + overall_counter) = jsize_dev_ta(i);
            jsizeb_dev_newta(basepoints(i) + overall_counter) = jsizeb_dev_ta(i);
            jsizec_dev_newta(basepoints(i) + overall_counter) = jsizec_dev_ta(i);
            jrepst_dev_newta(basepoints(i) + overall_counter) = jrepst_dev_ta(i);
            jmatst_dev_newta(basepoints(i) + overall_counter) = jmatst_dev_ta(i);
            indcova_dev_newta(basepoints(i) + overall_counter) = indcova_dev_ta(i);
            indcovb_dev_newta(basepoints(i) + overall_counter) = indcovb_dev_ta(i);
            indcovc_dev_newta(basepoints(i) + overall_counter) = indcovc_dev_ta(i);
            mpm_altered_newta(basepoints(i) + overall_counter) = mpm_altered(i);
            vrm_altered_newta(basepoints(i) + overall_counter) = vrm_altered(i);
            
            eststage3_newta(basepoints(i) + overall_counter) =
              LefkoMats::supp_decision2(as<std::string>(eststage3_ta(i)),
                newprop_stages, newprop0_stages, newimm_stages, newmat_stages,
                newrep_stages, newmat_rep0_stages, newobs_stages,
                newobs0_stages, all_stages, no_groups, groupvec, group_text,
                stagevec, l, group_check, group_ratchete3, group_baselinee3,
                prevle3);
            
            stage2_newta(basepoints(i) + overall_counter) =
              LefkoMats::supp_decision2(as<std::string>(stage2_ta(i)),
                newprop_stages, newprop0_stages, newimm_stages, newmat_stages,
                newrep_stages, newmat_rep0_stages, newobs_stages,
                newobs0_stages, all_stages, no_groups, groupvec, group_text,
                stagevec, k, group_check, group_ratchet2, group_baseline2,
                prevl2);
            
            eststage2_newta(basepoints(i) + overall_counter) =
              LefkoMats::supp_decision2(as<std::string>(eststage2_ta(i)),
                newprop_stages, newprop0_stages, newimm_stages, newmat_stages,
                newrep_stages, newmat_rep0_stages, newobs_stages,
                newobs0_stages, all_stages, no_groups, groupvec, group_text,
                stagevec, k, group_check, group_ratchete2, group_baselinee2,
                prevle2);
            
            stage1_newta(basepoints(i) + overall_counter) =
              LefkoMats::supp_decision2(as<std::string>(stage1_ta(i)),
                newprop_stages, newprop0_stages, newimm_stages, newmat_stages,
                newrep_stages, newmat_rep0_stages, newobs_stages,
                newobs0_stages, all_stages, no_groups, groupvec, group_text,
                stagevec, j, group_check, group_ratchet1, group_baseline1,
                prevl1);
            
            eststage1_newta(basepoints(i) + overall_counter) =
              LefkoMats::supp_decision2(as<std::string>(eststage1_ta(i)),
                newprop_stages, newprop0_stages, newimm_stages, newmat_stages,
                newrep_stages, newmat_rep0_stages, newobs_stages,
                newobs0_stages, all_stages, no_groups, groupvec, group_text,
                stagevec, j, group_check, group_ratchete1, group_baselinee1,
                prevle1);
            
            age3_newta(basepoints(i) + overall_counter) = age3_ta(i);
            age2_newta(basepoints(i) + overall_counter) = age2_ta(i);
            estage3_newta(basepoints(i) + overall_counter) = estage3_ta(i);
            estage2_newta(basepoints(i) + overall_counter) = estage2_ta(i);
            
            year2_newta(basepoints(i) + overall_counter) = year2_ta(i);
            
            overall_counter++;
          }
        }
      }
    }
    
    Rcpp::List newtraitaxis(36);
    
    newtraitaxis(0) = variant_newta;
    newtraitaxis(1) = stage3_newta;
    newtraitaxis(2) = stage2_newta;
    newtraitaxis(3) = stage1_newta;
    newtraitaxis(4) = age3_newta;
    newtraitaxis(5) = age2_newta;
    newtraitaxis(6) = eststage3_newta;
    newtraitaxis(7) = eststage2_newta;
    newtraitaxis(8) = eststage1_newta;
    newtraitaxis(9) = estage3_newta;
    newtraitaxis(10) = estage2_newta;
    newtraitaxis(11) = givenrate_newta;
    newtraitaxis(12) = offset_newta;
    newtraitaxis(13) = multiplier_newta;
    newtraitaxis(14) = convtype_newta;
    newtraitaxis(15) = convtype_t12_newta;
    newtraitaxis(16) = surv_dev_newta;
    newtraitaxis(17) = obs_dev_newta;
    newtraitaxis(18) = size_dev_newta;
    newtraitaxis(19) = sizeb_dev_newta;
    newtraitaxis(20) = sizec_dev_newta;
    newtraitaxis(21) = repst_dev_newta;
    newtraitaxis(22) = fec_dev_newta;
    newtraitaxis(23) = jsurv_dev_newta;
    newtraitaxis(24) = jobs_dev_newta;
    newtraitaxis(25) = jsize_dev_newta;
    newtraitaxis(26) = jsizeb_dev_newta;
    newtraitaxis(27) = jsizec_dev_newta;
    newtraitaxis(28) = jrepst_dev_newta;
    newtraitaxis(29) = jmatst_dev_newta;
    newtraitaxis(30) = indcova_dev_newta;
    newtraitaxis(31) = indcovb_dev_newta;
    newtraitaxis(32) = indcovc_dev_newta;
    newtraitaxis(33) = year2_newta;
    newtraitaxis(34) = mpm_altered_newta;
    newtraitaxis(35) = vrm_altered_newta;
    
    CharacterVector ta_namevec = {"variant", "stage3", "stage2", "stage1",
      "age3", "age2", "eststage3", "eststage2", "eststage1", "estage3",
      "estage2", "givenrate", "offset", "multiplier", "convtype",
      "convtype_t12", "surv_dev", "obs_dev", "size_dev", "sizeb_dev",
      "sizec_dev", "repst_dev", "fec_dev", "jsurv_dev", "jobs_dev", "jsize_dev",
      "jsizeb_dev", "jsizec_dev", "jrepst_dev", "jmatst_dev", "indcova",
      "indcovb", "indcovc", "year2", "mpm_altered", "vrm_altered"};
    CharacterVector ta_newclasses = {"data.frame", "adaptAxis"};
    newtraitaxis.attr("names") = ta_namevec;
    newtraitaxis.attr("row.names") = Rcpp::IntegerVector::create(NA_INTEGER, newta_rows);
    newtraitaxis.attr("class") = ta_newclasses;
    
    return newtraitaxis;
  }

  //' Standardized Error Messages
  //' 
  //' Function \code{pop_error()} produces standardized error messages.
  //' 
  //' @name pop_error
  //' 
  //' @param input1 First string input.
  //' @param input2 Second string input.
  //' @param input3 Third string input.
  //' @param type Designates output message type.
  //' 
  //' @return Stops R and produces an error message.
  //' 
  //' @section Notes:
  //' Pop errors 3 and 6 were merged with 1.
  //' 
  //' @keywords internal
  //' @noRd
  inline void pop_error2 (String input1, String input2, String input3,
    int type = 1) {
    
    String eat_my_shorts;
    if (type == 1) { // Very useful
      eat_my_shorts = "Argument ";
      eat_my_shorts += input1;
      eat_my_shorts += " should be entered as ";
      eat_my_shorts += input2;
      eat_my_shorts += ".";
      
    } else if (type == 2) {
      eat_my_shorts = "Argument ";
      eat_my_shorts += input1;
      eat_my_shorts += " must be the same length as the number of ";
      eat_my_shorts += input2;
      eat_my_shorts += " entered in argument ";
      eat_my_shorts += input3;
      eat_my_shorts += ".";
      
    } else if (type == 24) {
      eat_my_shorts = "Do not use arguments ";
      eat_my_shorts += input1;
      eat_my_shorts += " and ";
      eat_my_shorts += input2;
      eat_my_shorts += " if ";
      eat_my_shorts += input3;
      eat_my_shorts += ".";
      
    } else if (type == 25) {
      eat_my_shorts = input1;
      eat_my_shorts += " are not allowed in argument ";
      eat_my_shorts += input2;
      eat_my_shorts += ".";
      
    } else if (type == 26) {
      eat_my_shorts = "Argument ";
      eat_my_shorts += input1;
      eat_my_shorts += " is required to ";
      eat_my_shorts += input2;
      eat_my_shorts += ".";
      
    } else if (type == 27) {
      eat_my_shorts = "Arguments ";
      eat_my_shorts += input1;
      eat_my_shorts += " and ";
      eat_my_shorts += input2;
      eat_my_shorts += " must be ";
      eat_my_shorts += input3;
      eat_my_shorts += ".";
      
    } else if (type == 28) {
      eat_my_shorts = "Arguments ";
      eat_my_shorts += input1;
      eat_my_shorts += " can only be used in ";
      eat_my_shorts += input2;
      eat_my_shorts += ".";
      
    } else if (type == 29) {
      eat_my_shorts = "Vector ";
      eat_my_shorts += input1;
      eat_my_shorts += " must be the same length as ";
      eat_my_shorts += input2;
      eat_my_shorts += ".";
      
    } else if (type == 30) {
      eat_my_shorts = "Elements in argument ";
      eat_my_shorts += input1;
      eat_my_shorts += " may not be negative.";
      
    }
    
    throw Rcpp::exception(eat_my_shorts.get_cstring(), false);
    
    return;
  }
  
  //' Subset A Data Frame By Row Index
  //' 
  //' This function takes a data frame and subsets it according to row indices.
  //' The default is to use C++ indexing.
  //' 
  //' @name df_indices
  //' 
  //' @param x The data frame to subset.
  //' @param indices Integer vector giving the rows to keep.
  //' 
  //' @return A new data frame subset from the old.
  //' 
  //' @keywords internal
  //' @noRd
  inline List df_indices(const DataFrame& x, IntegerVector indices) {
    
    StringVector var_names = x.attr("names");
    StringVector df_class = x.attr("class");
    int no_vars = x.length();
    int no_rows = x.nrows();
    
    arma::uvec useable_indices;
    String chosen_level_s;
    
    int max_asked_for = max(indices);
    if (max_asked_for >= no_rows) {
      throw Rcpp::exception("Row index too high for subsetting data frame chosen.", false);
    }
    
    int new_rows = static_cast<int>(indices.length());
    List new_df (no_vars);
    
    for (int i = 0; i < no_vars; i++) {
      if (is<NumericVector>(x[i])) {
        NumericVector old_var_i = as<NumericVector>(x[i]);
        NumericVector new_var_i (new_rows);
        
        for (int j = 0; j < new_rows; j++) {
          new_var_i(j) = old_var_i(indices(j));
        }
        new_df(i) = new_var_i;
        
      } else if (is<IntegerVector>(x[i])) {
        IntegerVector old_var_i = as<IntegerVector>(x[i]);
        IntegerVector new_var_i (new_rows);
        
        for (int j = 0; j < new_rows; j++) {
          new_var_i(j) = old_var_i(indices(j));
        }
        
        if (old_var_i.hasAttribute("levels")) {
          StringVector int_class = old_var_i.attr("class");
          if (stringcompare_simple(String(int_class(0)), "fact", false)) {
            new_var_i.attr("levels") = old_var_i.attr("levels");
            new_var_i.attr("class") = "factor";
          }
        }
        
        new_df(i) = new_var_i;
        
      } else if (is<LogicalVector>(x[i])) {
        LogicalVector old_var_i = as<LogicalVector>(x[i]);
        LogicalVector new_var_i (new_rows);
        
        for (int j = 0; j < new_rows; j++) {
          new_var_i(j) = old_var_i(indices(j));
        }
        new_df(i) = new_var_i;
        
      } else if (is<StringVector>(x[i])) {
        StringVector old_var_i = as<StringVector>(x[i]);
        StringVector new_var_i (new_rows);
        
        for (int j = 0; j < new_rows; j++) {
          new_var_i(j) = old_var_i(indices(j));
        }
        new_df(i) = new_var_i;
        
      } else {
        throw Rcpp::exception("Variable found of unrecognized type.", false);
      }
    }
    
    new_df.attr("names") = var_names;
    new_df.attr("class") = df_class;
    
    StringVector row_names(new_rows);
    for (int i = 0; i < new_rows; i++) {
      row_names(i) = std::to_string(i+1);
    }
    new_df.attr("row.names") = row_names;
    
    return new_df;
  }
  
  //' Estimate Long-term Exponential Growth Rate from Population Size Series
  //' 
  //' @name log_growth_rate
  //' 
  //' @param N A column vector of population sizes in consecutive time steps.
  //' 
  //' @return The slope of the linear regression of the natural logarithm of
  //' population size on time. Equals \code{-Inf} if the population is extinct in
  //' the final time step. Population sizes that are not finite and positive are
  //' otherwise ignored, with \code{NaN} returned if fewer than two remain.
  //' 
  //' @keywords internal
  //' @noRd
  inline double log_growth_rate (const arma::vec& N) {
    
    int N_length = static_cast<int>(N.n_elem);
    if (N_length > 0 && N(N_length - 1) <= 0.) return R_NegInf;
    
    arma::uvec usable = find_finite(N);
    if (usable.n_elem > 0) usable = usable(find(N(usable) > 0.));
    if (usable.n_elem < 2) return R_NaN;
    
    arma::vec log_N = arma::log(N(usable));
    arma::mat xmat (usable.n_elem, 2, fill::ones);
    xmat.col(1) = arma::conv_to<arma::vec>::from(usable);
    
    arma::vec slopes;
    fastLm_sl(slopes, log_N, xmat);
    
    return slopes(1);
  }
  
  //' Creates Final Table of Lyapunov Estimates
  //' 
  //' @name Lyapunov_creator
  //' 
  //' @param in_df A pointer to a data frame that will be formed by this function.
  //' @param N_out The main list of population / variant size matrices.
  //' @param entry_time_vec An integer vector giving the entry time of each
  //' variant.
  //' @param nreps The number of replicates performed.
  //' @param var_per_run The number of variants per simulation.
  //' @param var_mat_length The total number of simulations.
  //' @param times The length of time to run simulations.
  //' @param fitness_times The time from which fitness should be estimated.
  //' @param threshold The threshold value to use to determine whether a fitness
  //' value is essentially zero.
  //' @param style An integer coding for whether the output should be for the
  //' full pairwise / multiple invasibility analyses (\code{0}), or for the ESS
  //' optimization (\code{1}). Defaults to \code{0}.
  //' @param optim_run A Boolean variable denoting whether the function is being
  //' used to optimize ESS values in the final search (not the initial opt_res
  //' search). If \code{true}, then assumes \code{N_out} is a list of matrices,
  //' rather than a list of cubes. Defaults to \code{false}.
  //' @param round A Boolean variable denoting whether to round fitness values
  //' below \code{threshold} to zero.
  //' 
  //' @return A data frame is formed and modified via pointer, so no actual
  //' output results from this function.
  //' 
  //' @keywords internal
  //' @noRd
  inline void Lyapunov_creator (DataFrame& in_df, List& N_out,
    IntegerVector entry_time_vec, const int nreps, const int var_per_run,
    const int var_mat_length, const int times, const int fitness_times,
    const double threshold, int style = 0, bool optim_run = false,
    bool round = false) {
    
    IntegerVector Lyap_rows = seq(1, nreps * var_mat_length);
    CharacterVector Lyap_df_names ((3 * var_per_run) + 2);
    Lyap_df_names(0) = "simulation_num";
    Lyap_df_names(1) = "rep";
    
    String Lyap_df_names_base1 = "variant";
    String Lyap_df_names_base2 = "entrytime";
    String Lyap_df_names_base3 = "fitness_variant";
    
    List output ((3 * var_per_run) + 2);
    output(0) = Lyap_rows;
    
    if (style == 1) {
      IntegerVector int_runs = seq(1, var_mat_length);
      IntegerVector int_runs2 = seq(1, var_mat_length);
      NumericVector fitness (var_mat_length);
      
      DataFrame coarse_agency = Rcpp::DataFrame::create(_["simulation_run"] = int_runs,
        _["variant"] = int_runs2, _["fitness_variant"] = fitness);
      in_df = coarse_agency;
    }
    
    int Lyap_counter {0};
    for (int m = 0; m < var_per_run; m++) {
      Lyap_counter = 0;
      
      IntegerVector Lyap_var_orig;
      if (style == 0 ) {
        Lyap_var_orig = as<IntegerVector>(in_df(1+m));
      } else {
        Lyap_var_orig = as<IntegerVector>(in_df(1));
      }
      IntegerVector Lyap_rep (nreps * var_mat_length);
      IntegerVector Lyap_var (nreps * var_mat_length);
      IntegerVector Lyap_etime (nreps * var_mat_length);
      NumericVector Lyap_fitness (nreps * var_mat_length);
      
      for (int i = 0; i < nreps; i++) {
        arma::cube current_N_out_cube;
        if (!optim_run) current_N_out_cube = as<arma::cube>(N_out(i));
        
        for (int l = 0; l < var_mat_length; l++) {
          int used_fitness_times = fitness_times;
          if (times - (entry_time_vec(m)) < fitness_times) {
            used_fitness_times = times - (entry_time_vec(m));
            Rf_warningcall(R_NilValue, "Truncating fitness_times due to late entry time.");
          }
          
          arma::mat current_N_out;
          if (!optim_run) {
            current_N_out = current_N_out_cube.slice(l);
          } else {
            current_N_out = as<arma::mat>(N_out(i));
          }
          int time_length = static_cast<int>(current_N_out.n_cols);
          int start_time = time_length - used_fitness_times;
          
          arma::vec used_N(used_fitness_times, fill::zeros);
          
          for (int k = 0; k < used_fitness_times; k++) {
            used_N(k) = current_N_out(m, k+start_time);
          }
          
          double Lyapunov_estimate = log_growth_rate(used_N);
          if (round && (std::abs(Lyapunov_estimate) <= threshold)) Lyapunov_estimate = 0.;
          
          Lyap_var(Lyap_counter) = Lyap_var_orig(l);
          Lyap_rep(Lyap_counter) = i+1;
          Lyap_etime(Lyap_counter) = entry_time_vec(m);
          Lyap_fitness(Lyap_counter) = Lyapunov_estimate;
          
          Lyap_counter++;
        }
      }
      output(1) = Lyap_rep;
      output(2 + m) = Lyap_var;
      output(2 + var_per_run + m) = Lyap_etime;
      output(2 + (2 * var_per_run) + m) = Lyap_fitness;
      
      String new_col_name = Lyap_df_names_base1;
      new_col_name += (m + 1);
      if (style == 1 && m == 1) new_col_name += "_e995";
      Lyap_df_names(2 + m) = new_col_name;
      
      String next_col_name = Lyap_df_names_base2;
      next_col_name += (m + 1);
      if (style == 1 && m == 1) next_col_name += "_e995";
      Lyap_df_names(2 + var_per_run + m) = next_col_name;
      
      String last_col_name = Lyap_df_names_base3;
      last_col_name += (m + 1);
      if (style == 1 && m == 1) last_col_name += "_e995";
      Lyap_df_names(2 + (2 * var_per_run) + m) = last_col_name;
    }
    
    output.attr("names") = Lyap_df_names;
    output.attr("row.names") = Rcpp::IntegerVector::create(NA_INTEGER,
      nreps * var_mat_length);
    StringVector needed_class {"data.frame"};
    output.attr("class") = needed_class;
    
    in_df = output;
  }
  
  //' Calculate Trait Value of Invader in Elasticity Analysis
  //' 
  //' @name elast_value
  //' 
  //' @param trait_value The trait value of the resident.
  //' @param elast_multiplier The multiplier, as in argument \code{elast_mult} in
  //' function \code{invade3()}.
  //' @param includes_zero A logical value indicating whether the trait axis
  //' includes or spans 0.
  //' @param axis_values The values of this trait in the trait axis.
  //' 
  //' @return The trait value multiplied by \code{elast_multiplier} or, if the
  //' trait axis includes 0, the trait value reduced by the same proportion of the
  //' range of trait values. The latter is needed because multiplication leaves a
  //' value of 0 unaltered, making it look like an optimum.
  //' 
  //' @keywords internal
  //' @noRd
  inline double elast_value(double trait_value, double elast_multiplier,
    bool includes_zero, const NumericVector& axis_values) {
    
    if (!includes_zero) return trait_value * elast_multiplier;
    
    NumericVector used_values = na_omit(axis_values);
    double axis_range = max(used_values) - min(used_values);
    return trait_value - (1.0 - elast_multiplier) * axis_range;
  }
  
  //' Create Trait Axis Reassessed for Trait Optimization
  //' 
  //' Given some core choices by the user, this function will create a new trait
  //' axis for ESS trait value esitmation.
  //' 
  //' @name optim_ta_setup
  //' 
  //' @param ta_reassessed A data frame giving trait axis data post-processing
  //' with function \code{ta_reassess()}.
  //' @param ESS_ta An initially empty data frame provided as a reference, which
  //' is modified by this function to yield a trait axis for ESS optimization.
  //' @param optim_ta A data frame giving trait axis data processed for ESS
  //' optimization. This is one of two data frames, and gives the core info.
  //' @param optim_ta_995 A data frame giving trait axis data processed for ESS
  //' optimization. This is one of two data frames, and gives info for 99.5% the
  //' values of variable traits in \code{optim_ta}.
  //' @param variable_traits An integer vector modified by this function by
  //' reference, indicating the actual traits that vary. The element order is:
  //' 1, givenrate; 2, offset; 3, multiplier; 4, surv_dev; 5, obs_dev;
  //' 6, size_dev; 7, sizeb_dev; 8, sizec_dev; 9, repst_dev; 10, fec_dev;
  //' 11, jsurv_dev; 12, jobs_dev; 13, jsize_dev; 14, jsizeb_dev; 15, jsizec_dev;
  //' 16, jrepst_dev; 17, jmatst_dev; 18, indcova; 19, indcovb; and 20, indcovc.
  //' @param flipped_traits An integer vector modified by this function to
  //' indicate variables in the optimization trait axis that include both
  //' positive and negative values.
  //' @param opt_res Relic integer value denoting the number of rows in the
  //' trait_axis used in trait optimization.
  //' @param elast_multiplier A double precision floating point number to
  //' multiply traits by to assess elasticity. Defaults to 0.995. 
  //' 
  //' @return Creates a new data frame with all variants to be tested, in order,
  //' and places that at the \code{optim_ta} reference. Also creates a list with
  //' the first element corresponding to the first and last elements for
  //' optimization, and the second element a vector giving the variable traits.
  //' 
  //' @keywords internal
  //' @noRd
  inline void optim_ta_setup (DataFrame& ta_reassessed, DataFrame& ESS_ta,
    DataFrame& optim_ta, DataFrame& optim_ta_995,
    IntegerVector& variable_traits, IntegerVector& flipped_traits,
    int opt_res, double elast_multiplier = 0.995) {
    
    DataFrame ESS_optim_ta;
    DataFrame cloned_ta_reassess;
    IntegerVector ESS_variable_traits (20, 0);
    
    // Vectors for optim_ta
    IntegerVector optim_variant;
    
    StringVector optim_stage3;
    StringVector optim_stage2;
    StringVector optim_stage1;
    IntegerVector optim_age3;
    IntegerVector optim_age2;
    StringVector optim_eststage3;
    StringVector optim_eststage2;
    StringVector optim_eststage1;
    IntegerVector optim_estage3;
    IntegerVector optim_estage2;
    NumericVector optim_givenrate;
    NumericVector optim_offset;
    NumericVector optim_multiplier;
    IntegerVector optim_convtype;
    IntegerVector optim_convtype_t12;
    StringVector optim_year2;
    IntegerVector optim_mpm_altered;
    IntegerVector optim_vrm_altered;
    
    NumericVector optim_surv_dev;
    NumericVector optim_obs_dev;
    NumericVector optim_size_dev;
    NumericVector optim_sizeb_dev;
    NumericVector optim_sizec_dev;
    NumericVector optim_repst_dev;
    NumericVector optim_fec_dev;
    
    NumericVector optim_jsurv_dev;
    NumericVector optim_jobs_dev;
    NumericVector optim_jsize_dev;
    NumericVector optim_jsizeb_dev;
    NumericVector optim_jsizec_dev;
    NumericVector optim_jrepst_dev;
    NumericVector optim_jmatst_dev;
    
    NumericVector optim_indcova;
    NumericVector optim_indcovb;
    NumericVector optim_indcovc;
    
    // Vectors for optim_ta_995
    IntegerVector optim_variant_995;
    
    StringVector optim_stage3_995;
    StringVector optim_stage2_995;
    StringVector optim_stage1_995;
    IntegerVector optim_age3_995;
    IntegerVector optim_age2_995;
    StringVector optim_eststage3_995;
    StringVector optim_eststage2_995;
    StringVector optim_eststage1_995;
    IntegerVector optim_estage3_995;
    IntegerVector optim_estage2_995;
    NumericVector optim_givenrate_995;
    NumericVector optim_offset_995;
    NumericVector optim_multiplier_995;
    IntegerVector optim_convtype_995;
    IntegerVector optim_convtype_t12_995;
    StringVector optim_year2_995;
    IntegerVector optim_mpm_altered_995;
    IntegerVector optim_vrm_altered_995;
    
    NumericVector optim_surv_dev_995;
    NumericVector optim_obs_dev_995;
    NumericVector optim_size_dev_995;
    NumericVector optim_sizeb_dev_995;
    NumericVector optim_sizec_dev_995;
    NumericVector optim_repst_dev_995;
    NumericVector optim_fec_dev_995;
    
    NumericVector optim_jsurv_dev_995;
    NumericVector optim_jobs_dev_995;
    NumericVector optim_jsize_dev_995;
    NumericVector optim_jsizeb_dev_995;
    NumericVector optim_jsizec_dev_995;
    NumericVector optim_jrepst_dev_995;
    NumericVector optim_jmatst_dev_995;
    
    NumericVector optim_indcova_995;
    NumericVector optim_indcovb_995;
    NumericVector optim_indcovc_995;
    
    // Vectors for ESS_trait_axis
    IntegerVector ESS_variant = {1, 2};
    
    StringVector ESS_stage3 (2, NA_STRING);
    StringVector ESS_stage2 (2, NA_STRING);
    StringVector ESS_stage1 (2, NA_STRING);
    IntegerVector ESS_age3 (2, NA_INTEGER);
    IntegerVector ESS_age2 (2, NA_INTEGER);
    StringVector ESS_eststage3 (2, NA_STRING);
    StringVector ESS_eststage2 (2, NA_STRING);
    StringVector ESS_eststage1 (2, NA_STRING);
    IntegerVector ESS_estage3 (2, NA_INTEGER);
    IntegerVector ESS_estage2 (2, NA_INTEGER);
    IntegerVector ESS_convtype (2, NA_INTEGER);
    IntegerVector ESS_convtype_t12 (2, NA_INTEGER);
    StringVector ESS_year2 (2, NA_STRING);
    IntegerVector ESS_mpm_altered (2, NA_INTEGER);
    IntegerVector ESS_vrm_altered (2, NA_INTEGER);
    
    NumericVector ESS_givenrate (2, NA_REAL);
    NumericVector ESS_offset (2, NA_REAL);
    NumericVector ESS_multiplier (2, NA_REAL);
    
    NumericVector ESS_surv_dev (2, NA_REAL);
    NumericVector ESS_obs_dev (2, NA_REAL);
    NumericVector ESS_size_dev (2, NA_REAL);
    NumericVector ESS_sizeb_dev (2, NA_REAL);
    NumericVector ESS_sizec_dev (2, NA_REAL);
    NumericVector ESS_repst_dev (2, NA_REAL);
    NumericVector ESS_fec_dev (2, NA_REAL);
    
    NumericVector ESS_jsurv_dev (2, NA_REAL);
    NumericVector ESS_jobs_dev (2, NA_REAL);
    NumericVector ESS_jsize_dev (2, NA_REAL);
    NumericVector ESS_jsizeb_dev (2, NA_REAL);
    NumericVector ESS_jsizec_dev (2, NA_REAL);
    NumericVector ESS_jrepst_dev (2, NA_REAL);
    NumericVector ESS_jmatst_dev (2, NA_REAL);
    
    NumericVector ESS_indcova (2, NA_REAL);
    NumericVector ESS_indcovb (2, NA_REAL);
    NumericVector ESS_indcovc (2, NA_REAL);
    
    // Vectors supplied in ta_reassessed
    IntegerVector variant = as<IntegerVector>(ta_reassessed["variant"]);
    
    NumericVector givenrate = as<NumericVector>(ta_reassessed["givenrate"]);
    NumericVector offset = as<NumericVector>(ta_reassessed["offset"]);
    NumericVector multiplier = as<NumericVector>(ta_reassessed["multiplier"]);
    
    NumericVector surv_dev = as<NumericVector>(ta_reassessed["surv_dev"]);
    NumericVector obs_dev = as<NumericVector>(ta_reassessed["obs_dev"]);
    NumericVector size_dev = as<NumericVector>(ta_reassessed["size_dev"]);
    NumericVector sizeb_dev = as<NumericVector>(ta_reassessed["sizeb_dev"]);
    NumericVector sizec_dev = as<NumericVector>(ta_reassessed["sizec_dev"]);
    NumericVector repst_dev = as<NumericVector>(ta_reassessed["repst_dev"]);
    NumericVector fec_dev = as<NumericVector>(ta_reassessed["fec_dev"]);
    NumericVector jsurv_dev = as<NumericVector>(ta_reassessed["jsurv_dev"]);
    NumericVector jobs_dev = as<NumericVector>(ta_reassessed["jobs_dev"]);
    NumericVector jsize_dev = as<NumericVector>(ta_reassessed["jsize_dev"]);
    NumericVector jsizeb_dev = as<NumericVector>(ta_reassessed["jsizeb_dev"]);
    NumericVector jsizec_dev = as<NumericVector>(ta_reassessed["jsizec_dev"]);
    NumericVector jrepst_dev = as<NumericVector>(ta_reassessed["jrepst_dev"]);
    NumericVector jmatst_dev = as<NumericVector>(ta_reassessed["jmatst_dev"]);
    NumericVector indcova = as<NumericVector>(ta_reassessed["indcova"]);
    NumericVector indcovb = as<NumericVector>(ta_reassessed["indcovb"]);
    NumericVector indcovc = as<NumericVector>(ta_reassessed["indcovc"]);
    
    StringVector stage3 = as<StringVector>(ta_reassessed["stage3"]);
    StringVector stage2 = as<StringVector>(ta_reassessed["stage2"]);
    StringVector stage1 = as<StringVector>(ta_reassessed["stage1"]);
    IntegerVector age3 = as<IntegerVector>(ta_reassessed["age3"]);
    IntegerVector age2 = as<IntegerVector>(ta_reassessed["age2"]);
    StringVector eststage3 = as<StringVector>(ta_reassessed["eststage3"]);
    StringVector eststage2 = as<StringVector>(ta_reassessed["eststage2"]);
    StringVector eststage1 = as<StringVector>(ta_reassessed["eststage1"]);
    IntegerVector estage3 = as<IntegerVector>(ta_reassessed["estage3"]);
    IntegerVector estage2 = as<IntegerVector>(ta_reassessed["estage2"]);
    IntegerVector convtype = as<IntegerVector>(ta_reassessed["convtype"]);
    IntegerVector convtype_t12 = as<IntegerVector>(ta_reassessed["convtype_t12"]);
    StringVector year2 = as<StringVector>(ta_reassessed["year2"]);
    IntegerVector mpm_altered = as<IntegerVector>(ta_reassessed["mpm_altered"]);
    IntegerVector vrm_altered = as<IntegerVector>(ta_reassessed["vrm_altered"]);
    
    NumericVector givenrate_noNA = na_omit(givenrate);
    NumericVector offset_noNA = na_omit(offset);
    NumericVector multiplier_noNA = na_omit(multiplier);
    NumericVector surv_dev_noNA = na_omit(surv_dev);
    NumericVector obs_dev_noNA = na_omit(obs_dev);
    NumericVector size_dev_noNA = na_omit(size_dev);
    NumericVector sizeb_dev_noNA = na_omit(sizeb_dev);
    NumericVector sizec_dev_noNA = na_omit(sizec_dev);
    NumericVector repst_dev_noNA = na_omit(repst_dev);
    NumericVector fec_dev_noNA = na_omit(fec_dev);
    NumericVector jsurv_dev_noNA = na_omit(jsurv_dev);
    NumericVector jobs_dev_noNA = na_omit(jobs_dev);
    NumericVector jsize_dev_noNA = na_omit(jsize_dev);
    NumericVector jsizeb_dev_noNA = na_omit(jsizeb_dev);
    NumericVector jsizec_dev_noNA = na_omit(jsizec_dev);
    NumericVector jrepst_dev_noNA = na_omit(jrepst_dev);
    NumericVector jmatst_dev_noNA = na_omit(jmatst_dev);
    
    NumericVector indcova_noNA = na_omit(indcova);
    NumericVector indcovb_noNA = na_omit(indcovb);
    NumericVector indcovc_noNA = na_omit(indcovc);
    
    int var1_length {0};
    
    for (int i = 0; i < static_cast<int>(variant.length()); i++) {
      if (variant(i) == 1) {
        var1_length++;
      }
    }
    IntegerVector var1_bounds (var1_length);
    int var1_bounds_counter {0};
    for (int i = 0; i < static_cast<int>(variant.length()); i++) {
      if (variant(i) == 1) {
        var1_bounds(var1_bounds_counter) = i;
        var1_bounds_counter++;
      }
    }
    
    if (var1_length == 0) {
      throw Rcpp::exception("Cannot locate variant 1. Cannot determine variant dimensions.", false);
    }
    
    double givenrate_min {0.};
    double givenrate_max {0.};
    double offset_min {0.};
    double offset_max {0.};
    double multiplier_min {0.};
    double multiplier_max {0.};
    
    double surv_dev_min {0.};
    double surv_dev_max {0.};
    double obs_dev_min {0.};
    double obs_dev_max {0.};
    double size_dev_min {0.};
    double size_dev_max {0.};
    double sizeb_dev_min {0.};
    double sizeb_dev_max {0.};
    double sizec_dev_min {0.};
    double sizec_dev_max {0.};
    double repst_dev_min {0.};
    double repst_dev_max {0.};
    double fec_dev_min {0.};
    double fec_dev_max {0.};
    
    double jsurv_dev_min {0.};
    double jsurv_dev_max {0.};
    double jobs_dev_min {0.};
    double jobs_dev_max {0.};
    double jsize_dev_min {0.};
    double jsize_dev_max {0.};
    double jsizeb_dev_min {0.};
    double jsizeb_dev_max {0.};
    double jsizec_dev_min {0.};
    double jsizec_dev_max {0.};
    double jrepst_dev_min {0.};
    double jrepst_dev_max {0.};
    double jmatst_dev_min {0.};
    double jmatst_dev_max {0.};
    
    double indcova_min {0.};
    double indcova_max {0.};
    double indcovb_min {0.};
    double indcovb_max {0.};
    double indcovc_min {0.};
    double indcovc_max {0.};
    
    bool givenrate_flipped {false};
    bool offset_flipped {false};
    bool multiplier_flipped {false};
    bool surv_dev_flipped {false};
    bool obs_dev_flipped {false};
    bool size_dev_flipped {false};
    bool sizeb_dev_flipped {false};
    bool sizec_dev_flipped {false};
    bool repst_dev_flipped {false};
    bool fec_dev_flipped {false};
    bool jsurv_dev_flipped {false};
    bool jobs_dev_flipped {false};
    bool jsize_dev_flipped {false};
    bool jsizeb_dev_flipped {false};
    bool jsizec_dev_flipped {false};
    bool jrepst_dev_flipped {false};
    bool jmatst_dev_flipped {false};
    bool indcova_flipped {false};
    bool indcovb_flipped {false};
    bool indcovc_flipped {false};
    
    if (static_cast<int>(givenrate_noNA.length()) > 0) {
      givenrate_min = min(givenrate_noNA);
      givenrate_max = max(givenrate_noNA);
      
      if (givenrate_min < 0. && givenrate_max > 0.) { // Must not push values of 0 below 0
        givenrate_flipped = true;
        flipped_traits(0) = 1;
      }
      
      unsigned int givenrate_min_pos = which_min(givenrate_noNA);
      unsigned int givenrate_max_pos = which_max(givenrate_noNA);
      
      if (givenrate_min_pos < givenrate_max_pos) {
        ESS_givenrate(0) = givenrate_min;
        ESS_givenrate(1) = givenrate_max;
      } else {
        ESS_givenrate(0) = givenrate_max;
        ESS_givenrate(1) = givenrate_min;
      }
    }
    
    if (static_cast<int>(offset_noNA.length()) > 0) {
      offset_min = min(offset_noNA);
      offset_max = max(offset_noNA);
      
      if (offset_min <= 0. && offset_max >= 0.) {
        offset_flipped = true;
        flipped_traits(1) = 1;
      }
      
      unsigned int offset_min_pos = which_min(offset_noNA);
      unsigned int offset_max_pos = which_max(offset_noNA);
      
      if (offset_min_pos < offset_max_pos) {
        ESS_offset(0) = offset_min;
        ESS_offset(1) = offset_max;
      } else {
        ESS_offset(0) = offset_max;
        ESS_offset(1) = offset_min;
      }
    }
    
    if (static_cast<int>(multiplier_noNA.length()) > 0) {
      multiplier_min = min(multiplier_noNA);
      multiplier_max = max(multiplier_noNA);
      
      if (multiplier_min < 0. && multiplier_max > 0.) { // Must not push values of 0 below 0
        multiplier_flipped = true;
        flipped_traits(2) = 1;
      }
      
      unsigned int multiplier_min_pos = which_min(multiplier_noNA);
      unsigned int multiplier_max_pos = which_max(multiplier_noNA);
      
      if (multiplier_min_pos < multiplier_max_pos) {
        ESS_multiplier(0) = multiplier_min;
        ESS_multiplier(1) = multiplier_max;
      } else {
        ESS_multiplier(0) = multiplier_max;
        ESS_multiplier(1) = multiplier_min;
      }
    }
    
    if (static_cast<int>(surv_dev_noNA.length()) > 0) {
      surv_dev_min = min(surv_dev_noNA);
      surv_dev_max = max(surv_dev_noNA);
      
      unsigned int surv_dev_min_pos = which_min(surv_dev_noNA);
      unsigned int surv_dev_max_pos = which_max(surv_dev_noNA);
      
      if (surv_dev_min <= 0. && surv_dev_max >= 0.) {
        surv_dev_flipped = true;
        flipped_traits(3) = 1;
      }
      
      if (surv_dev_min_pos < surv_dev_max_pos) {
        ESS_surv_dev(0) = surv_dev_min;
        ESS_surv_dev(1) = surv_dev_max;
      } else {
        ESS_surv_dev(0) = surv_dev_max;
        ESS_surv_dev(1) = surv_dev_min;
      }
    }
    
    if (static_cast<int>(obs_dev_noNA.length()) > 0) {
      obs_dev_min = min(obs_dev_noNA);
      obs_dev_max = max(obs_dev_noNA);
      
      if (obs_dev_min <= 0. && obs_dev_max >= 0.) {
        obs_dev_flipped = true;
        flipped_traits(4) = 1;
      }
      
      unsigned int obs_dev_min_pos = which_min(obs_dev_noNA);
      unsigned int obs_dev_max_pos = which_max(obs_dev_noNA);
      
      if (obs_dev_min_pos < obs_dev_max_pos) {
        ESS_obs_dev(0) = obs_dev_min;
        ESS_obs_dev(1) = obs_dev_max;
      } else {
        ESS_obs_dev(0) = obs_dev_max;
        ESS_obs_dev(1) = obs_dev_min;
      }
    }
    
    
    if (static_cast<int>(size_dev_noNA.length()) > 0) {
      size_dev_min = min(size_dev_noNA);
      size_dev_max = max(size_dev_noNA);
      
      if (size_dev_min <= 0. && size_dev_max >= 0.) {
        size_dev_flipped = true;
        flipped_traits(5) = 1;
      }
      
      unsigned int size_dev_min_pos = which_min(size_dev_noNA);
      unsigned int size_dev_max_pos = which_max(size_dev_noNA);
      
      if (size_dev_min_pos < size_dev_max_pos) {
        ESS_size_dev(0) = size_dev_min;
        ESS_size_dev(1) = size_dev_max;
      } else {
        ESS_size_dev(0) = size_dev_max;
        ESS_size_dev(1) = size_dev_min;
      }
    }
    
    if (static_cast<int>(sizeb_dev_noNA.length()) > 0) {
      sizeb_dev_min = min(sizeb_dev_noNA);
      sizeb_dev_max = max(sizeb_dev_noNA);
      
      if (sizeb_dev_min <= 0. && sizeb_dev_max >= 0.) {
        sizeb_dev_flipped = true;
        flipped_traits(6) = 1;
      }
      
      unsigned int sizeb_dev_min_pos = which_min(sizeb_dev_noNA);
      unsigned int sizeb_dev_max_pos = which_max(sizeb_dev_noNA);
      
      if (sizeb_dev_min_pos < sizeb_dev_max_pos) {
        ESS_sizeb_dev(0) = sizeb_dev_min;
        ESS_sizeb_dev(1) = sizeb_dev_max;
      } else {
        ESS_sizeb_dev(0) = sizeb_dev_max;
        ESS_sizeb_dev(1) = sizeb_dev_min;
      }
    }
    
    if (static_cast<int>(sizec_dev_noNA.length()) > 0) {
      sizec_dev_min = min(sizec_dev_noNA);
      sizec_dev_max = max(sizec_dev_noNA);
      
      if (sizec_dev_min <= 0. && sizec_dev_max >= 0.) {
        sizec_dev_flipped = true;
        flipped_traits(7) = 1;
      }
      
      unsigned int sizec_dev_min_pos = which_min(sizec_dev_noNA);
      unsigned int sizec_dev_max_pos = which_max(sizec_dev_noNA);
      
      if (sizec_dev_min_pos < sizec_dev_max_pos) {
        ESS_sizec_dev(0) = sizec_dev_min;
        ESS_sizec_dev(1) = sizec_dev_max;
      } else {
        ESS_sizec_dev(0) = sizec_dev_max;
        ESS_sizec_dev(1) = sizec_dev_min;
      }
    }
    
    if (static_cast<int>(repst_dev_noNA.length()) > 0) {
      repst_dev_min = min(repst_dev_noNA);
      repst_dev_max = max(repst_dev_noNA);
      
      if (repst_dev_min <= 0. && repst_dev_max >= 0.) {
        repst_dev_flipped = true;
        flipped_traits(8) = 1;
      }
      
      unsigned int repst_dev_min_pos = which_min(repst_dev_noNA);
      unsigned int repst_dev_max_pos = which_max(repst_dev_noNA);
      
      if (repst_dev_min_pos < repst_dev_max_pos) {
        ESS_repst_dev(0) = repst_dev_min;
        ESS_repst_dev(1) = repst_dev_max;
      } else {
        ESS_repst_dev(0) = repst_dev_max;
        ESS_repst_dev(1) = repst_dev_min;
      }
    }
    
    if (static_cast<int>(fec_dev_noNA.length()) > 0) {
      fec_dev_min = min(fec_dev_noNA);
      fec_dev_max = max(fec_dev_noNA);
      
      if (fec_dev_min <= 0. && fec_dev_max >= 0.) {
        fec_dev_flipped = true;
        flipped_traits(9) = 1;
      }
      
      unsigned int fec_dev_min_pos = which_min(fec_dev_noNA);
      unsigned int fec_dev_max_pos = which_max(fec_dev_noNA);
      
      if (fec_dev_min_pos < fec_dev_max_pos) {
        ESS_fec_dev(0) = fec_dev_min;
        ESS_fec_dev(1) = fec_dev_max;
      } else {
        ESS_fec_dev(0) = fec_dev_max;
        ESS_fec_dev(1) = fec_dev_min;
      }
    }
    
    if (static_cast<int>(jsurv_dev_noNA.length()) > 0) {
      jsurv_dev_min = min(jsurv_dev_noNA);
      jsurv_dev_max = max(jsurv_dev_noNA);
      
      if (jsurv_dev_min <= 0. && jsurv_dev_max >= 0.) {
        jsurv_dev_flipped = true;
        flipped_traits(10) = 1;
      }
      
      unsigned int jsurv_dev_min_pos = which_min(jsurv_dev_noNA);
      unsigned int jsurv_dev_max_pos = which_max(jsurv_dev_noNA);
      
      if (jsurv_dev_min_pos < jsurv_dev_max_pos) {
        ESS_jsurv_dev(0) = jsurv_dev_min;
        ESS_jsurv_dev(1) = jsurv_dev_max;
      } else {
        ESS_jsurv_dev(0) = jsurv_dev_max;
        ESS_jsurv_dev(1) = jsurv_dev_min;
      }
    }
    
    if (static_cast<int>(jobs_dev_noNA.length()) > 0) {
      jobs_dev_min = min(jobs_dev_noNA);
      jobs_dev_max = max(jobs_dev_noNA);
      
      if (jobs_dev_min <= 0. && jobs_dev_max >= 0.) {
        jobs_dev_flipped = true;
        flipped_traits(11) = 1;
      }
      
      unsigned int jobs_dev_min_pos = which_min(jobs_dev_noNA);
      unsigned int jobs_dev_max_pos = which_max(jobs_dev_noNA);
      
      if (jobs_dev_min_pos < jobs_dev_max_pos) {
        ESS_jobs_dev(0) = jobs_dev_min;
        ESS_jobs_dev(1) = jobs_dev_max;
      } else {
        ESS_jobs_dev(0) = jobs_dev_max;
        ESS_jobs_dev(1) = jobs_dev_min;
      }
    }
    
    if (static_cast<int>(jsize_dev_noNA.length()) > 0) {
      jsize_dev_min = min(jsize_dev_noNA);
      jsize_dev_max = max(jsize_dev_noNA);
      
      if (jsize_dev_min <= 0. && jsize_dev_max >= 0.) {
        jsize_dev_flipped = true;
        flipped_traits(12) = 1;
      }
      
      unsigned int jsize_dev_min_pos = which_min(jsize_dev_noNA);
      unsigned int jsize_dev_max_pos = which_max(jsize_dev_noNA);
      
      if (jsize_dev_min_pos < jsize_dev_max_pos) {
        ESS_jsize_dev(0) = jsize_dev_min;
        ESS_jsize_dev(1) = jsize_dev_max;
      } else {
        ESS_jsize_dev(0) = jsize_dev_max;
        ESS_jsize_dev(1) = jsize_dev_min;
      }
    }
    
    if (static_cast<int>(jsizeb_dev_noNA.length()) > 0) {
      jsizeb_dev_min = min(jsizeb_dev_noNA);
      jsizeb_dev_max = max(jsizeb_dev_noNA);
      
      if (jsizeb_dev_min <= 0. && jsizeb_dev_max >= 0.) {
        jsizeb_dev_flipped = true;
        flipped_traits(13) = 1;
      }
      
      unsigned int jsizeb_dev_min_pos = which_min(jsizeb_dev_noNA);
      unsigned int jsizeb_dev_max_pos = which_max(jsizeb_dev_noNA);
      
      if (jsizeb_dev_min_pos < jsizeb_dev_max_pos) {
        ESS_jsizeb_dev(0) = jsizeb_dev_min;
        ESS_jsizeb_dev(1) = jsizeb_dev_max;
      } else {
        ESS_jsizeb_dev(0) = jsizeb_dev_max;
        ESS_jsizeb_dev(1) = jsizeb_dev_min;
      }
    }
    
    if (static_cast<int>(jsizec_dev_noNA.length()) > 0) {
      jsizec_dev_min = min(jsizec_dev_noNA);
      jsizec_dev_max = max(jsizec_dev_noNA);
      
      if (jsizec_dev_min <= 0. && jsizec_dev_max >= 0.) {
        jsizec_dev_flipped = true;
        flipped_traits(14) = 1;
      }
      
      unsigned int jsizec_dev_min_pos = which_min(jsizec_dev_noNA);
      unsigned int jsizec_dev_max_pos = which_max(jsizec_dev_noNA);
      
      if (jsizec_dev_min_pos < jsizec_dev_max_pos) {
        ESS_jsizec_dev(0) = jsizec_dev_min;
        ESS_jsizec_dev(1) = jsizec_dev_max;
      } else {
        ESS_jsizec_dev(0) = jsizec_dev_max;
        ESS_jsizec_dev(1) = jsizec_dev_min;
      }
    }
    
    if (static_cast<int>(jrepst_dev_noNA.length()) > 0) {
      jrepst_dev_min = min(jrepst_dev_noNA);
      jrepst_dev_max = max(jrepst_dev_noNA);
      
      if (jrepst_dev_min <= 0. && jrepst_dev_max >= 0.) {
        jrepst_dev_flipped = true;
        flipped_traits(15) = 1;
      }
      
      unsigned int jrepst_dev_min_pos = which_min(jrepst_dev_noNA);
      unsigned int jrepst_dev_max_pos = which_max(jrepst_dev_noNA);
      
      if (jrepst_dev_min_pos < jrepst_dev_max_pos) {
        ESS_jrepst_dev(0) = jrepst_dev_min;
        ESS_jrepst_dev(1) = jrepst_dev_max;
      } else {
        ESS_jrepst_dev(0) = jrepst_dev_max;
        ESS_jrepst_dev(1) = jrepst_dev_min;
      }
    }
    
    if (static_cast<int>(jmatst_dev_noNA.length()) > 0) {
      jmatst_dev_min = min(jmatst_dev_noNA);
      jmatst_dev_max = max(jmatst_dev_noNA);
      
      if (jmatst_dev_min <= 0. && jmatst_dev_max >= 0.) {
        jmatst_dev_flipped = true;
        flipped_traits(16) = 1;
      }
      
      unsigned int jmatst_dev_min_pos = which_min(jmatst_dev_noNA);
      unsigned int jmatst_dev_max_pos = which_max(jmatst_dev_noNA);
      
      if (jmatst_dev_min_pos < jmatst_dev_max_pos) {
        ESS_jmatst_dev(0) = jmatst_dev_min;
        ESS_jmatst_dev(1) = jmatst_dev_max;
      } else {
        ESS_jmatst_dev(0) = jmatst_dev_max;
        ESS_jmatst_dev(1) = jmatst_dev_min;
      }
    }
    
    if (static_cast<int>(indcova_noNA.length()) > 0) {
      indcova_min = min(indcova_noNA);
      indcova_max = max(indcova_noNA);
      
      if (indcova_min <= 0. && indcova_max >= 0.) {
        indcova_flipped = true;
        flipped_traits(17) = 1;
      }
      
      unsigned int indcova_min_pos = which_min(indcova_noNA);
      unsigned int indcova_max_pos = which_max(indcova_noNA);
      
      if (indcova_min_pos < indcova_max_pos) {
        ESS_indcova(0) = indcova_min;
        ESS_indcova(1) = indcova_max;
      } else {
        ESS_indcova(0) = indcova_max;
        ESS_indcova(1) = indcova_min;
      }
    }
    
    if (static_cast<int>(indcovb_noNA.length()) > 0) {
      indcovb_min = min(indcovb_noNA);
      indcovb_max = max(indcovb_noNA);
      
      if (indcovb_min <= 0. && indcovb_max >= 0.) {
        indcovb_flipped = true;
        flipped_traits(18) = 1;
      }
      
      unsigned int indcovb_min_pos = which_min(indcovb_noNA);
      unsigned int indcovb_max_pos = which_max(indcovb_noNA);
      
      if (indcovb_min_pos < indcovb_max_pos) {
        ESS_indcovb(0) = indcovb_min;
        ESS_indcovb(1) = indcovb_max;
      } else {
        ESS_indcovb(0) = indcovb_max;
        ESS_indcovb(1) = indcovb_min;
      }
    }
    
    if (static_cast<int>(indcovc_noNA.length()) > 0) {
      indcovc_min = min(indcovc_noNA);
      indcovc_max = max(indcovc_noNA);
      
      if (indcovc_min <= 0. && indcovc_max >= 0.) {
        indcovc_flipped = true;
        flipped_traits(19) = 1;
      }
      
      unsigned int indcovc_min_pos = which_min(indcovc_noNA);
      unsigned int indcovc_max_pos = which_max(indcovc_noNA);
      
      if (indcovc_min_pos < indcovc_max_pos) {
        ESS_indcovc(0) = indcovc_min;
        ESS_indcovc(1) = indcovc_max;
      } else {
        ESS_indcovc(0) = indcovc_max;
        ESS_indcovc(1) = indcovc_min;
      }
    }
    
    
    int found_variables_all {0};
    
    arma::ivec mpm_altered_arma = as<arma::ivec>(mpm_altered);
    arma::uvec found_mpm_altered = find(mpm_altered_arma);
    int input_ta_length = static_cast<int>(stage3.length());
    
    StringVector core_stage_index (input_ta_length);
    if (static_cast<int>(found_mpm_altered.n_elem) > 0) {
      //Rcout << "using mpm_altered if-else route A" << endl;
      for (int i = 0; i < input_ta_length; i++) {
        String a3 = String(stage3(i));
        String a2 = String(stage2(i));
        String a1 = String(stage1(i));
        String ag2;
        if (IntegerVector::is_na(age2(i))) {
          ag2 = "0 ";
        } else {
          std::string ag2_conv = std::to_string(static_cast<int>(age2(i)));
          ag2 = String(ag2_conv);
        }
        if (a3 == "NA_STRING") a3 = "0 ";
        if (a2 == "NA_STRING") a2 = "0 ";
        if (a1 == "NA_STRING") a1 = "0 ";
        
        String new_string_code = a3;
        new_string_code += " ";
        new_string_code += a2;
        new_string_code += " ";
        new_string_code += a1;
        new_string_code += " ";
        new_string_code += ag2;
        
        core_stage_index(i) = new_string_code;
      }
    } else {
      //Rcout << "using mpm_altered if-else route B" << endl;
      for (int i = 0; i < input_ta_length; i++) {
        core_stage_index(i) = "1";
      }
    }
    
    //Rcout << "core_stage_index: " << core_stage_index << endl;
    
    StringVector unique_core_stages = unique(core_stage_index);
    int found_core_stage_indices = unique_core_stages.length();
    
    arma::mat ta_rows_per_change_per_variant (found_core_stage_indices, 20, fill::zeros); // rows = var_rows, cols = vital rates
    IntegerVector place_holder_for_mat (found_core_stage_indices, 0);
    
    StringVector new_stage3_found_variables (found_core_stage_indices);
    StringVector new_stage2_found_variables (found_core_stage_indices);
    StringVector new_stage1_found_variables (found_core_stage_indices);
    IntegerVector new_age3_found_variables (found_core_stage_indices);
    IntegerVector new_age2_found_variables (found_core_stage_indices);
    
    StringVector new_eststage3_found_variables (found_core_stage_indices);
    StringVector new_eststage2_found_variables (found_core_stage_indices);
    StringVector new_eststage1_found_variables (found_core_stage_indices);
    IntegerVector new_estage3_found_variables (found_core_stage_indices);
    IntegerVector new_estage2_found_variables (found_core_stage_indices);
    
    IntegerVector new_convtype_found_variables (found_core_stage_indices);
    IntegerVector new_convtype_t12_found_variables (found_core_stage_indices);
    StringVector new_year2_found_variables (found_core_stage_indices);
    IntegerVector new_mpm_altered_found_variables (found_core_stage_indices);
    IntegerVector new_vrm_altered_found_variables (found_core_stage_indices);
    
    IntegerVector found_core_stage_index_vector (input_ta_length);
    for (int i = 0; i < input_ta_length; i++) {
      for (int j = 0; j < found_core_stage_indices; j++) {
        if (core_stage_index(i) == unique_core_stages(j)) {
          new_stage3_found_variables(j) = stage3(i);
          new_stage2_found_variables(j) = stage2(i);
          new_stage1_found_variables(j) = stage1(i);
          new_age3_found_variables(j) = age3(i);
          new_age2_found_variables(j) = age2(i);
          
          new_eststage3_found_variables(j) = eststage3(i);
          new_eststage2_found_variables(j) = eststage2(i);
          new_eststage1_found_variables(j) = eststage1(i);
          new_estage3_found_variables(j) = estage3(i);
          new_estage2_found_variables(j) = estage2(i);
          
          new_convtype_found_variables(j) = convtype(i);
          new_convtype_t12_found_variables(j) = convtype_t12(i);
          new_year2_found_variables(j) = year2(i);
          new_mpm_altered_found_variables(j) = mpm_altered(i);
          new_vrm_altered_found_variables(j) = vrm_altered(i);
          
          found_core_stage_index_vector(i) = j + 1;
          place_holder_for_mat(j) = place_holder_for_mat(j) + 1;
        }
      }
    }
    
    // mpm-altered only
    if (givenrate_min != givenrate_max) {
      ESS_variable_traits(0) = found_core_stage_indices;
      found_variables_all = found_variables_all + found_core_stage_indices;
      
      for (int i = 0; i < found_core_stage_indices; i++) {
        ta_rows_per_change_per_variant(i, 0) = place_holder_for_mat(i);
      }
    }
    if (offset_min != offset_max) {
      ESS_variable_traits(1) = found_core_stage_indices;
      found_variables_all = found_variables_all + found_core_stage_indices;
      
      for (int i = 0; i < found_core_stage_indices; i++) {
        ta_rows_per_change_per_variant(i, 1) = place_holder_for_mat(i);
      }
    }
    if (multiplier_min != multiplier_max) {
      ESS_variable_traits(2) = found_core_stage_indices;
      found_variables_all = found_variables_all + found_core_stage_indices;
      
      for (int i = 0; i < found_core_stage_indices; i++) {
        ta_rows_per_change_per_variant(i, 2) = place_holder_for_mat(i);
      }
    }
    
    // vrm-altered only
    if (surv_dev_min != surv_dev_max) {
      ESS_variable_traits(3) = 1;
      found_variables_all++;
      
      ta_rows_per_change_per_variant(0, 3) = 1;
    }
    if (obs_dev_min != obs_dev_max) {
      ESS_variable_traits(4) = 1;
      found_variables_all++;
      
      ta_rows_per_change_per_variant(0, 4) = 1;
    }
    if (size_dev_min != size_dev_max) {
      ESS_variable_traits(5) = 1;
      found_variables_all++;
      
      ta_rows_per_change_per_variant(0, 5) = 1;
    }
    if (sizeb_dev_min != sizeb_dev_max) {
      ESS_variable_traits(6) = 1;
      found_variables_all++;
      
      ta_rows_per_change_per_variant(0, 6) = 1;
    }
    if (sizec_dev_min != sizec_dev_max) {
      ESS_variable_traits(7) = 1;
      found_variables_all++;
      
      ta_rows_per_change_per_variant(0, 7) = 1;
    }
    if (repst_dev_min != repst_dev_max) {
      ESS_variable_traits(8) = 1;
      found_variables_all++;
      
      ta_rows_per_change_per_variant(0, 8) = 1;
    }
    if (fec_dev_min != fec_dev_max) {
      ESS_variable_traits(9) = 1;
      found_variables_all++;
      
      ta_rows_per_change_per_variant(0, 9) = 1;
    }
    if (jsurv_dev_min != jsurv_dev_max) {
      ESS_variable_traits(10) = 1;
      found_variables_all++;
      
      ta_rows_per_change_per_variant(0, 10) = 1;
    }
    if (jobs_dev_min != jobs_dev_max) {
      ESS_variable_traits(11) = 1;
      found_variables_all++;
      
      ta_rows_per_change_per_variant(0, 11) = 1;
    }
    if (jsize_dev_min != jsize_dev_max) {
      ESS_variable_traits(12) = 1;
      found_variables_all++;
      
      ta_rows_per_change_per_variant(0, 12) = 1;
    }
    if (jsizeb_dev_min != jsizeb_dev_max) {
      ESS_variable_traits(13) = 1;
      found_variables_all++;
      
      ta_rows_per_change_per_variant(0, 13) = 1;
    }
    if (jsizec_dev_min != jsizec_dev_max) {
      ESS_variable_traits(14) = 1;
      found_variables_all++;
      
      ta_rows_per_change_per_variant(0, 14) = 1;
    }
    if (jrepst_dev_min != jrepst_dev_max) {
      ESS_variable_traits(15) = 1;
      found_variables_all++;
      
      ta_rows_per_change_per_variant(0, 15) = 1;
    }
    if (jmatst_dev_min != jmatst_dev_max) {
      ESS_variable_traits(16) = 1;
      found_variables_all++;
      
      ta_rows_per_change_per_variant(0, 16) = 1;
    }
    if (indcova_min != indcova_max) {
      ESS_variable_traits(17) = 1;
      found_variables_all++;
      
      ta_rows_per_change_per_variant(0, 17) = 1;
    }
    if (indcovb_min != indcovb_max) {
      ESS_variable_traits(18) = 1;
      found_variables_all++;
      
      ta_rows_per_change_per_variant(0, 18) = 1;
    }
    if (indcovc_min != indcovc_max) {
      ESS_variable_traits(19) = 1;
      found_variables_all++;
      
      ta_rows_per_change_per_variant(0, 19) = 1;
    }
    
    int data_frame_length = opt_res * var1_length;
    cloned_ta_reassess = clone(ta_reassessed);
    
    optim_variant = as<IntegerVector>(cloned_ta_reassess["variant"]);
    optim_stage3 = as<CharacterVector>(cloned_ta_reassess["stage3"]);
    optim_stage2 = as<CharacterVector>(cloned_ta_reassess["stage2"]);
    optim_stage1 = as<CharacterVector>(cloned_ta_reassess["stage1"]);
    optim_age3 = as<IntegerVector>(cloned_ta_reassess["age3"]);
    optim_age2 = as<IntegerVector>(cloned_ta_reassess["age2"]);
    optim_eststage3 = as<CharacterVector>(cloned_ta_reassess["eststage3"]);
    optim_eststage2 = as<CharacterVector>(cloned_ta_reassess["eststage2"]);
    optim_eststage1 = as<CharacterVector>(cloned_ta_reassess["eststage1"]);
    optim_estage3 = as<IntegerVector>(cloned_ta_reassess["estage3"]);
    optim_estage2 = as<IntegerVector>(cloned_ta_reassess["estage2"]);
    optim_convtype = as<IntegerVector>(cloned_ta_reassess["convtype"]);
    optim_convtype_t12 = as<IntegerVector>(cloned_ta_reassess["convtype_t12"]);
    optim_year2 = as<CharacterVector>(cloned_ta_reassess["year2"]);
    optim_mpm_altered = as<IntegerVector>(cloned_ta_reassess["mpm_altered"]);
    optim_vrm_altered = as<IntegerVector>(cloned_ta_reassess["vrm_altered"]);
    
    opt_res = static_cast<int>(optim_stage3.length());
    
    for (int i = 0; i < 2; i++) {
      ESS_stage3(i) = stage3(0);
      ESS_stage2(i) = stage2(0);
      ESS_stage1(i) = stage1(0);
      ESS_age3(i) = age3(0);
      ESS_age2(i) = age2(0);
      ESS_eststage3(i) = eststage3(0);
      ESS_eststage2(i) = eststage2(0);
      ESS_eststage1(i) = eststage1(0);
      ESS_estage3(i) = estage3(0);
      ESS_estage2(i) = estage2(0);
      ESS_convtype(i) = convtype(0);
      ESS_convtype_t12(i) = convtype_t12(0);
      ESS_year2(i) = year2(0);
      ESS_mpm_altered(i) = mpm_altered(0);
      ESS_vrm_altered(i) = vrm_altered(0);
    }
    
    // Establish core values in variable vs. constant traits
    optim_givenrate = as<NumericVector>(cloned_ta_reassess["givenrate"]);
    optim_offset = as<NumericVector>(cloned_ta_reassess["offset"]);
    optim_multiplier = as<NumericVector>(cloned_ta_reassess["multiplier"]);
    optim_surv_dev = as<NumericVector>(cloned_ta_reassess["surv_dev"]);
    optim_obs_dev = as<NumericVector>(cloned_ta_reassess["obs_dev"]);
    optim_size_dev = as<NumericVector>(cloned_ta_reassess["size_dev"]);
    optim_sizeb_dev = as<NumericVector>(cloned_ta_reassess["sizeb_dev"]);
    optim_sizec_dev = as<NumericVector>(cloned_ta_reassess["sizec_dev"]);
    optim_repst_dev = as<NumericVector>(cloned_ta_reassess["repst_dev"]);
    optim_fec_dev = as<NumericVector>(cloned_ta_reassess["fec_dev"]);
    optim_jsurv_dev = as<NumericVector>(cloned_ta_reassess["jsurv_dev"]);
    optim_jobs_dev = as<NumericVector>(cloned_ta_reassess["jobs_dev"]);
    optim_jsize_dev = as<NumericVector>(cloned_ta_reassess["jsize_dev"]);
    optim_jsizeb_dev = as<NumericVector>(cloned_ta_reassess["jsizeb_dev"]);
    optim_jsizec_dev = as<NumericVector>(cloned_ta_reassess["jsizec_dev"]);
    optim_jrepst_dev = as<NumericVector>(cloned_ta_reassess["jrepst_dev"]);
    optim_jmatst_dev = as<NumericVector>(cloned_ta_reassess["jmatst_dev"]);
    optim_indcova = as<NumericVector>(cloned_ta_reassess["indcova"]);
    optim_indcovb = as<NumericVector>(cloned_ta_reassess["indcovb"]);
    optim_indcovc = as<NumericVector>(cloned_ta_reassess["indcovc"]);
    
    optim_givenrate_995 = clone(optim_givenrate);
    optim_offset_995 = clone(optim_offset);
    optim_multiplier_995 = clone(optim_multiplier);
    optim_surv_dev_995 = clone(optim_surv_dev);
    optim_obs_dev_995 = clone(optim_obs_dev);
    optim_size_dev_995 = clone(optim_size_dev);
    optim_sizeb_dev_995 = clone(optim_sizeb_dev);
    optim_sizec_dev_995 = clone(optim_sizec_dev);
    optim_repst_dev_995 = clone(optim_repst_dev);
    optim_fec_dev_995 = clone(optim_fec_dev);
    optim_jsurv_dev_995 = clone(optim_jsurv_dev);
    optim_jobs_dev_995 = clone(optim_jobs_dev);
    optim_jsize_dev_995 = clone(optim_jsize_dev);
    optim_jsizeb_dev_995 = clone(optim_jsizeb_dev);
    optim_jsizec_dev_995 = clone(optim_jsizec_dev);
    optim_jrepst_dev_995 = clone(optim_jrepst_dev);
    optim_jmatst_dev_995 = clone(optim_jmatst_dev);
    optim_indcova_995 = clone(optim_indcova);
    optim_indcovb_995 = clone(optim_indcovb);
    optim_indcovc_995 = clone(optim_indcovc);
    
    int og995_length = static_cast<int>(optim_givenrate_995.length());
    
    if (ESS_variable_traits(0) > 0) {
      for (int i = 0; i < og995_length; i++) {
        optim_givenrate_995(i) = elast_value(optim_givenrate(i), elast_multiplier, givenrate_flipped,
          optim_givenrate);
      }
    }
    if (ESS_variable_traits(1) > 0) {
      for (int i = 0; i < og995_length; i++) {
        optim_offset_995(i) = elast_value(optim_offset(i), elast_multiplier, offset_flipped,
          optim_offset);
      }
    }
    if (ESS_variable_traits(2) > 0) {
      for (int i = 0; i < og995_length; i++) {
        optim_multiplier_995(i) = elast_value(optim_multiplier(i), elast_multiplier, multiplier_flipped,
          optim_multiplier);
      }
    }
    if (ESS_variable_traits(3) > 0) {
      for (int i = 0; i < og995_length; i++) {
        optim_surv_dev_995(i) = elast_value(optim_surv_dev(i), elast_multiplier, surv_dev_flipped,
          optim_surv_dev);
      }
    }
    if (ESS_variable_traits(4) > 0) {
      for (int i = 0; i < og995_length; i++) {
        optim_obs_dev_995(i) = elast_value(optim_obs_dev(i), elast_multiplier, obs_dev_flipped,
          optim_obs_dev);
      }
    }
    if (ESS_variable_traits(5) > 0) {
      for (int i = 0; i < og995_length; i++) {
        optim_size_dev_995(i) = elast_value(optim_size_dev(i), elast_multiplier, size_dev_flipped,
          optim_size_dev);
      }
    }
    if (ESS_variable_traits(6) > 0) {
      for (int i = 0; i < og995_length; i++) {
        optim_sizeb_dev_995(i) = elast_value(optim_sizeb_dev(i), elast_multiplier, sizeb_dev_flipped,
          optim_sizeb_dev);
      }
    }
    if (ESS_variable_traits(7) > 0) {
      for (int i = 0; i < og995_length; i++) {
        optim_sizec_dev_995(i) = elast_value(optim_sizec_dev(i), elast_multiplier, sizec_dev_flipped,
          optim_sizec_dev);
      }
    }
    if (ESS_variable_traits(8) > 0) {
      for (int i = 0; i < og995_length; i++) {
        optim_repst_dev_995(i) = elast_value(optim_repst_dev(i), elast_multiplier, repst_dev_flipped,
          optim_repst_dev);
      }
    }
    if (ESS_variable_traits(9) > 0) {
      for (int i = 0; i < og995_length; i++) {
        optim_fec_dev_995(i) = elast_value(optim_fec_dev(i), elast_multiplier, fec_dev_flipped,
          optim_fec_dev);
      }
    }
    if (ESS_variable_traits(10) > 0) {
      for (int i = 0; i < og995_length; i++) {
        optim_jsurv_dev_995(i) = elast_value(optim_jsurv_dev(i), elast_multiplier, jsurv_dev_flipped,
          optim_jsurv_dev);
      }
    }
    if (ESS_variable_traits(11) > 0) {
      for (int i = 0; i < og995_length; i++) {
        optim_jobs_dev_995(i) = elast_value(optim_jobs_dev(i), elast_multiplier, jobs_dev_flipped,
          optim_jobs_dev);
      }
    }
    if (ESS_variable_traits(12) > 0) {
      for (int i = 0; i < og995_length; i++) {
        optim_jsize_dev_995(i) = elast_value(optim_jsize_dev(i), elast_multiplier, jsize_dev_flipped,
          optim_jsize_dev);
      }
    }
    if (ESS_variable_traits(13) > 0) {
      for (int i = 0; i < og995_length; i++) {
        optim_jsizeb_dev_995(i) = elast_value(optim_jsizeb_dev(i), elast_multiplier, jsizeb_dev_flipped,
          optim_jsizeb_dev);
      }
    }
    if (ESS_variable_traits(14) > 0) {
      for (int i = 0; i < og995_length; i++) {
        optim_jsizec_dev_995(i) = elast_value(optim_jsizec_dev(i), elast_multiplier, jsizec_dev_flipped,
          optim_jsizec_dev);
      }
    }
    if (ESS_variable_traits(15) > 0) {
      for (int i = 0; i < og995_length; i++) {
        optim_jrepst_dev_995(i) = elast_value(optim_jrepst_dev(i), elast_multiplier, jrepst_dev_flipped,
          optim_jrepst_dev);
      }
    }
    if (ESS_variable_traits(16) > 0) {
      for (int i = 0; i < og995_length; i++) {
        optim_jmatst_dev_995(i) = elast_value(optim_jmatst_dev(i), elast_multiplier, jmatst_dev_flipped,
          optim_jmatst_dev);
      }
    }
    if (ESS_variable_traits(17) > 0) {
      for (int i = 0; i < og995_length; i++) {
        optim_indcova_995(i) = elast_value(optim_indcova(i), elast_multiplier, indcova_flipped,
          optim_indcova);
      }
    }
    if (ESS_variable_traits(18) > 0) {
      for (int i = 0; i < og995_length; i++) {
        optim_indcovb_995(i) = elast_value(optim_indcovb(i), elast_multiplier, indcovb_flipped,
          optim_indcovb);
      }
    }
    if (ESS_variable_traits(19) > 0) {
      for (int i = 0; i < og995_length; i++) {
        optim_indcovc_995(i) = elast_value(optim_indcovc(i), elast_multiplier, indcovc_flipped,
          optim_indcovc);
      }
    }
    
    optim_variant_995 = clone(optim_variant);
    
    optim_stage3_995 = clone(optim_stage3);
    optim_stage2_995 = clone(optim_stage2);
    optim_stage1_995 = clone(optim_stage1);
    optim_age3_995 = clone(optim_age3);
    optim_age2_995 = clone(optim_age2);
    optim_eststage3_995 = clone(optim_eststage3);
    optim_eststage2_995 = clone(optim_eststage2);
    optim_eststage1_995 = clone(optim_eststage1);
    optim_estage3_995 = clone(optim_estage3);
    optim_estage2_995 = clone(optim_estage2);
    optim_convtype_995 = clone(optim_convtype);
    optim_convtype_t12_995 = clone(optim_convtype_t12);
    optim_year2_995 = clone(optim_year2);
    optim_mpm_altered_995 = clone(optim_mpm_altered);
    optim_vrm_altered_995 = clone(optim_vrm_altered);
    
    List output (36);
    
    output(0) = optim_variant;
    output(1) = optim_stage3;
    output(2) = optim_stage2;
    output(3) = optim_stage1;
    output(4) = optim_age3;
    output(5) = optim_age2;
    output(6) = optim_eststage3;
    output(7) = optim_eststage2;
    output(8) = optim_eststage1;
    output(9) = optim_estage3;
    output(10) = optim_estage2;
    output(11) = optim_givenrate;
    output(12) = optim_offset;
    output(13) = optim_multiplier;
    output(14) = optim_convtype;
    output(15) = optim_convtype_t12;
    output(16) = optim_surv_dev;
    output(17) = optim_obs_dev;
    output(18) = optim_size_dev;
    output(19) = optim_sizeb_dev;
    output(20) = optim_sizec_dev;
    output(21) = optim_repst_dev;
    output(22) = optim_fec_dev;
    output(23) = optim_jsurv_dev;
    output(24) = optim_jobs_dev;
    output(25) = optim_jsize_dev;
    output(26) = optim_jsizeb_dev;
    output(27) = optim_jsizec_dev;
    output(28) = optim_jrepst_dev;
    output(29) = optim_jmatst_dev;
    output(30) = optim_indcova;
    output(31) = optim_indcovb;
    output(32) = optim_indcovc;
    output(33) = optim_year2;
    output(34) = optim_mpm_altered;
    output(35) = optim_vrm_altered;
    
    CharacterVector ta_names = as<CharacterVector>(ta_reassessed.attr("names"));
    output.attr("names") = clone(ta_names);
    output.attr("class") = "data.frame";
    output.attr("row.names") = Rcpp::IntegerVector::create(NA_INTEGER, data_frame_length);
    
    optim_ta = output;
    
    List output_995 (36);
    
    output_995(0) = optim_variant_995;
    output_995(1) = optim_stage3_995;
    output_995(2) = optim_stage2_995;
    output_995(3) = optim_stage1_995;
    output_995(4) = optim_age3_995;
    output_995(5) = optim_age2_995;
    output_995(6) = optim_eststage3_995;
    output_995(7) = optim_eststage2_995;
    output_995(8) = optim_eststage1_995;
    output_995(9) = optim_estage3_995;
    output_995(10) = optim_estage2_995;
    output_995(11) = optim_givenrate_995;
    output_995(12) = optim_offset_995;
    output_995(13) = optim_multiplier_995;
    output_995(14) = optim_convtype_995;
    output_995(15) = optim_convtype_t12_995;
    output_995(16) = optim_surv_dev_995;
    output_995(17) = optim_obs_dev_995;
    output_995(18) = optim_size_dev_995;
    output_995(19) = optim_sizeb_dev_995;
    output_995(20) = optim_sizec_dev_995;
    output_995(21) = optim_repst_dev_995;
    output_995(22) = optim_fec_dev_995;
    output_995(23) = optim_jsurv_dev_995;
    output_995(24) = optim_jobs_dev_995;
    output_995(25) = optim_jsize_dev_995;
    output_995(26) = optim_jsizeb_dev_995;
    output_995(27) = optim_jsizec_dev_995;
    output_995(28) = optim_jrepst_dev_995;
    output_995(29) = optim_jmatst_dev_995;
    output_995(30) = optim_indcova_995;
    output_995(31) = optim_indcovb_995;
    output_995(32) = optim_indcovc_995;
    output_995(33) = optim_year2_995;
    output_995(34) = optim_mpm_altered_995;
    output_995(35) = optim_vrm_altered_995;
    
    output_995.attr("names") = clone(ta_names);
    output_995.attr("class") = "data.frame";
    output_995.attr("row.names") = Rcpp::IntegerVector::create(NA_INTEGER, data_frame_length);
    
    optim_ta_995 = output_995;
    
    List output_ESS (36);
    
    output_ESS(0) = ESS_variant;
    output_ESS(1) = ESS_stage3;
    output_ESS(2) = ESS_stage2;
    output_ESS(3) = ESS_stage1;
    output_ESS(4) = ESS_age3;
    output_ESS(5) = ESS_age2;
    output_ESS(6) = ESS_eststage3;
    output_ESS(7) = ESS_eststage2;
    output_ESS(8) = ESS_eststage1;
    output_ESS(9) = ESS_estage3;
    output_ESS(10) = ESS_estage2;
    output_ESS(11) = ESS_givenrate;
    output_ESS(12) = ESS_offset;
    output_ESS(13) = ESS_multiplier;
    output_ESS(14) = ESS_convtype;
    output_ESS(15) = ESS_convtype_t12;
    output_ESS(16) = ESS_surv_dev;
    output_ESS(17) = ESS_obs_dev;
    output_ESS(18) = ESS_size_dev;
    output_ESS(19) = ESS_sizeb_dev;
    output_ESS(20) = ESS_sizec_dev;
    output_ESS(21) = ESS_repst_dev;
    output_ESS(22) = ESS_fec_dev;
    output_ESS(23) = ESS_jsurv_dev;
    output_ESS(24) = ESS_jobs_dev;
    output_ESS(25) = ESS_jsize_dev;
    output_ESS(26) = ESS_jsizeb_dev;
    output_ESS(27) = ESS_jsizec_dev;
    output_ESS(28) = ESS_jrepst_dev;
    output_ESS(29) = ESS_jmatst_dev;
    output_ESS(30) = ESS_indcova;
    output_ESS(31) = ESS_indcovb;
    output_ESS(32) = ESS_indcovc;
    output_ESS(33) = ESS_year2;
    output_ESS(34) = ESS_mpm_altered;
    output_ESS(35) = ESS_vrm_altered;
    
    output_ESS.attr("names") = clone(ta_names);
    output_ESS.attr("class") = "data.frame";
    output_ESS.attr("row.names") = Rcpp::IntegerVector::create(NA_INTEGER, 2);
    
    ESS_ta = output_ESS;
    
    variable_traits = ESS_variable_traits;
  }
  
  //' Format All Density-related Variables Based on Density Inputs
  //' 
  //' Function \code{density_prep()} takes the objects input in arguement
  //' \code{density} within the core projection functions and formats a number
  //' of control variables dictating how density will be interpreted during the
  //' projection.
  //' 
  //' @name density_prep
  //' 
  //' @param dens_index A reference to an empty List, which will be modified via
  //' this function. Will provide an index to the elements of the matrix to be
  //' altered during density adjustment.
  //' @param dyn_style An empty Armadillo unsigned integer vector, given as a
  //' reference to be modified. Will provide the density dependence styles to be
  //' used in density adjustment.
  //' @param dyn_alpha An empty Armadillo double floating point vector, given as
  //' a reference to be modified. Will provide the values of alpha to be used in
  //' density adjustment.
  //' @param dyn_beta An empty Armadillo double floating point vector, given as
  //' a reference to be modified. Will provide the values of beta to be used in
  //' density adjustment.
  //' @param dyn_gamma An empty Armadillo double floating point vector, given as
  //' a reference to be modified. Will provide the values of gamma to be used in
  //' density adjustment.
  //' @param dens_yn_int An integer giving whether density dependence
  //' information has been provided. Altered by reference.
  //' @param dens_input The data frame input via the \code{density} argument, or
  //' a single data frame from the list input there.
  //' @param hstages The \code{hstages} data frame within the input lefkoMat
  //' object.
  //' @param agestagews The \code{agestages} data frame within the input
  //' lefkoMat object.
  //' @param stageframe The stageframe, typically within object \code{ahstages}
  //' within the lefkoMat object input.
  //' @param exp_tol The exponent maximmum limit being used.
  //' @param format An integer giving the format of the MPM.
  //' @param finalage The final age to use in age-based or age-by-stage MPMs.
  //' @param preexisting A Boolean value indicating whether the MPM is already
  //' built.
  //' @param funcbased A Boolean value indicating whether the MPM is function-
  //' based and will be built during projection.
  //' 
  //' @return No objects are returned, though some inputs are modified.
  //' 
  //' @keywords internal
  //' @noRd
  inline void density_prep (List& dens_index, arma::uvec& dyn_style,
    arma::vec& dyn_alpha, arma::vec& dyn_beta, arma::vec& dyn_gamma,
    int& dens_yn_int, const DataFrame dens_input, const DataFrame hstages,
    const DataFrame agestages, const DataFrame stageframe, const double exp_tol,
    const int format, const int finalage, const bool preexisting,
    const bool funcbased) {
    
    // Rcout << "density_prep A" << endl;
    
    if (dens_input.hasAttribute("class")) {
      // Rcout << "density_prep B" << endl;
      
      CharacterVector chosen_density_class = dens_input.attr("class");
      bool found_lefkoDens {false};
      
      // Rcout << "density_prep C" << endl;
      
      for (int j = 0; j < static_cast<int>(chosen_density_class.length()); j++) {
        if (chosen_density_class(j) == "lefkoDens") found_lefkoDens = true;
      }
      if (!found_lefkoDens) {
        AdaptUtils::pop_error2("density", "a list of lefkoDens objects and NULL values", "", 1);
      }
      
      // Rcout << "density_prep D" << endl;
      
      CharacterVector dl_stage1 = as<CharacterVector>(dens_input["stage1"]);
      IntegerVector dl_age2 = as<IntegerVector>(dens_input["age2"]);
      
      // Rcout << "density_prep E" << endl;
      
      if (format < 3) {
        if (is<LogicalVector>(dens_input["stage1"])) {
          throw Rcpp::exception("Argument density requires real stage1 entries other than NA if MPMs are historical.", false);
        }
        for (int j = 0; j < static_cast<int>(dl_stage1.length()); j++) {
          if (CharacterVector::is_na(dl_stage1(j))) {
            throw Rcpp::exception("Argument density requires real stage1 entries other than NA if MPMs are historical.", false);
          }
        }
      } else if (format > 3) {
        if (is<LogicalVector>(dens_input["age2"])) {
          bool found_all_ageclasses {false};
          
          CharacterVector dens_input_stage2 = as<CharacterVector>(dens_input["stage2"]);
          CharacterVector dens_input_stage3 = as<CharacterVector>(dens_input["stage3"]);
          int dens_input_no_stages = static_cast<int>(dens_input_stage2.length());
          
          for (int j = 0; j < dens_input_no_stages; j++) {
            bool found_age_bool1 {false};
            bool found_age_bool2 {false};
            
            found_age_bool1 = LefkoInputs::stringcompare_input(String(dens_input_stage2(j)), "age", true);
            found_age_bool2 = LefkoInputs::stringcompare_input(String(dens_input_stage3(j)), "age", true);
            if (!IntegerVector::is_na(dl_age2(j)) && !LogicalVector::is_na(dl_age2(j)) && dl_age2(j) > 0) {
              found_age_bool1 = true;
              found_age_bool2 = true;
            }
            if (found_age_bool1 && found_age_bool2) found_all_ageclasses = true;
          }
          
          if (!found_all_ageclasses) {
            throw Rcpp::exception("Argument density requires real stage1 entries other than NA if MPMs are historical.", false);
          }
        }
      }
      
      dens_yn_int = 1;
    } else {
      AdaptUtils::pop_error2("density", "a list of lefkoDens objects and NULL values", "", 1);
    }
    
    // Rcout << "density_prep F" << endl;
    
    Rcpp::StringVector di_stage3 = as<StringVector>(dens_input["stage3"]);
    Rcpp::StringVector di_stage2 = as<StringVector>(dens_input["stage2"]);
    Rcpp::StringVector di_stage1 = as<StringVector>(dens_input["stage1"]);
    Rcpp::IntegerVector di_age2 = as<IntegerVector>(dens_input["age2"]);
    int di_size = di_stage3.length();
    
    // Rcout << "density_prep G" << endl;
    
    if (format < 3) {
      // Rcout << "density_prep H" << endl;
      
      StringVector stage3 = as<StringVector>(hstages["stage_2"]);
      StringVector stage2r = as<StringVector>(hstages["stage_1"]);
      StringVector stage2c = as<StringVector>(hstages["stage_2"]);
      StringVector stage1 = as<StringVector>(hstages["stage_1"]);
      int hst_size = stage3.length();
      
      arma::uvec hst_3(hst_size, fill::zeros);
      arma::uvec hst_2r(hst_size, fill::zeros);
      arma::uvec hst_2c(hst_size, fill::zeros);
      arma::uvec hst_1(hst_size, fill::zeros);
      
      arma::uvec di_stage32_id(di_size, fill::zeros);
      arma::uvec di_stage21_id(di_size, fill::zeros);
      arma::uvec di_index(di_size, fill::zeros);
      
      for (int j = 0; j < di_size; j++) { // Loop through each density_input line
        for (int k = 0; k < hst_size; k++) {
          if (di_stage3(j) == stage3(k)) {
            hst_3(k) = 1;
          } else {
            hst_3(k) = 0;
          }
        }
        if (sum(hst_3) == 0) {
          throw Rcpp::exception("Stages in density frame do not match stageframe.", false);
        }
        
        for (int k = 0; k < hst_size; k++) {
          if (di_stage2(j) == stage2r(k)) {
            hst_2r(k) = 1;
          } else {
            hst_2r(k) = 0;
          }
        }
        if (sum(hst_2r) == 0) {
          throw Rcpp::exception("Stages in density frame do not match stageframe.", false);
        }
        
        for (int k = 0; k < hst_size; k++) {
          if (di_stage2(j) == stage2c(k)) {
            hst_2c(k) = 1;
          } else {
            hst_2c(k) = 0;
          }
        }
        if (sum(hst_2c) == 0) {
          throw Rcpp::exception("Stages in density frame do not match stageframe.", false);
        }
        
        for (int k = 0; k < hst_size; k++) {
          if (di_stage1(j) == stage1(k)) {
            hst_1(k) = 1;
          } else {
            hst_1(k) = 0;
          }
        }
        if (sum(hst_1) == 0) {
          throw Rcpp::exception("Stages in density frame do not match stageframe.", false);
        }
        
        arma::uvec find_hst3 = find(hst_3);
        arma::uvec find_hst2r = find(hst_2r);
        arma::uvec find_hst2c = find(hst_2c);
        arma::uvec find_hst1 = find(hst_1);
        
        arma::uvec pop_32 = intersect(find_hst3, find_hst2r);
        arma::uvec pop_21 = intersect(find_hst2c, find_hst1);
        
        if (static_cast<int>(pop_32.n_elem) == 0 || static_cast<int>(pop_21.n_elem) == 0) {
          throw Rcpp::exception("Some stages in argument density could not be found.", 
            false);
        }
        di_stage32_id(j) = pop_32(0);
        di_stage21_id(j) = pop_21(0);
        di_index(j) = pop_32(0) + (pop_21(0) * hst_size);
        
        hst_3.zeros();
        hst_2r.zeros();
        hst_2c.zeros();
        hst_1.zeros();
      }
      
      dens_index = Rcpp::List::create(_["index32"] = di_stage32_id,
        _["index21"] = di_stage21_id, _["index321"] = di_index);
      
    } else if (format == 4 ) {
      // Rcout << "density_prep I" << endl;
      
      StringVector stage3 = as<StringVector>(agestages["stage"]);
      StringVector stage2 = as<StringVector>(agestages["stage"]);
      IntegerVector age2 = as<IntegerVector>(agestages["age"]);
      IntegerVector di_type = as<IntegerVector>(dens_input["type"]);
      int first_age = min(age2);
      int agst_size = stage3.length();
      
      arma::uvec agst_s3(agst_size, fill::zeros);
      arma::uvec agst_a3(agst_size, fill::zeros);
      arma::uvec agst_s2(agst_size, fill::zeros);
      arma::uvec agst_a2(agst_size, fill::zeros);
      
      arma::uvec di_s3a3_id(di_size, fill::zeros);
      arma::uvec di_s2a2_id(di_size, fill::zeros);
      arma::uvec di_index(di_size, fill::zeros);
      
      for (int j = 0; j < di_size; j++) { // Loop through each density_input line
        for (int k = 0; k < agst_size; k++) {
          if (di_stage3(j) == stage3(k)) {
            agst_s3(k) = 1;
          } else {
            agst_s3(k) = 0;
          }
        }
        if (sum(agst_s3) == 0) {
          throw Rcpp::exception("Stages in density frame do not match stageframe.", false);
        }
        
        for (int k = 0; k < agst_size; k++) {
          if (di_stage2(j) == stage2(k)) {
            agst_s2(k) = 1;
          } else {
            agst_s2(k) = 0;
          }
        }
        if (sum(agst_s2) == 0) {
          throw Rcpp::exception("Stages in density frame do not match stageframe.", false);
        }
        
        for (int k = 0; k < agst_size; k++) {
          if (di_age2(j) < finalage) {
            if (di_age2(j) == age2(k)) {
              agst_a2(k) = 1;
              
              for (int l = 0; l < agst_size; l++) {
                if ((di_age2(j) + 1) == age2(l)) {
                  agst_a3(l) = 1;
                } else {
                  agst_a3(l) = 0;
                }
              }
            } else {
              agst_a2(k) = 0;
            }
          } else {
            if (di_age2(j) == age2(k)) {
              agst_a2(k) = 1;
              agst_a3(k) = 1;
            } else {
              agst_a2(k) = 0;
              agst_a3(k) = 0;
            }
          }
        }
        
        // Offspring are always in the first age
        if (di_type(j) == 2) {
          for (int k = 0; k < agst_size; k++) {
            agst_a3(k) = (age2(k) == first_age) ? 1 : 0;
          }
        }
        
        if (sum(agst_a3) == 0) {
          throw Rcpp::exception("Ages in density frame do not match stageframe.", false);
        }
        if (sum(agst_a2) == 0) {
          throw Rcpp::exception("Ages in density frame do not match stageframe.", false);
        }
        
        arma::uvec find_agst_s3 = find(agst_s3);
        arma::uvec find_agst_s2 = find(agst_s2);
        arma::uvec find_agst_a3 = find(agst_a3);
        arma::uvec find_agst_a2 = find(agst_a2);
        
        arma::uvec pop_32 = intersect(find_agst_s3, find_agst_a3);
        arma::uvec pop_21 = intersect(find_agst_s2, find_agst_a2);
        
        if (static_cast<int>(pop_32.n_elem) == 0 || static_cast<int>(pop_21.n_elem) == 0) {
          throw Rcpp::exception("Some age-stages in argument density could not be found.", 
            false);
        }
        di_s3a3_id(j) = pop_32(0);
        di_s2a2_id(j) = pop_21(0);
        di_index(j) = pop_32(0) + (pop_21(0) * agst_size);
        
        agst_s3.zeros();
        agst_s2.zeros();
        agst_a3.zeros();
        agst_a2.zeros();
      }
      
      dens_index = Rcpp::List::create(_["index32"] = di_s3a3_id,
        _["index21"] = di_s2a2_id, _["index321"] = di_index);
      
    } else {
      // Rcout << "density_prep J" << endl;
      
      StringVector stage3 = as<StringVector>(stageframe["stage"]);
      StringVector stage2 = as<StringVector>(stageframe["stage"]);
      int ahst_size = static_cast<int>(stage3.length());
      if (funcbased) {
        bool found_Dead {false};
        for (int m = 0; m < ahst_size; m++) {
          if (stage3(m) == "Dead") found_Dead = true;
        }
        if (found_Dead) ahst_size--;
      }
      
      arma::uvec ahst_3(ahst_size, fill::zeros);
      arma::uvec ahst_2(ahst_size, fill::zeros);
      
      arma::uvec di_stage32_id(di_size, fill::zeros);
      arma::uvec di_stage21_id(di_size, fill::zeros);
      arma::uvec di_index(di_size, fill::zeros);
      
      for (int j = 0; j < di_size; j++) { // Loop through each density_input
        for (int k = 0; k < ahst_size; k++) {
          if (di_stage3(j) == stage3(k)) {
            ahst_3(k) = 1;
          } else {
            ahst_3(k) = 0;
          }
        }
        if (sum(ahst_3) == 0) {
          throw Rcpp::exception("Stages in density frame do not match stageframe.", false);
        }
        
        for (int k = 0; k < ahst_size; k++) {
          if (di_stage2(j) == stage2(k)) {
            ahst_2(k) = 1;
          } else {
            ahst_2(k) = 0;
          }
        }
        if (sum(ahst_2) == 0) {
          throw Rcpp::exception("Stages in density frame do not match stageframe.", false);
        }
        
        arma::uvec find_ahst3 = find(ahst_3);
        arma::uvec find_ahst2 = find(ahst_2);
        di_stage32_id(j) = find_ahst3(0);
        di_stage21_id(j) = find_ahst2(0);
        di_index(j) = find_ahst3(0) + (find_ahst2(0) * ahst_size);
        
        ahst_3.zeros();
        ahst_2.zeros();
      }
      
      dens_index = Rcpp::List::create(_["index3"] = di_stage32_id,
        _["index2"] = di_stage21_id, _["index321"] = di_index);
    }
    
    // Rcout << "density_prep K" << endl;
    
    dyn_style = as<arma::uvec>(dens_input["style"]);
    dyn_alpha = as<arma::vec>(dens_input["alpha"]);
    dyn_beta = as<arma::vec>(dens_input["beta"]);
    dyn_gamma = as<arma::vec>(dens_input["gamma"]);
    
    // Rcout << "density_prep L" << endl;
    
    for (int i = 0; i < static_cast<int>(dyn_style.n_elem); i++) {
      if (dyn_style(i) < 1 || dyn_style(i) > 6) pop_error("density inputs", "", "", 21);
      
      if (dyn_style(i) == 1) {
        if (dyn_beta(i) > exp_tol) {
          Rf_warningcall(R_NilValue,
            "Beta used in Ricker function may be too high. Results may be unpredictable.");
          
        } else if (dyn_beta(i) < (-1.0 * exp_tol)) {
          Rf_warningcall(R_NilValue,
            "Beta used in Ricker function may be too high. Results may be unpredictable.");
          
        }
        
      } else if (dyn_style(i) == 3) {
        double summed_stuff = dyn_alpha(i) + dyn_beta(i);
        
        if (summed_stuff > exp_tol) {
          Rf_warningcall(R_NilValue,
            "Alpha and beta used in Usher function may be too high. Results may be unpredictable.");
          
        } else if (summed_stuff < (-1.0 * exp_tol)) {
          Rf_warningcall(R_NilValue,
            "Alpha and beta used in Usher function may be too high. Results may be unpredictable.");
        }
      }
    }
  }
  
  //' Create New Supplements List With Old Supplements Input and New Data Frame
  //' 
  //' Function \code{supplements_replacer()} is used in function
  //' \code{batch_project3()} to replace the supplement associated with the MPM
  //' being modified with a new, updated supplemental data frame.
  //' 
  //' @name supplements_replacer
  //' 
  //' @param old_supplements The Nullable RObject supplement list as input by the
  //' user.
  //' @param new_supplement A single new supplement of class data frame.
  //' @param current_mpm The C++ index of the current MPM with argument
  //' \code{mpms}.
  //' @param total_mpms The total number of mpms input in argument \code{mpms}.
  //' 
  //' @return A Nullable RObject holding a list of supplements, with some possibly
  //' being \code{NULL} elements.
  //' 
  //' @keywords internal
  //' @noRd
  inline Nullable<RObject> supplements_replacer (Nullable<RObject> old_supplements,
    DataFrame new_supplement, int current_mpm, int total_mpms) {
    
    Nullable<RObject> cloned_supplements;
    
    CharacterVector new_supplement_class = as<CharacterVector>(new_supplement.attr("class"));
    bool found_lefkoSD {false};
    
    for (int i = 0; i < static_cast<int>(new_supplement_class.length()); i++) {
      if (new_supplement_class(i) == "lefkoSD") found_lefkoSD = true;
    }
    
    if (!found_lefkoSD) {
      CharacterVector new_classes = {"data.frame", "lefkoSD"};
      new_supplement.attr("class") = new_classes;
    }
    
    if (old_supplements.isNotNull()) {
      RObject old_supplements_RO = RObject(old_supplements);
      List uncloned_supplements_list = as<List>(old_supplements_RO);
      List cloned_supplements_list = clone(uncloned_supplements_list); // line 4408 in valgrind
      
      cloned_supplements_list(current_mpm) = new_supplement;
      cloned_supplements = as<Nullable<RObject>>(cloned_supplements_list);
    } else {
      List new_supplement_list (total_mpms);
      new_supplement_list(current_mpm) = new_supplement;
      
      cloned_supplements = as<Nullable<RObject>>(new_supplement_list);
    }
    
    return cloned_supplements;
  }
  
  //' Update Leslie MPM Info for VRM Input with Stageframe
  //' 
  //' This function takes stageframe information supplied by the user in cases in
  //' which a function-based Leslie MPM is called for, and makes all related
  //' age-based information consistent.
  //' 
  //' @name leslie_stageframe_updater
  //' 
  //' @param firstage_vec An integer vector giving the first age to be used in
  //' the Leslie MPM. Also includes values for other MPMs that are not
  //' necessarily Leslie.
  //' @param finalage_vec An integer vector giving the final age to be used in
  //' the Leslie MPM. Also includes values for other MPMs that are not
  //' necessarily Leslie.
  //' @param fecage_min_vec An integer vector giving the first age of
  //' reproduction to be used in the Leslie MPM. Also includes values for other
  //' MPMs that are not necessarily Leslie.
  //' @param fecage_max_vec An integer vector giving the final age of
  //' reproduction to be used in the Leslie MPM. Also includes values for other
  //' MPMs that are not necessarily Leslie.
  //' @param cont_vec An integer vector describing whether each Leslie MPM
  //' includes a transition back to the final age.
  //' @param imported_stageframe The user-input stageframe, if given.
  //' @param index An integer value giving the index of the element in each
  //' vector to be used and adjusted by this function.
  //' 
  //' @return This function updates the first five parameters by reference.
  //' 
  //' @keywords internal
  //' @noRd
  inline void leslie_stageframe_updater (IntegerVector& firstage_vec,
    IntegerVector& finalage_vec, IntegerVector& fecage_min_vec,
    IntegerVector& fecage_max_vec, IntegerVector& cont_vec,
    DataFrame imported_stageframe, int index) {
    
    // Rcout << "Entered leslie_stageframe_updater" << endl;
    
    CharacterVector sf_stage = as<CharacterVector>(imported_stageframe["stage"]);
    IntegerVector sf_min_age = as<IntegerVector>(imported_stageframe["min_age"]);
    IntegerVector sf_max_age = as<IntegerVector>(imported_stageframe["max_age"]);
    
    // Rcout << "sf_stage: " << sf_stage << endl;
    // Rcout << "sf_min_age: " << sf_min_age << endl;
    // Rcout << "sf_max_age: " << sf_max_age << endl;
    
    int stageframe_length = static_cast<int>(sf_stage.length());
    
    int tracked_min_age {0};
    int tracked_max_age {0};
    int good_min_age_values {0};
    int good_max_age_values {0};
    
    for (int i = 0; i < stageframe_length; i++) {
      if (!IntegerVector::is_na(sf_min_age(i))) {
        if (i == 0) {
          tracked_min_age = sf_min_age(i);
          tracked_max_age = tracked_min_age;
          good_min_age_values++;
        } else {
          if (sf_min_age(i) == (tracked_min_age + 1)) {
            tracked_min_age++;
            tracked_max_age = tracked_min_age;
            good_min_age_values++;
          }
        }
      }
      
      if (!IntegerVector::is_na(sf_max_age(i))) {
        if (i == 0) {
          tracked_max_age = sf_max_age(i);
          good_max_age_values++;
        } else {
          if (sf_max_age(i) == (tracked_max_age + 1)) {
            tracked_max_age++;
            good_max_age_values++;
          }
        }
      }
    }
    
    if (good_min_age_values == stageframe_length) {
      firstage_vec(index) = min(sf_min_age);
      finalage_vec(index) = tracked_max_age;
    }
  }
  
  //' Adjust Supplement Data Frame for Batch Projection
  //' 
  //' Function \code{batch_supplement_alterator()} alters the input supplement to
  //' deal with the needed batch projection operation. It locates portions of the
  //' supplement that do not lead to offsets, givenrates, multipliers, or proxies,
  //' and uses those entries for batch projection alteration.
  //' 
  //' @name batch_supplement_alterator
  //' 
  //' @param current_supplement A reference to a data frame holding the curent
  //' supplement.
  //' @param givenrate_vec The givenrate vector being used by function
  //' \code{batch_project3()}.
  //' @param offset_vec The offset vector being used by function
  //' \code{batch_project3()}.
  //' @param multiplier_vec The multiplier vector being used by function
  //' \code{batch_project3()}.
  //' @param givenrate_used A Boolean value indicating whether function
  //' \code{batch_project3()} is being used with givenrate values.
  //' @param offset_used A Boolean value indicating whether function
  //' \code{batch_project3()} is being used with offset values.
  //' @param multiplier_used A Boolean value indicating whether function
  //' \code{batch_project3()} is being used with multiplier values.
  //' @param current_trial_index An integer giving the proper index to use for the
  //' givenrate, offset, or multiplier vector.
  //' 
  inline void batch_supplement_alterator (DataFrame& current_supplement,
    NumericVector givenrate_vec, NumericVector offset_vec,
    NumericVector multiplier_vec, bool givenrate_used, bool offset_used,
    bool multiplier_used, int current_trial_index) {
    
    CharacterVector current_eststage2 = as<CharacterVector>(current_supplement["eststage2"]);
    NumericVector current_givenrate = as<NumericVector>(current_supplement["givenrate"]);
    NumericVector current_offset = as<NumericVector>(current_supplement["offset"]);
    NumericVector current_multiplier = as<NumericVector>(current_supplement["multiplier"]);
    IntegerVector current_convtype = as<IntegerVector>(current_supplement["convtype"]);
    
    int c_supp_length = static_cast<int>(current_eststage2.length());
    
    arma::ivec ce2_nas_log (c_supp_length);
    int ce2_nas_length {0};
    for (int i = 0; i < c_supp_length; i++) {
      if (CharacterVector::is_na(current_eststage2(i))) {
        ce2_nas_log(i) = 1;
        ce2_nas_length++;
      } else ce2_nas_log(i) = 0;
    }
    
    arma::vec current_givenrate_arma = as<arma::vec>(current_givenrate);
    arma::vec current_offset_arma = as<arma::vec>(current_offset);
    arma::vec current_multiplier_arma = as<arma::vec>(current_multiplier);
    arma::ivec current_convtype_arma = as<arma::ivec>(current_convtype);
    
    arma::uvec ce2_nas = find(ce2_nas_log);
    arma::uvec cga_nas = find_nonfinite(current_givenrate_arma);
    
    arma::uvec coa_nas = find_nonfinite(current_offset_arma);
    arma::uvec coa_0s = find(current_offset_arma == 0.);
    
    arma::uvec cma_nas = find_nonfinite(current_multiplier_arma);
    arma::uvec cma_1s = find(current_multiplier_arma == 1.);
    
    arma::uvec cca_no3s = find(current_convtype_arma < 3);
    
    arma::uvec first_pass = intersect(cga_nas, coa_nas);
    arma::uvec second_pass = intersect(first_pass, cma_1s);
    arma::uvec third_pass = intersect(second_pass, cca_no3s);
    arma::uvec fourth_pass = intersect(third_pass, ce2_nas);
    
    arma::uvec first_pass_a = intersect(cga_nas, coa_0s);
    arma::uvec second_pass_a = intersect(first_pass_a, cma_1s);
    arma::uvec third_pass_a = intersect(second_pass_a, cca_no3s);
    arma::uvec fourth_pass_a = intersect(third_pass_a, ce2_nas);
    
    arma::uvec first_pass_b = intersect(cga_nas, coa_nas);
    arma::uvec second_pass_b = intersect(first_pass_b, cma_nas);
    arma::uvec third_pass_b = intersect(second_pass_b, cca_no3s);
    arma::uvec fourth_pass_b = intersect(third_pass_b, ce2_nas);
    
    arma::uvec first_pass_c = intersect(cga_nas, coa_0s);
    arma::uvec second_pass_c = intersect(first_pass_c, cma_nas);
    arma::uvec third_pass_c = intersect(second_pass_c, cca_no3s);
    arma::uvec fourth_pass_c = intersect(third_pass_c, ce2_nas);
    
    arma::uvec chosen_indices;
    if (fourth_pass.n_elem > 0) {
      chosen_indices = fourth_pass;
    } else if (fourth_pass_a.n_elem > 0) {
      chosen_indices = fourth_pass_a;
    } else if (fourth_pass_b.n_elem > 0) {
      chosen_indices = fourth_pass_b;
    } else if (fourth_pass_c.n_elem > 0) {
      chosen_indices = fourth_pass_c;
    } else {
      Rf_warningcall(R_NilValue, "No supplement entry found to alter for batch projection.");
    }
    
    // Rcout << "chosen_indices: " << chosen_indices.t() << endl;
    
    if (givenrate_used) {
      for (int i = 0; i < static_cast<int>(chosen_indices.n_elem); i++) {
        current_givenrate(chosen_indices(i)) = givenrate_vec(current_trial_index);
      }
    } else if (offset_used) {
      for (int i = 0; i < static_cast<int>(chosen_indices.n_elem); i++) {
        current_offset(chosen_indices(i)) = offset_vec(current_trial_index);
      }
    } else if (multiplier_used) {
      for (int i = 0; i < static_cast<int>(chosen_indices.n_elem); i++) {
        current_multiplier(chosen_indices(i)) = multiplier_vec(current_trial_index);
      }
    }
    
    current_supplement["givenrate"] = current_givenrate;
    current_supplement["offset"] = current_offset;
    current_supplement["multiplier"] = current_multiplier;
  }
  
  //' Find Names of Categorical Individual Covariate Levels
  //' 
  //' @name vrm_indcov_names
  //' 
  //' @param vrm The \code{vrm_input} object.
  //' @param letter The individual covariate: \code{a}, \code{b}, or \code{c}.
  //' 
  //' @return The level names, or \code{"none"} if the covariate is not used.
  //' 
  //' @keywords internal
  //' @noRd
  inline CharacterVector vrm_indcov_names(const List& vrm, const std::string& letter) {
    std::string frame_name = "indcov" + letter + "2_frame";
    CharacterVector level_names = {"none"};
    
    if (vrm.containsElementNamed(frame_name.c_str())) {
      DataFrame indcov_frame = as<DataFrame>(vrm[frame_name]);
      level_names = as<CharacterVector>(indcov_frame["indcov" + letter]);
    }
    return level_names;
  }
  
  //' Create Vector of All Stage Groups Starting From 0
  //' 
  //' Stage group coefficients are looked up by group number, and so vectors of
  //' coefficients must cover all groups from 0 to the highest group number.
  //' 
  //' @name all_groups
  //' 
  //' @param group_names The groups given in the \code{vrm_input} object.
  //' @param stageframe The stageframe.
  //' 
  //' @return A character vector of group numbers. If any group name is not a
  //' non-negative integer, then \code{group_names} is returned.
  //' 
  //' @keywords internal
  //' @noRd
  inline CharacterVector all_groups(const CharacterVector& group_names,
    const DataFrame& stageframe) {
    
    int max_group {0};
    
    for (int i = 0; i < static_cast<int>(group_names.length()); i++) {
      std::string current_name = as<std::string>(group_names(i));
      if (current_name.empty() || current_name.size() > 6 ||
          current_name.find_first_not_of("0123456789") != std::string::npos) {
        return group_names;
      }
      max_group = std::max(max_group, std::stoi(current_name));
    }
    
    if (stageframe.containsElementNamed("group")) {
      IntegerVector stage_groups = as<IntegerVector>(stageframe["group"]);
      for (int i = 0; i < static_cast<int>(stage_groups.length()); i++) {
        if (!IntegerVector::is_na(stage_groups(i))) {
          max_group = std::max(max_group, static_cast<int>(stage_groups(i)));
        }
      }
    }
    
    IntegerVector group_numbers = seq(0, max_group);
    return as<CharacterVector>(group_numbers);
  }
  
  //' Test Whether Any Coefficient Is Set for Given Main Effects
  //' 
  //' @name vrm_uses_effects
  //' 
  //' @param vrm The \code{vrm_input} object.
  //' @param effects The names of the main effects, as in \code{vrm_frame}.
  //' 
  //' @return \code{TRUE} if any coefficient involving these effects is not 0,
  //' including in interactions and in data frames of categorical covariates.
  //' 
  //' @keywords internal
  //' @noRd
  inline bool vrm_uses_effects(const List& vrm, const std::vector<std::string>& effects) {
    List frames = List::create(as<DataFrame>(vrm["vrm_frame"]));
    
    for (const std::string& effect : effects) {
      std::string frame_name = effect + "_frame";
      if (vrm.containsElementNamed(frame_name.c_str())) {
        frames.push_back(as<DataFrame>(vrm[frame_name]));
      }
    }
    
    for (int i = 0; i < static_cast<int>(frames.length()); i++) {
      DataFrame current_frame = as<DataFrame>(frames(i));
      int current_rows = static_cast<int>(current_frame.nrows());
      LogicalVector used_rows (current_rows, (i > 0));
      
      if (i == 0) {
        for (const char* effect_column : {"main_effect_1", "main_effect_2"}) {
          if (!current_frame.containsElementNamed(effect_column)) continue;
          CharacterVector effect_names = as<CharacterVector>(current_frame[effect_column]);
          
          for (int j = 0; j < current_rows; j++) {
            for (const std::string& effect : effects) {
              if (effect_names(j) == effect) used_rows(j) = true;
            }
          }
        }
      }
      
      for (int k = 0; k < static_cast<int>(current_frame.size()); k++) {
        if (!Rf_isNumeric(current_frame[k]) || Rf_isFactor(current_frame[k])) continue;
        NumericVector current_coefs = as<NumericVector>(current_frame[k]);
        
        for (int j = 0; j < current_rows; j++) {
          if (used_rows(j) && !NumericVector::is_na(current_coefs(j)) &&
              current_coefs(j) != 0.0) return true;
        }
      }
    }
    return false;
  }
  
  //' Warn If Annual Covariate Coefficients Are Used
  //' 
  //' Annual covariates are not supported in \code{adapt3} projections.
  //' 
  //' @name annucov_warning
  //' 
  //' @param vrm The \code{vrm_input} object.
  //' 
  //' @return No value is returned.
  //' 
  //' @keywords internal
  //' @noRd
  inline void annucov_warning(const List& vrm) {
    if (!vrm.containsElementNamed("vrm_frame")) return;
    
    if (vrm_uses_effects(vrm, {"annucova2", "annucova1", "annucovb2", "annucovb1",
        "annucovc2", "annucovc1"})) {
      Rf_warningcall(R_NilValue, "%s", "Annual covariate terms in vrm_input objects are not supported, and will be ignored.");
    }
  }
  
  //' Find Matrices of a Single Population and Patch
  //' 
  //' @name poppatch_indices
  //' 
  //' @param labels The \code{labels} data frame of a \code{lefkoMat} object.
  //' @param patch The name of the patch.
  //' 
  //' @return The C++ indices of matrices from the patch. If this patch name
  //' occurs in several populations, then only matrices from the first population
  //' with that patch are used, with a warning.
  //' 
  //' @keywords internal
  //' @noRd
  inline IntegerVector poppatch_indices(const DataFrame& labels, String patch) {
    CharacterVector labels_patch = as<CharacterVector>(labels["patch"]);
    IntegerVector patch_indices = index_l3(labels_patch, patch);
    
    if (!labels.containsElementNamed("pop") || patch_indices.length() == 0) {
      return patch_indices;
    }
    
    CharacterVector labels_pop = as<CharacterVector>(labels["pop"]);
    IntegerVector used_indices;
    
    for (int i = 0; i < static_cast<int>(patch_indices.length()); i++) {
      if (labels_pop(patch_indices(i)) == labels_pop(patch_indices(0))) {
        used_indices.push_back(patch_indices(i));
      }
    }
    
    if (used_indices.length() < patch_indices.length()) {
      std::string pop_name = as<std::string>(labels_pop(patch_indices(0)));
      std::string message = "The chosen patch occurs in several populations. Only matrices from population " +
        pop_name + " will be used.";
      Rf_warningcall(R_NilValue, "%s", message.c_str());
    }
    return used_indices;
  }
  
  //' Find Index of Cycled Input Value for a Time Step
  //' 
  //' @name step_index
  //' 
  //' @param time_step The time step, starting from 0.
  //' @param num_values The number of input values, which are cycled.
  //' 
  //' @return The C++ index of the value to use. Equals 0 if \code{time_step} is
  //' negative or no values exist.
  //' 
  //' @keywords internal
  //' @noRd
  inline int step_index(int time_step, int num_values) {
    if (time_step < 0 || num_values < 1) return 0;
    return time_step % num_values;
  }
}


#endif
