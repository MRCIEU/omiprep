#' multivariate analysis
#'
#' This function performs a multivariate analysis over a dependent|response and numerous independent|explanatory variable
#'
#' @param dep a vector of the dependent variable
#' @param indep_df a data frame of the independent variable
#' @param output character, type of output to return: `"plot"` (default) returns a `ggplot2` table figure created with [ggpubr::ggtexttable()], or `"data.frame"` returns the underlying summary table.
#'
#' @keywords omics multivariate ANOVA
#'
#' @importFrom stats lm cor
#' @importFrom car Anova
#' @importFrom ggpubr ggtexttable ttheme
#'
#' @return A `ggplot2` table figure when `output = "plot"`, or a `data.frame` with columns `batch.variable`, `etasq.var.exp`, and `pvalue` when `output = "data.frame"`.
#'
#' @export
#'
#' @examples
#' ## simulate some correlated data
#' set.seed(1110)
#' n <- 250
#' mu <- c(5, 45, 25)
#' cmat <- matrix(c(1, 0.5, 0.3,
#'                  0.5, 1, 0.25,
#'                  0.3, 0.25, 1), nrow = 3, byrow = TRUE)
#' L <- chol(cmat)
#' Z <- matrix(rnorm(n * 3), nrow = n)
#' ex_data <- Z %*% L
#' ex_data <- sweep(ex_data, 2, mu, "+")
#' colnames(ex_data) = c("outcome","age","bmi")
#' multivariate_anova(dep = ex_data[,1], indep_df = ex_data[, 2:3])
#' multivariate_anova(dep = ex_data[,1], indep_df = ex_data[, 2:3], output = "data.frame")
#'
multivariate_anova = function(dep, indep_df, output = c("plot", "data.frame")){
  output <- match.arg(output)

  ## remove co-linear predictors (i.e. those >= 0.999 or 1-tol)
  indep_df_clean <- remove_perfect_correlation(indep_df, tol = 0.001)
  
  wdat = data.frame( cbind(indep_df_clean, dep) )
  ## fit the model
  fit = lm(dep ~ . , data = wdat)

  ## Type II ANOVA
  a = car::Anova(fit, type = "II")
  eta = round( a[ ,1] / sum(a[,1], na.rm = TRUE), digits = 4 )*100
  pval = c( trimws(formatC( a[-nrow(a), 4], format = "e", digits = 4)), "NA")

  ## Make a reporting table
  outtable <- data.frame(
    batch.variable = gsub("_", ".", tolower(rownames(a))),
    etasq.var.exp  = as.numeric(eta),
    pvalue         = as.character(pval),
    row.names      = NULL,
    stringsAsFactors = FALSE
  )

  if (output == "data.frame") {
    return(outtable)
  }

  ## make the table a ggplot like figure
  outtable <- ggpubr::ggtexttable(outtable, rows = NULL,
                                  theme = ggpubr::ttheme("mBlue"))
  ## return output
  return(outtable)
}


remove_perfect_correlation <- function(df, tol = 0.001) {
  numeric_df <- data.frame(lapply(df, as.numeric))
  
  cor_mat <- cor(numeric_df, use = "pairwise.complete.obs")
  diag(cor_mat) <- 0
  
  to_remove <- c()
  while (any(abs(cor_mat) >= 1 - tol, na.rm = TRUE)) {
    # find first pair perfectly correlated
    pos <- which(abs(cor_mat) >= 1 - tol, arr.ind = TRUE)[1, ]
    # choose one variable to remove (e.g. second one)
    to_remove <- c(to_remove, colnames(cor_mat)[pos[2]])
    # remove variable from matrix
    cor_mat <- cor_mat[-pos[2], -pos[2], drop = FALSE]
  }
  df[, !(colnames(df) %in% to_remove), drop = FALSE]
}
