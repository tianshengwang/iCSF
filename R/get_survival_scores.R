#' Construct doubly robust censoring-corrected outcomes for E[y(T_i)] 
#' and use those in place of Yi, i.e., Y_i^* = y(Ti)/PSi if Wi=1,  Y_i^* = -y(Ti)/(1-PSi) if Wi=0. 
#' Author: Erik Sverdrup, Tao Huang
#' @param Y The event time.
#' @param D The event type \eqn{\Delta_i} (0: censored, 1: observed).
#' @param horizon A scalar time point which defines the estimand.
#' @param S.hat A matrix with estimates of the survival curves \eqn{P[T_i > t | X_i]}.
#' @param C.hat A matrix with estimates of the censoring curves \eqn{P[C_i > t | X_i]}.
#' @param Y.grid A vector with time grid \eqn{t = t_1, t_2, ..., t_M} S.hat and C.hat are estimated on.
#' @param target A string indicating the target estimand. Either "RMST" or "survival.probability".
#' 
#' @return A list with scores along with an estimate of censoring probabilities at horizon `C.hat.H` that
#'  can be used to assess of positivity is an issue (i.e., if these probabilities are very low).
#'
#' @references Cui, Yifan, Michael R. Kosorok, Erik Sverdrup, Stefan Wager, and Ruoqing Zhu.
#'  "Estimating Heterogeneous Treatment Effects with Right-Censored Data via Causal Survival Forests".
#'  Journal of the Royal Statistical Society: Series B, 85(2), 2023.
#' @references Rubin, Daniel, and Mark van der Laan.
#'  "A doubly robust censoring unbiased transformation".
#'  The International Journal of Biostatistics, 3(1), 2007.
#' @references Wager, Stefan.
#'  "Causal Inference: A Statistical Learning Approach", 2024.
#'  (In chapter 14: doubly robust constructions for dynamic policies).
#'
#' @export 
#' # Compute scores for P[T > horizon] using the general recipe from the CSF paper.
get_survival_scores <- function(Y,
                                D,
                                horizon,
                                S.hat,
                                C.hat,
                                Y.grid,
                                target = c("RMST", "survival.probability")
                                ) {

  # Check that the inputs are compatible
  if (length(Y) != length(D) || length(Y) != NROW(S.hat)) {
    stop("Incompatible input sizes.")
  }
  if (!identical(dim(S.hat), dim(C.hat))) {
    stop("S.hat, C.hat should have same dimension.")
  }
  if (is.unsorted(Y.grid, strictly = TRUE) || length(Y.grid) != NCOL(S.hat)) {
    stop("Y.grid should be a vector with length equal to ncol(S/C.hat).")
  }
  # Check that the target is valid
  target <- match.arg(target)

  # Check that the time grid is appropriate
  # len(uniq(Y.grid)), horizon > min time grid, div by zero
  # need min(Y) > min(Y.grid) too
  if (length(unique(Y.grid)) != NCOL(S.hat)) {
    stop("Y.grid should have the same number of unique values as columns in S.hat.")
  }
  if (horizon < min(Y.grid)) {
    stop("horizon must not be earlier than the first value in Y.grid.")
  }
  if (min(Y) < min(Y.grid)) {
    stop("min(Y) must be greater than min(Y.grid).")
  }
  if (horizon < min(Y.grid)) {
    stop("horizon must not be earlier than the first value in Y.grid.")
  }

  # Compute the grid index for each observation, 
  # which is the index of the largest time in Y.grid that is less than or equal to min(Yi, horizon).
  grid.index <- findInterval(pmin(Y, horizon), Y.grid)


  # Compute the Q(s, X) = E[y(min(T, horizon)) | min(T, horizon) > s, X] for each s in the time grid.
  if (target == "RMST") {
    # Q(s, X) = E[min(T, horizon) | min(T, horizon) > s, X] = s + \int_s^h {S(t)/S(s)} dt. 
    # Compute the integral term.
    interval_end <- pmin(c(Y.grid[-1], horizon), horizon)
    interval_width <- pmax(0, interval_end - Y.grid)
    weighted_intervals <- sweep(S.hat, 2, interval_width, "*")
    tail_area <- t(apply(weighted_intervals, 1, function(x) rev(cumsum(rev(x)))))
    Q.hat <- sweep(tail_area / pmax(S.hat, .Machine$double.eps),
                  2, pmin(Y.grid, horizon), "+")
    # Set Q(s, X) = horizon for s >= horizon.
    Q.hat[, Y.grid >= horizon] <- horizon
  } else if (target == "survival.probability") {
    # add by Tao Huang.
    # Q(s, X) = E[T > s | min(T, horizon) > s, X] = S(h) / S(s).
    # Vector recycling applies S.hat at horizon to each matrix column.
    Q.hat <- sweep(1 / S.hat, 1, S.hat[, findInterval(horizon, Y.grid)], "*")
    # Set Q(s, X) = 1 for s >= horizon.
    Q.hat[, Y.grid >= horizon] <- 1
  }
  # Get E[min(T, horizon) | T > min(Yi, horizon), Xi].
  Q.Y.hat <- Q.hat[cbind(seq_along(grid.index), grid.index)]

  # Compute the \delata lambda term for the integral correction.
  log.surv.C <- -log(cbind(1, C.hat))
  dlambda.C.hat <- log.surv.C[, 2:(ncol(C.hat) + 1)] - log.surv.C[, 1:ncol(C.hat)]
  
  # Compute the integrand = Q(s) dΛ^C(s) / S^C(s) for the integral correction term.
  integrand <-  Q.hat * dlambda.C.hat / C.hat

  # Compute the integral correction.
  integral.correction <- rep(0, length(Y))
  for (sample in seq_along(Y)) {
    Yi.index <- grid.index[sample]
    integral.correction[sample] <- sum(integrand[sample, seq_len(Yi.index)])
  }

  # redefine "D" to be the "effective censoring indicator \Delta_i^h" like in the CSF paper
  D <- pmax(D, Y > horizon)

  # Get P[Ci > min(Yi, h) | Xi]
  C.Y.hat <- C.hat[cbind(seq_along(grid.index), grid.index)]

  if (target == "RMST") {
    # Compute the doubly robust scores for RMST.
    mu.star = (D * pmin(Y, horizon) + (1 - D) * Q.Y.hat) / C.Y.hat - integral.correction
  } else if (target == "survival.probability") {
    # Compute the doubly robust scores for survival probability.
    mu.star = (D * as.numeric(Y > horizon) + (1 - D) * Q.Y.hat) / C.Y.hat - integral.correction
  }

  list(mu.star = mu.star,
       C.hat.H = C.Y.hat)
}


# Try it out:
if (FALSE) {
  library(grf)
  n = 1000
  p = 5
  X = matrix(runif(n * p), n, p)
  failure.time = rexp(n, X[, 1] * 1 / 10)
  censor.time = rexp(n, X[, 2] * 1 / 30)
  Y = round(pmin(failure.time, censor.time), 1)
  D = as.integer(failure.time <= censor.time)
  Y.grid = sort(unique(Y)); time.grid = Y.grid
  sf.survival = survival_forest(X, Y, D,
                                failure.times = Y.grid,
                                num.trees = 250,
                                prediction.type = "Nelson-Aalen")
  S.hat = predict(sf.survival)$predictions
  sf.censor = survival_forest(X, Y, 1 - D,
                              failure.times = Y.grid,
                              num.trees = 250,
                              prediction.type = "Nelson-Aalen")
  C.hat = predict(sf.censor)$predictions
  horizon = 100

  # survival.probability
  mu = get_survival_scores(Y, D, horizon, S.hat, C.hat, Y.grid, target = "survival.probability") 
  estimate = mean(mu$mu.star)
  print("estimate for survival probability:"); print(estimate)
  true.value = mean(rexp(1e6, X[, 1] * 1 / 10) > horizon) # approximate true value by Monte Carlo
  print("true survival probability:"); print(round(true.value, 3))

  # RMST
  mu = get_survival_scores(Y, D, horizon, S.hat, C.hat, Y.grid, target = "RMST")
  estimate = mean(mu$mu.star)
  print("estimate for RMST:"); print(estimate)
  true.value = mean(pmin(rexp(1e6, X[, 1] * 1 / 10), horizon)) # approximate true value by Monte Carlo
  print("true RMST:"); print(round(true.value, 3))
}
