#' Define consumer resource ODE function
#'
#' @param t The current time of the simulation.
#' @param y The vector of current estimates of consumers and resources in the simulation.
#' @param pars S3 object of class `rescomp` containing model specification.
#'
#' @return List of length one, containing a vector of derivatives of `y` with respect to time.
#' @export
def_cr_ode <- function(t, y, pars) {
  N <- y[1:pars$spnum]
  R <- y[-(1:pars$spnum)]
  params <- get_params(pars$params, t)

  mu <- get_funcresp(pars$funcresp, pars$spnum, R, params)
  ressupply <- get_ressupply(pars$ressupply, R, params)
  if (is.null(pars$efficiency)) {
    quota <- get_coefs_matrix(pars$quota, params)
    efficiency <- 1
  } else {
    efficiency <- get_coefs_matrix(pars$efficiency, params)
    quota <- 1 / efficiency
  }
  mort <- get_coefs_vector(pars$mort, params)

  growth_rates <- mu * N * efficiency
  death_rates <- mort * N
  if (pars$essential) {
    total_growth_rates <- apply(growth_rates, 1, min)
    consumption <- colSums(quota * total_growth_rates)
  } else {
    total_growth_rates <- rowSums(growth_rates)
    consumption <- colSums(quota * growth_rates)
  }

  dN <- total_growth_rates - death_rates
  dR <- ressupply - consumption

  if (!is.null(pars$transitions)) {
    transitions <- get_coefs_matrix(pars$transitions, params)
    check_transitions(transitions, pars$transition_type)
    if (pars$transition_type == "growth") {
      source <- total_growth_rates # Total birth rates.
    } else {
      source <- N
    }
    flows <- transitions * source # flows[i, j]: flow from consumer i to consumer j.
    dN <- dN + colSums(flows) - rowSums(flows)
  }

  return(list(c(dN, dR)))
}

#' Verify that a transition matrix is valid
#'
#' Throws a user-readable error if `transitions` has negative elements or a
#' non-zero diagonal, or (for `transition_type = "growth"`) if any row sums to
#' more than 1.
#'
#' @param transitions A numeric matrix of transitions between consumers.
#' @param transition_type Either `"density"` or `"growth"`.
#'
#' @returns NULL; this function is called for its side effects (throwing an error if necessary).
#' @noRd
check_transitions <- function(transitions, transition_type, call = rlang::caller_env()) {
  if (any(transitions < 0)) {
    cli::cli_abort(c(
      "All elements of {.arg transitions} must be non-negative."
    ), call = call)
  }
  if (any(diag(transitions) != 0)) {
    cli::cli_abort(c(
      "The diagonal of {.arg transitions} must be zero.",
      "i" = "Element {.code [i, j]} is the transition from consumer i to consumer j."
    ), call = call)
  }
  if (transition_type == "growth" && any(rowSums(transitions) > 1)) {
    cli::cli_abort(c(
      "Each row of {.arg transitions} must sum to at most 1 when {.code transition_type = \"growth\"}.",
      "i" = "Elements are probabilities that an offspring of consumer i is born as consumer j."
    ), call = call)
  }
  return(invisible(NULL))
}

#' @rdname check_transitions
#' @param spnum The number of consumers.
#' @noRd
check_transitions_dim <- function(transitions, spnum, call = rlang::caller_env()) {
  if (!identical(dim(transitions), as.integer(c(spnum, spnum)))) {
    cli::cli_abort(c(
      "{.arg transitions} must have {spnum} (spnum) rows and {spnum} (spnum) columns.",
      "x" = "It had {nrow(transitions)} row{?s} and {ncol(transitions)} column{?s}."
    ), call = call)
  }
  return(invisible(NULL))
}

#' The event function for `sim_rescomp()` to pass to `deSolve::ode()`
#'
#' @param t The current time of the simulation.
#' @param y The vector of current estimates of consumers and resources in the simulation.
#' @param pars The `rescomp` object passed to `sim_rescomp()`.
#'
#' @returns `y`, as modified by events at the current time.
#' @noRd
ode_event_func <- function(t, y, pars) {
  params <- get_params(pars$params, t)

  # TODO: Improve the below with a binary search for the correct times.
  for (event_index in pars$event_schedule_df$event_index[pars$event_schedule_df$time == t]) {
    y <- apply_event(pars$events[[event_index]]$event_obj, y[1:pars$spnum], y[-(1:pars$spnum)], params, t)
  }
  return(y)
}
