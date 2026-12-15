# Reconstruct the acceptance rule independently from the published logs.
check_fits <- function(rows) {
  independent <- rows |>
    mutate(pass_check = coalesce(error, "") == "" & !is.na(code) & code == 0 &
             is.finite(nll) & abs(optimizer_nll - initial_nll) < 1e-6 &
             gradient < 1e-4 & inner_gradient < 1e-8 &
             min_eigen > 0 & asymmetry < 1e-3 &
             if_all(starts_with("se_"), ~ is.finite(.x) & .x > 0) &
             if_all(all_of(names(truth)), is.finite))
  stopifnot(identical(independent$pass_check, rows$passed))
}
