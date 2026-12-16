# invalid controls, dimensions, bounds and R callback errors propagate

    Code
      admb_fmm(1, fn, gr, control = list(unknown = 2))
    Condition
      Error in `admb_fmm()`:
      ! control must be a named list of supported FMM controls

---

    Code
      admb_fmm(1, fn, gr, control = list(eval.max = 2.5))
    Condition
      Error in `admb_fmm()`:
      ! invalid tolerance or iteration/evaluation limit

---

    Code
      admb_fmm(1, fn, gr, lower = 0)
    Condition
      Error in `admb_fmm()`:
      ! FMM requires unconstrained parameters

---

    Code
      admb_fmm(1, function(x) c(1, 2), gr)
    Condition
      Error in `admb_fmm()`:
      ! objective must return a numeric scalar

---

    Code
      admb_fmm(1:2, fn, function(x) 1)
    Condition
      Error in `admb_fmm()`:
      ! gradient must return one numeric value per parameter

---

    Code
      admb_fmm(1, fn, function(x) stop("callback test"))
    Condition
      Error:
      ! callback test

