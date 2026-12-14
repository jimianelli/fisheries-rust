options(warn = 2)
start <- readRDS("results/initial.rds")
n <- length(start)
parts <- paste0(c("Catch", "SrvIdx", "FishAgeComps", "FishLenComps", "SrvAgeComps",
                  "Fmort", "Rec", "Init_Rec", "Tag", "Movement", "TagRep"), "_nLL")
nr <- 310L * 2L + 75L + 3L
stopifnot(n == 1032L, file.exists("sporc.so"))
dyn.load(normalizePath("sporc.so"))
stopifnot(.C("sp_init", normalizePath("results/model.bin"), status = integer(1))$status == 0L)
evaluate <- function(p) {
  stopifnot(length(p) == n)
  m <- 1L + n + length(parts) + nr
  a <- .C("sp_eval", n, as.double(p), as.integer(m), out = double(m), status = integer(1))
  stopifnot(a$status == 0L)
  z <- a$out
  q <- tail(z, nr)
  list(f = z[1], g = z[1L + seq_len(n)], parts = setNames(z[1L+n+seq_along(parts)], parts),
       ssb = q[1:310], rec = q[311:620], movement = q[621:695], tags = q[696:698])
}
hessian <- function(p, step = 1e-5, threads = as.integer(Sys.getenv("SPORC_THREADS", "8"))) {
  len <- n * (n + nr)
  stopifnot(length(p) == n, threads >= 1, threads <= 16)
  a <- .C("sp_hess", n, as.double(p), as.integer(len), out = double(len), as.double(step),
          as.integer(threads), status = integer(1))
  stopifnot(a$status == 0L, all(is.finite(a$out)))
  z <- matrix(a$out, ncol = n)
  H <- z[seq_len(n),]
  list(H = (H + t(H))/2, J = z[-seq_len(n),], asym = max(abs(H - t(H))))
}
