# From the example directory, run bootstrap.sh once, then rerun this file as needed.
options(warn = 2)
src <- Sys.getenv("SPORC_SOURCE", if (dir.exists("upstream")) "upstream" else "../sporc-upstream")
article <- file.path(src, "vignettes", "g_spatial_sablefish_case_study.Rmd")
dataset <- file.path(src, "data", "mlt_rg_sable_data.rda")
sha256 <- function(path) {
  if ("sha256sum" %in% getNamespaceExports("tools")) unname(tools::sha256sum(path))
  else digest::digest(file = path, algo = "sha256")
}
stopifnot(
  sha256(article) == "968cb54c2f706414b95f59aca0407474a560dc96fbcd9641c60ab855e75af225",
  sha256(dataset) == "f2c274fa5d62d18d3af27771a550119e42f0892a7b5897274ed35378b5f2b448"
)
lib <- normalizePath("library", mustWork = TRUE)
.libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages(library(SPoRC, lib.loc = lib))
stopifnot(as.character(packageVersion("SPoRC")) == "1.1.1")

# The vignette marks most chunks eval=FALSE. Execute only the twelve setup chunks.
lines <- readLines(article, warn = FALSE)
starts <- grep("^```\\{r Setup", lines)
ends <- grep("^```$", lines)
stopifnot(length(starts) == 12L)
defaults <- c("sigmaC_agg_spec", "sigmaF_spec", "sigmaF_agg_spec")
warnings_seen <- character()
withCallingHandlers({
  for (i in starts) {
    j <- min(ends[ends > i])
    suppressPackageStartupMessages(eval(parse(text = lines[(i + 1L):(j - 1L)])))
  }
}, warning = function(w) {
  msg <- conditionMessage(w)
  field <- sub(" .*", "", msg)
  if (!field %in% defaults || !startsWith(msg, paste(field,
      "is specified as fix, but no starting values / fixed values are provided."))) stop(msg)
  warnings_seen <<- c(warnings_seen, field)
  invokeRestart("muffleWarning")
})
original <- new.env(parent = emptyenv())
load(dataset, envir = original)
stopifnot(identical(mlt_rg_sable_data, original$mlt_rg_sable_data),
          all(mlt_rg_sable_data$years == 1960:2021), all(mlt_rg_sable_data$ages == 2:31))
x <- input_list
d <- x$data
stopifnot(
  identical(sort(warnings_seen), sort(defaults)),
  all(x$par$ln_sigmaC == log(0.05)), all(x$par$ln_sigmaC_agg == log(0.01)),
  all(x$par$ln_sigmaF == 0), all(x$par$ln_sigmaF_agg == 0), all(d$Catch_Type == 1)
)
message("Verified three SPoRC setup warnings. Fixed SDs are sigmaC_agg=0.01, ",
        "sigmaF=1 and sigmaF_agg=1. All catches are regional, so only sigmaF is active among these.")

# Restrict the native specializations to this case, including the original
# missing movement-prior year and the four final-year release cohorts.
stopifnot(
  identical(d$years, 1:62), identical(d$ages, 1:30), all(d$lens == seq(41, 99, 2)),
  d$n_regions == 5, d$n_sexes == 2, d$n_fish_fleets == 2, d$n_srv_fleets == 2,
  d$rec_model == 0, d$init_age_strc == 2, d$init_F_prop == 0, d$t_spawn == 0,
  d$do_rec_bias_ramp == 0, d$sigmaR_switch == 16, all(x$par$ln_sigmaR == log(c(0.4, 1.2))),
  all(d$Fixed_natmort == 0.104884), d$move_type == 0, d$do_recruits_move == 0,
  d$Use_Movement_Prior == 1, is.null(d$Movement_prior$year),
  nrow(d$Movement_prior) == 15, all(unlist(d$Movement_prior$alpha) == 2.5),
  d$UseTagging == 1, d$Tag_LikeType == 1, d$t_tagging == 0.5, d$mixing_period == 2,
  d$max_tag_liberty == 15, d$n_tag_cohorts == 178, sum(d$tag_release_indicator[, 2] == 62) == 4,
  identical(dim(d$Obs_Tag_Recap), c(15L, 178L, 5L, 30L, 2L)),
  abs(sum(d$Tagged_Fish) - 279526) < 1e-6, abs(sum(d$Obs_Tag_Recap) - 13760) < 1e-6,
  identical(d$move_age_tag_pool, list(1:6, 7:15, 16:30)), identical(d$move_sex_tag_pool, list(1:2)),
  sum(d$UseCatch) == 605, sum(d$UseFishIdx) == 0, sum(d$UseSrvIdx) == 202,
  sum(d$UseFishAgeComps) == 111, sum(d$UseFishLenComps) == 85,
  sum(d$UseSrvAgeComps) == 129, sum(d$UseSrvLenComps) == 0,
  all(unlist(d[startsWith(names(d), "Wt_")]) == 1)
)
for (kind in c("FishAgeComps", "FishLenComps", "SrvAgeComps")) {
  used <- apply(d[[paste0("Use",kind)]] == 1, c(2,3), any)
  stopifnot(all(d[[paste0(kind, "_Type")]][used] == 2),
            all(d[[paste0(kind, "_LikeType")]][colSums(used)>0] == 0))
}
stopifnot(all(d$srv_idx_type == 0), all(d$t_srv == 0.5), all(d$catch_units == 1),
          all(d$fish_sel_blocks[,1:56,1] == 1), all(d$fish_sel_blocks[,57:62,1] == 2),
          all(d$fish_sel_blocks[,,2] == 1), all(d$srv_sel_blocks == 1),
          all(d$fish_sel_model[,,1] == 0), all(d$fish_sel_model[,,2] == 1),
          all(d$srv_sel_model == 0), all(d$Tag_Reporting_blocks[,1:35] == 1),
          all(d$Tag_Reporting_blocks[,36:62] == 2))

# R's column-major order is also the order the native reader expects.
fields <- Filter(function(v) is.numeric(v) || is.logical(v), d)
fields$TagObsPooled <- array(unlist(lapply(d$move_age_tag_pool, function(a) {
  apply(d$Obs_Tag_Recap[, , , a, , drop = FALSE] + d$addtotag, 1:3, sum)
})), c(15, 178, 5, 3))

# Factor levels share parameters. Missing levels keep their original fixed value.
initial <- numeric()
base <- 0L
maps <- list()
for (k in names(x$par)) {
  par <- x$par[[k]]
  map <- x$map[[k]]
  ix <- if (is.null(map)) seq_along(par) else as.integer(map)
  n <- if (is.null(map)) length(par) else nlevels(map)
  free <- par[match(seq_len(n), ix)]
  active <- !is.na(ix)
  stopifnot(length(ix) == length(par), all(is.finite(free)), all(par[active] == free[ix[active]]))
  fields[[paste0("p.", k)]] <- par
  maps[[paste0("m.", k)]] <- ifelse(active, ix + base, 0L)
  initial <- c(initial, setNames(as.double(free), rep(k, n)))
  base <- base + n
}
expected <- c(ln_global_R0 = 1, Rec_prop = 4, ln_InitDevs = 28, ln_RecDevs = 305,
              move_pars = 60, ln_tag_theta = 1, Tag_Reporting_Pars = 2,
              ln_F_mean = 10, ln_F_devs = 605, ln_fish_fixed_sel_pars = 8,
              ln_srv_fixed_sel_pars = 6, ln_srv_q = 2)
stopifnot(length(initial) == 1032L, identical(names(initial), rep(names(expected), expected)))

write_model <- function(fields, path) {
  con <- file(path, "wb")
  on.exit(close(con))
  for (k in names(fields)) {
    v <- fields[[k]]
    writeBin(as.integer(nchar(k, type = "bytes")), con)
    writeBin(charToRaw(k), con)
    writeBin(as.integer(length(v)), con)
    writeBin(as.double(v), con)
  }
}
dir.create("results", showWarnings = FALSE)
write_model(c(fields, maps), "results/model.bin")
saveRDS(x, "results/inputs.rds")
saveRDS(initial, "results/initial.rds")
message("Prepared SPoRC ", packageVersion("SPoRC"), " with RTMB ", packageVersion("RTMB"),
        ". Exported ", length(initial), " free parameters and ", length(fields) + length(maps), " records.")
