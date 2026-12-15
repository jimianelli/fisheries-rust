# Keep the original and closer starts, then vary all five inputs independently.
# The eight additional rows use each of eight levels once per column.
extra <- cbind(
  g         = c(14.4, 16.8, 12.0, 18.0, 13.2, 15.6, 10.8, 19.2),
  z         = c(0.65, 1.35, 1.05, 0.55, 1.25, 0.85, 1.15, 0.95),
  logsdrate = log(c(4.75, 3.25, 4.25, 5.75, 2.25, 5.25, 3.75, 2.75)),
  meanw     = c(2.1, 1.5, 2.7, 1.9, 2.3, 1.3, 1.7, 2.5),
  logsdw    = log(c(1.7, 2.5, 1.3, 2.3, 1.9, 1.5, 2.7, 2.1))
)
starts <- rbind(1.4 * truth, 1.1 * truth, extra)
stopifnot(identical(colnames(starts), names(truth)), !anyDuplicated(starts, MARGIN = 1),
          all(apply(extra, 2, function(x) length(unique(x))) == 8L))
