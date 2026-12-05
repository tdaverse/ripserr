# Convert the Ripser projective plane example into an R `dist` object.
# Source: https://github.com/Ripser/ripser/blob/master/examples/projective_plane.csv

projective_plane_mat <- as.matrix(read.csv(
  "data-raw/projective_plane.csv",
  header = FALSE
))
projective_plane <- as.dist(projective_plane_mat)

usethis::use_data(projective_plane, overwrite = TRUE)
