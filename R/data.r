#' @title _Aedes aegypti_ occurrences and state-level predictors in Brazil
#'
#' @description A geographic dataset of known occurrences of _Aedes aegypti_
#'   mosquitoes in Brazil in 2013, together with state-level predictors used to
#'   model mosquito-borne illness.
#' 
#' @usage
#' data(aegypti_prediction)
#' 
#' @format `data("aegypti_prediction")` loads two objects:
#' \describe{
#'   \item{`aegypti`}{A [tibble][tibble::tibble] of 4411 observations and 10
#'   variables:
#'   \describe{
#'     \item{`vector`}{species identification (_aegypti_ versus _albopictus_)}
#'     \item{`occurrence_id`}{unique occurrence identifier}
#'     \item{`source_type`}{published versus unpublished, with reference
#'     identifier}
#'     \item{`location_type`}{point or polygon location}
#'     \item{`polygon_admin`}{admin level or polygon size; -999 for point
#'     locations}
#'     \item{`y`}{latitudinal coordinate of point or polygon centroid}
#'     \item{`x`}{longitudinal coordinate of point or polygon centroid}
#'     \item{`status`}{established versus transient population}
#'     \item{`state_name`}{name of reverse-geolocated state}
#'     \item{`state_code`}{two-letter state code}
#'   }}
#'   \item{`case_predictors`}{A data frame of 27 observations and 4 variables:
#'   \describe{
#'     \item{`POP`}{state population in 2013}
#'     \item{`TEMP`}{average temperature across state municipalities}
#'     \item{`PRECIP`}{average precipitation across state municipalities}
#'     \item{`CASE`}{number of state Dengue cases in 2013}
#'   }}
#' }
#'
#' @source
#' \doi{10.5061/dryad.47v3c}
#'
#' \url{https://web.archive.org/web/20210209122713/https://www.gov.br/saude/pt-br/assuntos/boletins-epidemiologicos-1/por-assunto}
#' 
#' \url{http://www.ipeadata.gov.br/Default.aspx}
#' 
#' \url{https://ftp.ibge.gov.br/Estimativas_de_Populacao/}
#' 
#' `https://www.ibge.Goiasv.br/geociencias/organizacao-do-territorio/estrutura-territorial/15761-areas-dos-municipios.html?edicao=30133&t=acesso-ao-produto`
#'
#' @details These data sets are used in a vignette to illustrate hypothesis
#'   testing with persistent homology.
#' 
#' @section Pre-processing: 
#' 
#' After acquiring data from the sources above, we converted any dataset
#' embedded in PDF format to CSV. Using carried functionalities in the CSV file,
#' we sorted all datasets alphabetically based on state names to make later
#' iterations more convenient. Also, we calculated the annual average
#' temperature and added to the original dataset where it was documented by
#' quarter.
#'
#' @name aegypti_prediction
#' @docType data
#' @aliases aegypti case_predictors
#' @keywords datasets
#' @examples
#' # calculate persistence data for occurrences in Acre
#' acre_coord <- aegypti[aegypti$state_code == "AC", c("x", "y"), drop = FALSE]
#' acre_rips <- vietoris_rips(acre_coord)
#' plot.new()
#' xymax <- max(setdiff(acre_rips$death, Inf), na.rm = TRUE)
#' plot.window(
#'   xlim = c(0, xymax),
#'   ylim = c(0, xymax),
#'   asp = 1
#' )
#' axis(1L)
#' axis(2L)
#' abline(a = 0, b = 1)
#' points(acre_rips[acre_rips$dim == 0L, c("birth", "death")], pch = 16L)
#' points(acre_rips[acre_rips$dim == 1L, c("birth", "death")], pch = 17L)
NULL

#' @title Images of black holes: Sagettarius A* and Pōwehi
#' 
#' @description These data sets contain grayscale bitmaps of black holes
#'   Sagettarius A* ("A-star") and Pōwehi (the unoffical name of Messier 87's
#'   black hole).
#'
#' @name blackholes
#' @aliases sagAstar powehi
#'
#' @usage
#' data(sagAstar)
#' data(powehi)
#'
#' @format A \eqn{240 \times 240} matrix and a \eqn{250 \times 250} matrix
#'   containing cells evaluated between 0 and 1.
#'
#' @source
#' \url{https://commons.wikimedia.org/wiki/File:Black_hole_-_Messier_87_crop_max_res.jpg}
#' \url{https://commons.wikimedia.org/wiki/File:EHT_Saggitarius_A_black_hole.tif}
#' \url{https://mtsch.github.io/Ripserer.jl/v0.10/generated/sublevelset/}
#'
#' @details `sagAstar` is a \eqn{240 \times 240} matrix with a spatial scale of
#'   approximately 1.3 million km per cell (calculated by dividing the length of
#'   the shadow by the number of cells it covers in the image: 50 million km /
#'   38). `powehi` is a \eqn{250 \times 250} matrix of Pōwehi with a spatial
#'   scale of approximately 800 million km per cell (calculated as above: 40
#'   billion km / 50).
#' 
#' @section Pre-processing: 
#' 
#' For both images we used the same proccess as follows. First, we obtained our
#' images from Wikimedia Commons. We then utilized \pkg{magick} to convert the
#' images from RGB to grayscale using the default "perceptually-weighted"
#' conversion. Next we acquired the raw 3D arrays, converted the data type to
#' numerical, and dropped the singleton channel dimension. We then transposed
#' the matrices and vertically flipped them to align with how \pkg{graphics}
#' reads matrices.
#' 
#' @examples
#' image(
#'   powehi,
#'   col = hcl.colors(
#'     256, palette = "inferno", alpha = NULL, rev = FALSE, fixup = TRUE
#'   ),
#'   axes = FALSE,
#'   asp = 1
#' )
#' title(main = "Messier 87's Black Hole: Powehi")
#'
#' # based on the image, we expect one especially prominent
#' # persistent feature in 1D
#' ph <- cubical(powehi)
#'
#' plot.new()
#' plot.window(
#'   xlim = c(0, max(setdiff(ph$death, Inf))),
#'   ylim = c(0, max(setdiff(ph$death, Inf))),
#'   asp = 1
#' )
#' axis(1L)
#' axis(2L)
#' abline(a = 0, b = 1)
#' points(ph[ph$dim == 1L, c("birth", "death")], pch = 17L, col = "orange")
NULL

#' @title Real projective plane distance matrix
#'
#' @description A 13-point triangulation of the real projective plane (RP^2),
#'   with distances 1 and 2. The data set is useful for demonstrating that
#'   persistent homology depends on the coefficient field: over Z/2Z it has
#'   1- and 2-dimensional features, whereas over Z/pZ for odd primes these
#'   features vanish.
#'
#' @name projective_plane
#'
#' @usage
#' data(projective_plane)
#'
#' @format A \code{dist} object of 13 unlabeled points (78 distances).
#'
#' @source Constructed from \code{projective_plane.csv} distributed with Ulrich
#'   Bauer's \href{https://github.com/Ripser/ripser}{Ripser} (MIT license):
#'   \url{https://github.com/Ripser/ripser/blob/master/examples/projective_plane.csv}.
#'
#' @examples
#' data(projective_plane)
#' vietoris_rips(projective_plane, max_dim = 2L, threshold = 2.5, modulus = 2L)
#' vietoris_rips(projective_plane, max_dim = 2L, threshold = 2.5, modulus = 3L)
NULL
