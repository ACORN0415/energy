library(energy, lib.loc = Sys.getenv("ENERGY_ORIGINAL_LIB", unset = "."))
set.seed(20261203)
cases <- lapply(c(256L, 512L, 1024L), function(n)
    list(matrix(rnorm(n * 3), n, 3), matrix(rnorm(n * 2), n, 2)))
center <- function(x) {
    d <- as.matrix(dist(x))
    avg <- rowMeans(d)
    sweep(sweep(d, 1, avg), 2, avg) + mean(d)
}
for (case in cases) {
    n <- nrow(case[[1]])
    reps <- 199L
    set.seed(20261203)
    fit <- dcov.test(case[[1]], case[[2]], R = reps)
    expected_rng <- .Random.seed
    set.seed(20261203)
    p <- seq_len(n)
    orders <- matrix(NA_integer_, n, reps)
    for (r in seq_len(reps)) {
        u <- runif(n - 1L)
        for (i in seq.int(n, 2L)) {
            j <- floor(u[n - i + 1L] * i) + 1L
            p[c(j, i)] <- p[c(i, j)]
        }
        orders[, r] <- p - 1L
    }
    stopifnot(identical(.Random.seed, expected_rng))
    path <- sprintf("gpu-%d-input.bin", n)
    connection <- file(path, open = "wb")
    writeBin(as.integer(c(n, reps)), connection, size = 4L)
    writeBin(as.double(t(center(case[[1]]))), connection)
    writeBin(as.double(t(center(case[[2]]))), connection)
    writeBin(as.integer(orders), connection, size = 4L)
    close(connection)
    saveRDS(fit, sprintf("gpu-%d-reference.rds", n))
}
