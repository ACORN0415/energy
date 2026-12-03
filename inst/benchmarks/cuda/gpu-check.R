for (n in c(256L, 512L, 1024L)) {
    ref <- readRDS(sprintf("gpu-%d-reference.rds", n))
    values <- readBin(sprintf("gpu-%d-output.bin", n), "double", 199L)
    reps <- n * values^2
    maximum <- max(abs(reps - ref$replicates))
    p <- (1 + sum(reps >= ref$statistic)) / (1 + length(reps))
    stopifnot(length(values) == 199L, maximum <= 1e-10, p == ref$p.value)
    cat(sprintf("%d observations, max absolute error %.3g, p-value %.5f\n", n, maximum, p))
}
