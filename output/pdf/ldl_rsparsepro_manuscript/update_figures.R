case_method_points <- function(x, y, method, cex = 0.95, lwd = 0.9, alpha = 1) {
    if (method == "RSparsePro") 
        points(x, y, pch = 23, col = adjustcolor(case_colors[method], alpha.f = alpha), bg = adjustcolor(case_colors[method], 
            alpha.f = alpha), cex = cex, lwd = lwd)
    else two_method_points(x, y, method, cex, lwd, alpha)
}
case_paired_boxes <- function(view, id, metric = c("n_cs", "rmse")) {
    metric <- match.arg(metric)
    c <- view$case
    values <- list()
    at <- numeric()
    colors <- character()
    for (i in seq_along(c$sizes)) for (j in seq_along(c$methods)) {
        n <- c$sizes[i]
        m <- c$methods[j]
        tab <- c$distances[c$distances$n_reference == as.integer(n) & c$distances$method == m, ]
        z <- tab$rmse[match(c$reps, tab$replication)]
        stopifnot(length(z) == 30, all(is.finite(z)))
        values[[length(values) + 1L]] <- z
        at <- c(at, i + c(-0.25, 0, 0.25)[j])
        colors <- c(colors, case_colors[m])
    }
    boxplot(values, at = at, boxwex = 0.19, xaxt = "n", outline = FALSE, xlim = c(0.5, 3.5), ylim = c(0, 
        1.1 * max(unlist(values))), col = adjustcolor(colors, 0.18), border = colors, ylab = "PIP RMSE", 
        xlab = "Reference sample size", main = "", las = 1)
    axis(1, at = 1:3, labels = format(as.integer(c$sizes), big.mark = ",", trim = TRUE))
    offset <- seq(-0.045, 0.045, length.out = 30)
    for (j in seq_along(values)) case_method_points(at[j] + offset, values[[j]], c$methods[(j - 1)%%3 + 
        1], cex = 0.4, lwd = 0.6, alpha = 0.7)
    panel_title(id, "RMSE to in-sample RSS PIPs")
}
case_cs_mean_panel <- function(view, id) {
    c <- view$case
    tab <- view$interval_summary[view$interval_summary$metric == "n_cs", ]
    lo <- min(0, tab$lower)
    hi <- max(1, tab$upper)
    plot(1:3, rep(0, 3), type = "n", xaxt = "n", xlim = c(0.85, 3.15), ylim = c(lo, hi + 0.08 * (hi - 
        lo)), xlab = "Reference sample size", ylab = "Number of reported CSs", main = "", las = 1)
    axis(1, at = 1:3, labels = format(as.integer(c$sizes), big.mark = ",", trim = TRUE))
    grid(nx = NA, col = "grey90")
    for (j in seq_along(c$methods)) {
        m <- c$methods[j]
        z <- tab[tab$method == m, ]
        z <- z[match(as.integer(c$sizes), z$n_reference), ]
        case_mean_error_line(1:3 + c(-0.03, 0, 0.03)[j], z, m)
    }
    panel_title(id, "Number of reported CSs")
}
