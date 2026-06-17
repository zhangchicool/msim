library(vioplot)

scenario_dirs <- c(
    "disc_m2v", "disc_m2v_v4", "disc_g4v", "disc_g4v_v4",
    "cont_bm_i", "cont_bm_i_v4", "cont_bm_R", "cont_bm_R_v4",
    "both_bm_i_m2v", "both_bm_i_v4_m2v_v4", "both_bm_R_g4v", "both_bm_R_v4_g4v_v4"
)

scenario_dirs_mis <- c(
    "disc-mis_m2v", "disc-mis_m2v_v4", "disc-mis_g4v", "disc-mis_g4v_v4",
    "cont-mis_bm_i", "cont-mis_bm_i_v4", "cont-mis_bm_R", "cont-mis_bm_R_v4",
    "both-mis_bm_i_m2v", "both-mis_bm_i_v4_m2v_v4", "both-mis_bm_R_g4v", "both-mis_bm_R_v4_g4v_v4"
)

scenario_labels <- c(
    "D:M2v", "D:M2v_h", "D:G4v", "D:G4v_h",
    "C:I", "C:I_h", "C:R", "C:R_h",
    "B:I+M2v", "B:I_h+M2v_h", "B:R+G4v", "B:R_h+G4v_h"
)

# D=orange, C=teal, B=purple; one colour per scenario, recycled where needed
grp_col <- rep(c("#E07B39", "#3A9EC2", "#8B62B8"), each = 4)

get_project_paths <- function() {
    args <- commandArgs(trailingOnly = FALSE)
    file_arg <- "--file="
    script_arg <- grep(file_arg, args, value = TRUE)

    if (length(script_arg) > 0) {
        script_path <- normalizePath(sub(file_arg, "", script_arg[1]), mustWork = TRUE)
        figures_dir <- dirname(script_path)
    } else {
        figures_dir <- normalizePath(".", mustWork = TRUE)
    }

    project_dir <- normalizePath(file.path(figures_dir, ".."), mustWork = TRUE)
    list(
        simulation_dir = file.path(project_dir, "simulation"),
        figures_dir = figures_dir
    )
}

read_dist_tables <- function(simulation_dir, dirs) {
    lapply(dirs, function(d) {
        read.table(file.path(simulation_dir, d, "dist_t.txt"), header = TRUE)
    })
}

read_tl_tables <- function(simulation_dir, dirs) {
    lapply(dirs, function(d) {
        read.table(file.path(simulation_dir, d, "tl_estm.txt"), header = FALSE)
    })
}

plot_distance_metrics <- function(dist_tables, labels, dist_tables_mis, output_path) {
    d_qt     <- lapply(dist_tables,     function(df) df$d_qt)
    d_ci     <- lapply(dist_tables,     function(df) df$d_ci)
    d_qt_mis <- lapply(dist_tables_mis, function(df) df$d_qt)
    d_ci_mis <- lapply(dist_tables_mis, function(df) df$d_ci)

    y_qt <- c(0, max(c(unlist(d_qt), unlist(d_qt_mis)), na.rm = TRUE) * 1.05)
    y_ci <- c(0, max(c(unlist(d_ci), unlist(d_ci_mis)), na.rm = TRUE) * 1.05)

    pdf(output_path, width = 6.5, height = 6.5)
    par(mfrow = c(2, 2), mar = c(5.5, 3.5, 0.5, 0.5), mgp = c(2.2, 0.65, 0))

    do.call(vioplot, c(d_qt, list(xaxt = "n", ylim = y_qt, col = grp_col, border = "gray35")))
    axis(1, at = seq_along(labels), labels = labels, las = 2, cex.axis = 0.78)
    title(ylab = "Quartet distance")
    legend("topright", legend = "Complete", bty = "n", cex = 0.9)

    do.call(vioplot, c(d_qt_mis, list(xaxt = "n", ylim = y_qt, col = grp_col, border = "gray35")))
    axis(1, at = seq_along(labels), labels = labels, las = 2, cex.axis = 0.78)
    legend("topright", legend = "Missing", bty = "n", cex = 0.9)

    do.call(vioplot, c(d_ci, list(xaxt = "n", ylim = y_ci, col = grp_col, border = "gray35")))
    axis(1, at = seq_along(labels), labels = labels, las = 2, cex.axis = 0.78)
    title(ylab = "MCI distance")
    legend("topright", legend = "Complete", bty = "n", cex = 0.9)

    do.call(vioplot, c(d_ci_mis, list(xaxt = "n", ylim = y_ci, col = grp_col, border = "gray35")))
    axis(1, at = seq_along(labels), labels = labels, las = 2, cex.axis = 0.78)
    legend("topright", legend = "Missing", bty = "n", cex = 0.9)

    invisible(dev.off())
}

plot_resolution_vs_sja <- function(dist_tables, labels, dist_tables_mis, output_path) {
    all_tables <- c(dist_tables, dist_tables_mis)
    all_labels <- c(labels, labels)
    grp_col_pts <- adjustcolor(grp_col, alpha.f = 0.55)

    pdf(output_path, width = 6.5, height = 7.5)

    lay_mat <- matrix(c(1:12, rep(0, 4), 13:24), nrow = 7, byrow = TRUE)
    layout(lay_mat, heights = c(1, 1, 1, 0.5, 1, 1, 1))

    par(oma = c(2.5, 3.8, 0.5, 2), mgp = c(1.5, 0.3, 0), xaxs = "i", yaxs = "i")

    for (i in seq_along(all_tables)) {
        df <- all_tables[[i]]
        in_group_idx <- if (i <= 12) i else i - 12
        panel_row <- ((in_group_idx - 1) %/% 4) + 1
        panel_col <- ((in_group_idx - 1) %% 4) + 1
        is_bottom <- panel_row == 3
        is_left   <- panel_col == 1
        pt_col    <- grp_col_pts[in_group_idx]

        par(mar = c(if (is_bottom) 1.25 else 0.02, 0.02, 0.02, 0.02))

        plot(df$reso, df$sja, pch = 16, cex = 0.55, col = pt_col,
            xlim = c(0, 1), ylim = c(0.5, 1), xlab = "", ylab = "", axes = FALSE)
        box(col = "gray70")

        if (is_left)   axis(2, at = c(0.5, 0.75, 1.0), cex.axis = 0.78, tcl = -0.25)
        if (is_bottom) axis(1, at = c(0, 0.5, 1.0),    cex.axis = 0.78, tcl = -0.25)

        legend("bottomleft", legend = all_labels[i], bty = "n", cex = 1.0, inset = c(-0.03, 0.03))
    }

    mtext("SJA",       side = 2, outer = TRUE, line = 2.0, cex = 0.88, at = 0.77)
    mtext("SJA",       side = 2, outer = TRUE, line = 2.0, cex = 0.88, at = 0.23)
    mtext("Complete",  side = 4, outer = TRUE, line = 0.5, cex = 0.72, font = 1, las = 3, at = 0.77)
    mtext("Missing",   side = 4, outer = TRUE, line = 0.5, cex = 0.72, font = 1, las = 3, at = 0.23)
    mtext("Resolution",side = 1, outer = TRUE, line = 1.2, cex = 0.88)

    invisible(dev.off())
}

plot_tree_lengths <- function(simulation_dir, dirs, labels, dirs_mis, output_path) {
    true_tl <- read.table(file.path(simulation_dir, "bd.tl.txt"), header = TRUE)
    tl_tables <- read_tl_tables(simulation_dir, dirs)
    tl_tables_mis <- read_tl_tables(simulation_dir, dirs_mis)

    tl_bias     <- lapply(tl_tables,     function(df) (df$V2 - true_tl$tLength) / true_tl$tLength)
    tl_ciw      <- lapply(tl_tables,     function(df) (df$V5 - df$V4)           / true_tl$tLength)
    tl_bias_mis <- lapply(tl_tables_mis, function(df) (df$V2 - true_tl$tLength) / true_tl$tLength)
    tl_ciw_mis  <- lapply(tl_tables_mis, function(df) (df$V5 - df$V4)           / true_tl$tLength)

    y_bias <- range(c(unlist(tl_bias), unlist(tl_bias_mis)), na.rm = TRUE)
    y_ciw  <- c(0, max(c(unlist(tl_ciw), unlist(tl_ciw_mis)), na.rm = TRUE) * 1.05)

    pdf(output_path, width = 6.5, height = 6.5)
    par(mfrow = c(2, 2), mar = c(5.5, 3.5, 0.5, 0.5), mgp = c(2.2, 0.65, 0))

    do.call(vioplot, c(tl_bias, list(xaxt = "n", ylim = y_bias, col = grp_col, border = "gray35")))
    axis(1, at = seq_along(labels), labels = labels, las = 2, cex.axis = 0.78)
    title(ylab = "Relative bias")
    legend("topright", legend = "Complete", bty = "n", cex = 0.9)

    do.call(vioplot, c(tl_bias_mis, list(xaxt = "n", ylim = y_bias, col = grp_col, border = "gray35")))
    axis(1, at = seq_along(labels), labels = labels, las = 2, cex.axis = 0.78)
    legend("topright", legend = "Missing", bty = "n", cex = 0.9)

    do.call(vioplot, c(tl_ciw, list(xaxt = "n", ylim = y_ciw, col = grp_col, border = "gray35")))
    axis(1, at = seq_along(labels), labels = labels, las = 2, cex.axis = 0.78)
    title(ylab = "Relative CI width")
    legend("topright", legend = "Complete", bty = "n", cex = 0.9)

    do.call(vioplot, c(tl_ciw_mis, list(xaxt = "n", ylim = y_ciw, col = grp_col, border = "gray35")))
    axis(1, at = seq_along(labels), labels = labels, las = 2, cex.axis = 0.78)
    legend("topright", legend = "Missing", bty = "n", cex = 0.9)

    invisible(dev.off())
}

paths <- get_project_paths()
dist_tables <- read_dist_tables(paths$simulation_dir, scenario_dirs)
dist_tables_mis <- read_dist_tables(paths$simulation_dir, scenario_dirs_mis)

plot_distance_metrics(
    dist_tables,
    scenario_labels,
    dist_tables_mis,
    file.path(paths$figures_dir, "fig1_distance_metrics.pdf")
)

plot_resolution_vs_sja(
    dist_tables,
    scenario_labels,
    dist_tables_mis,
    file.path(paths$figures_dir, "fig2_sja_vs_resolution.pdf")
)

plot_tree_lengths(
    paths$simulation_dir,
    scenario_dirs,
    scenario_labels,
    scenario_dirs_mis,
    file.path(paths$figures_dir, "fig3_tree_lengths.pdf")
)

cat("Saved:\n")
cat(file.path(paths$figures_dir, "fig1_distance_metrics.pdf"), "\n")
cat(file.path(paths$figures_dir, "fig2_sja_vs_resolution.pdf"), "\n")
cat(file.path(paths$figures_dir, "fig3_tree_lengths.pdf"), "\n")
