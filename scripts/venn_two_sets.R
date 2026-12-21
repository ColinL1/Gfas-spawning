# venn_two_sets.R
# Two-set Venn diagram: count of each set inside its circle, shared count below the diagram.
# Used for Fig. 4c and Supp. Fig. 6a, c (sourced by 04 and 05).

library(ggplot2)

venn_two_sets <- function(a, b, names, fills, overlap_fill, title = NULL,
                          names_bold = FALSE, pct_digits = 0,
                          rx = 1, ry = 1, centre = 0.8,
                          outline = "#042433", outline_width = 0.8,
                          text_size = 5, name_size = 5) {
    n_a  <- length(setdiff(a, b))
    n_b  <- length(setdiff(b, a))
    n_ab <- length(intersect(a, b))
    tot  <- n_a + n_b + n_ab
    lab  <- function(n) sprintf(paste0("%d\n(%.", pct_digits, "f%%)"), n, 100 * n / tot)

    # two ellipses and their overlap
    t <- seq(0, 2 * pi, length.out = 361)
    ell <- function(cx) data.frame(x = cx + rx * cos(t), y = ry * sin(t))
    left  <- ell(-centre)
    right <- ell(centre)
    inside <- function(p, cx) ((p$x - cx) / rx)^2 + (p$y / ry)^2 <= 1
    lens <- rbind(right[inside(right, -centre), ], left[inside(left, centre), ])
    lens <- lens[order(atan2(lens$y, lens$x)), ]

    title_layer <- NULL
    if (!is.null(title)) {
        title_layer <- annotate("text", x = 0, y = ry * 1.45, label = title, size = name_size, fontface = "bold", vjust = 0)
    }

    ggplot() +
        geom_polygon(data = left, aes(x, y), fill = fills[1]) +
        geom_polygon(data = right, aes(x, y), fill = fills[2]) +
        geom_polygon(data = lens, aes(x, y), fill = overlap_fill) +
        geom_path(data = left, aes(x, y), colour = outline, linewidth = outline_width) +
        geom_path(data = right, aes(x, y), colour = outline, linewidth = outline_width) +
        annotate("segment", x = 0, xend = 0, y = 0, yend = -ry * 1.18, linewidth = outline_width * 1.2) +
        annotate("text", x = -centre - 0.35 * rx, y = 0, label = lab(n_a), size = text_size, lineheight = 0.9) +
        annotate("text", x = centre + 0.35 * rx, y = 0, label = lab(n_b), size = text_size, lineheight = 0.9) +
        annotate("text", x = 0, y = -ry * 1.18, label = lab(n_ab), size = text_size, lineheight = 0.9, vjust = 1.15) +
        annotate("text", x = c(-centre - 0.35 * rx, centre + 0.45 * rx), y = ry * 1.12, label = names,
                 size = name_size, fontface = if (names_bold) "bold" else "plain", vjust = 0) +
        title_layer +
        coord_fixed(clip = "off") +
        scale_x_continuous(limits = c(-centre - rx * 1.1, centre + rx * 1.1)) +
        scale_y_continuous(limits = c(-ry * 1.75, ry * (if (is.null(title)) 1.4 else 1.7))) +
        theme_void()
}
