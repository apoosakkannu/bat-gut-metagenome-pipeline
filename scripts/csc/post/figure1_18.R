## Patch 18: Figure 1, the circular bin tree (a copy of the first manuscript's bin_phylogeny_circular.R, changed as
## Anbu asked on 14 Dec; docs/csc/post/p18_figure1.md).
##
## Draws the collapsed tree as a fan with ggtree and the annotation as ggtreeExtra rings: diet, phylum, a flag band
## (acquired resistance, human / veterinary / plant lens) and, when show_bin_bars is on, an outer bar ring for the number
## of bins each clade stands for (figure1_18.py recount). The flag cells are the SHARE of the clade's bin tips carrying
## the call. The specialist band of the first manuscript is not drawn. Patch 54 (Anbu, 19 Dec): no plant-associated
## (PA) column; its rows stay in circular_rings.tsv and bin_phylogeny_clades.tsv and are dropped here.
##
## Rim: genus clades with >= label_min_bins bins carry their name in italics (no numbers); the call-outs carry
## "[n] name", all drawn off the rim with leader lines and keyed below the tree. <genus_key.tsv> (S2b) lists the
## named genus clades with their bins. Ring names sit horizontally in the opening wedge, one row each.
##
## usage: Rscript figure1_18.R <collapsed.nwk> <clades.tsv> <rings.tsv> <callouts.tsv>
##                             <settings json> <out.pdf> <out.png> <genus_key.tsv>

suppressPackageStartupMessages({
  library(ggtree); library(ggtreeExtra); library(ggplot2); library(ggnewscale)
  library(dplyr); library(readr); library(treeio); library(jsonlite); library(ragg)
})

args <- commandArgs(trailingOnly = TRUE)
nwk <- args[1]; clades_f <- args[2]; rings_f <- args[3]; callouts_f <- args[4]
S <- fromJSON(args[5], simplifyVector = TRUE)$circular
out_pdf <- args[6]; out_png <- args[7]; out_key <- args[8]

INK <- "#1a1a19"; INK_SOFT <- "#52514e"; SURFACE <- "#fcfcfb"
OTHER <- "#9b9a94"; BLANK <- "#eeedea"
PHYLUM_HUES <- c("#6a3d9a", "#eda100", "#2f4858", "#e87ba4", "#5f8f00", "#3fb7d9")  # phylum, all-pairs validated
PHYLUM_OTHER <- "#5f5e5a"

phy <- ape::read.tree(nwk)
clades <- readr::read_tsv(clades_f, show_col_types = FALSE, progress = FALSE)
rings <- readr::read_tsv(rings_f, show_col_types = FALSE, progress = FALSE)
callouts <- readr::read_tsv(callouts_f, show_col_types = FALSE, progress = FALSE)

stopifnot(setequal(phy$tip.label, clades$tip))

## Support per internal node, and how many tips sit below it, straight off the edge matrix: ape's node
## numbering is the only thing ggtree's node ids agree with.
n_tip <- ape::Ntip(phy)
tips_below <- integer(n_tip + phy$Nnode)
tips_below[seq_len(n_tip)] <- 1L
post <- ape::reorder.phylo(phy, "postorder")
for (i in seq_len(nrow(post$edge))) {
  tips_below[post$edge[i, 1]] <- tips_below[post$edge[i, 1]] + tips_below[post$edge[i, 2]]
}
support_df <- data.frame(node = n_tip + seq_len(phy$Nnode),
                         support = suppressWarnings(as.numeric(phy$node.label)))
support_df$tips_below <- tips_below[support_df$node]
deep_df <- support_df[!is.na(support_df$support) &
                        support_df$support >= S$support_min &
                        support_df$tips_below >= S$support_min_tips, ]

## --- colours --------------------------------------------------------------------------
## Host colours and names are Figure 1's (settings `hosts`, in its order); every host in the clade table must be
## listed there.
host_set <- S$hosts
hosts <- clades %>% filter(!is.na(host_group), host_group != "", host_group != "mixed") %>%
  distinct(host_group) %>% pull(host_group)
missing_hosts <- setdiff(hosts, host_set$host)
if (length(missing_hosts) > 0) stop("hosts without a colour in settings: ", paste(missing_hosts, collapse = ", "))
host_cols <- c(setNames(host_set$colour, host_set$host), mixed = OTHER)
host_labels <- c(setNames(host_set$label, host_set$host), mixed = "mixed")

phyla <- clades %>% filter(!is.na(gtdb_phylum), gtdb_phylum != "") %>%
  count(gtdb_phylum, sort = TRUE) %>% head(length(PHYLUM_HUES)) %>% pull(gtdb_phylum)
n_other_phyla <- length(setdiff(na.omit(unique(clades$gtdb_phylum)), c(phyla, "")))
phylum_cols <- setNames(PHYLUM_HUES[seq_along(phyla)], phyla)

clades <- clades %>%
  mutate(host_plot = ifelse(host_group %in% names(host_cols), host_group, NA_character_),
         phylum_plot = ifelse(gtdb_phylum %in% phyla, sub("^p__", "", gtdb_phylum),
                              ifelse(is.na(gtdb_phylum) | gtdb_phylum == "", NA_character_, "other")),
         clade_label = ifelse(is.na(clade_label), "", clade_label),
         named = clade_level == "genus" & !is.na(n_bins) & n_bins >= S$label_min_bins,
         rim_label = ifelse(named, clade_label, ""))
names(phylum_cols) <- sub("^p__", "", names(phylum_cols))
phylum_cols["other"] <- PHYLUM_OTHER
stopifnot(length(intersect(toupper(host_cols), toupper(phylum_cols))) == 0)

## Call-outs that land on the same clade share one position. A call-out reads "[n] <call-out label>" (the species),
## not the clade's genus.
callout_tips <- callouts %>% group_by(tip) %>%
  summarise(numbers = paste(number, collapse = ","), co_label = paste(label, collapse = ", "), .groups = "drop")
clades <- clades %>% left_join(callout_tips, by = "tip") %>%
  mutate(numbers = ifelse(is.na(numbers), "", numbers),
         rim_label = ifelse(numbers != "", paste0("[", numbers, "] ", co_label), rim_label))
tip_y <- {
  d <- ggtree::fortify(phy); d <- d[d$isTip, c("label", "y")]; setNames(d$y, d$label)
}
clades$y_rim <- unname(tip_y[clades$tip])
## S2b: every genus clade named on the rim (>= label_min_bins bins), in rim order, with its bins; `callout` holds the
## call-out number(s) when a call-out sits on the clade (its rim label is then the call-out's).
genus_key <- clades %>% filter(named) %>% arrange(y_rim) %>%
  transmute(genus = clade_label, bins = as.integer(n_bins), callout = numbers,
            gtdb_phylum = sub("^p__", "", gtdb_phylum), clade = tip)
dir.create(dirname(out_key), showWarnings = FALSE, recursive = TRUE)
readr::write_tsv(genus_key, out_key, na = "")

## Every rim label (named genus clades and call-outs) sits on ONE text ring just outside the outermost ring, read
## outwards (flipped on the left half so it never runs back over the rings), spread along the rim to at least
## rim_spacing_deg apart; a call-out is always tied to its clade by a leader line, a genus name only when the
## spreading moved it off its clade.
if (isTRUE(S$callout_italic)) {
  ## "[n] Genus species" -> plotmath with the name in italics; a genus name on the rim is italic as a whole
  to_pm <- function(x) ifelse(grepl("^\\[", x),
                              paste0("'", sub("^(\\[[^]]*\\] ).*$", "\\1", x), "'*italic('",
                                     gsub("'", "", sub("^\\[[^]]*\\] ", "", x)), "')"),
                              ifelse(x == "", "''", paste0("italic('", gsub("'", "", x), "')")))
  clades$rim_pm <- to_pm(clades$rim_label)
} else clades$rim_pm <- clades$rim_label

ITEM_LABELS <- c(plant_polymer = "plant polymer", chitinase = "chitinase", mucin = "mucin",
                 acquired_resistance = "acquired resistance", lens_human = "human lens",
                 lens_animal = "veterinary lens", lens_plant = "plant lens")  # patch 54: animal -> veterinary
## Patch 54: the collapse step still writes a plant_associated flag column; Figure 1 does not draw it.
FLAG_DROP <- "plant_associated"
rings <- rings %>% filter(!item %in% FLAG_DROP) %>%
  mutate(item = factor(item, levels = names(ITEM_LABELS), labels = unname(ITEM_LABELS)),
         value = suppressWarnings(as.numeric(value)))
stopifnot(!anyNA(rings$item))
flag <- rings %>% filter(band == "flag") %>% droplevels()
stopifnot(identical(levels(flag$item), unname(ITEM_LABELS[4:7])))

## --- geometry -------------------------------------------------------------------------
## Ring widths are fractions of the tree's own x range, not millimetres: ggtreeExtra places every ring in tree
## coordinates, and a fixed millimetre width collapses to a hairline on a tree a few substitutions deep.
mm <- function(x) x / 25.4

BAR_STUB <- 0.15
clades$bar_len <- ifelse(!is.na(clades$n_bins) & clades$n_bins > 0, log10(clades$n_bins) + BAR_STUB, NA_real_)
OPEN <- S$open_angle
## One font family for every text, so the PNG (ragg) and the PDF (cairo) both have the italic face.
if (!is.null(S$font_family)) {
  update_geom_defaults("text", list(family = S$font_family))
  update_geom_defaults("label", list(family = S$font_family))
}

p <- ggtree(phy, layout = "fan", open.angle = OPEN, size = 0.22, colour = INK_SOFT) %<+% clades
xr <- max(p$data$x, na.rm = TRUE)
## Every ring is sized with `pwidth` (a fraction of the tree's width) and `width = 1` (one tile per row of the
## ring's own panel). Giving a tile a width in tree coordinates instead collapses it to a hairline, because the
## tree is only a few substitutions deep.
pw_single <- 0.05            # a single-value ring (host, phylum)
gap <- 0.012                 # offset between rings, as a fraction of the tree width

## support labels on deep nodes only, or (support_on_callouts_only) on the node above each named call-out clade
if (isTRUE(S$support_on_callouts_only)) {
  co_tips <- match(unique(callouts$tip), phy$tip.label)
  co_nodes <- unique(phy$edge[phy$edge[, 2] %in% co_tips, 1])
  deep_df <- support_df[support_df$node %in% co_nodes & !is.na(support_df$support), ]
}
sup_xy <- merge(deep_df, p$data[, c("node", "x", "y")], by = "node")
## Labels on nodes that sit close together are stacked: the k-th close label goes k lines further from its node.
sup_xy <- sup_xy[order(sup_xy$y), ]
sup_xy$vj <- -0.45
k <- 0
for (i in seq_len(nrow(sup_xy))[-1]) {
  near <- abs(sup_xy$y[i] - sup_xy$y[i - 1]) < 6 & abs(sup_xy$x[i] - sup_xy$x[i - 1]) < 0.2 * max(p$data$x)
  k <- if (near) k + 1 else 0
  sup_xy$vj[i] <- if (k %% 2 == 1) 1.45 + 1.8 * (k %/% 2) else -0.45 - 1.8 * (k %/% 2)
}
p <- p + (if (isTRUE(S$support_on_background))
  ## a background-coloured box behind each value, so it reads over the branches
  geom_label(data = sup_xy, aes(x = x, y = y, label = sprintf("%.2f", support), vjust = vj),
             inherit.aes = FALSE, size = S$support_pt / .pt, colour = INK, fill = SURFACE,
             label.size = 0, label.padding = unit(0.4, "mm"), hjust = 1.1)
else
  p <- p + geom_text(data = sup_xy, aes(x = x, y = y, label = sprintf("%.2f", support), vjust = vj),
                   inherit.aes = FALSE, size = S$support_pt / .pt, colour = INK_SOFT,
                   hjust = 1.15))

## The bands carry no in-plot axis text: every ring's axis label lands in the same open-angle wedge, where the
## eight item names and the bar scale overprint each other. The ring order is spelled out in the caption instead.
p <- p +
  geom_fruit(geom = geom_tile, mapping = aes(y = label, x = 1, fill = host_plot),
             width = pw_single * xr, pwidth = pw_single, offset = 0.06, colour = NA) +
  scale_fill_manual(values = host_cols, labels = host_labels, breaks = names(host_cols), na.value = BLANK,
                    name = if (is.null(S$host_legend_title)) "diet" else S$host_legend_title,
                    na.translate = FALSE,
                    guide = guide_legend(order = 1, ncol = 1)) +
  new_scale_fill() +
  geom_fruit(geom = geom_tile, mapping = aes(y = label, x = 1, fill = phylum_plot),
             width = pw_single * xr, pwidth = pw_single, offset = gap, colour = NA) +
  scale_fill_manual(values = phylum_cols, na.value = BLANK,
                    name = sprintf("phylum (+%d in other)", n_other_phyla), na.translate = FALSE,
                    guide = guide_legend(order = 2, ncol = 1)) +
  new_scale_fill() +
  ## Patch 18: no specialist band (plant polymer, chitinase, mucin); the flag band follows the phylum ring.
  ## Patch 18: the cell width is the column spacing in tree units (pwidth x tree width over the gaps between the
  ## columns). The first manuscript's `width = 1` made each cell about ten columns wide in this tree, so a flagged
  ## cell ran out over the outer columns and rings.
  ## Patch 54: the band is 0.045 tree widths per column gap (0.18 over patch 18's five columns), so the four columns
  ## keep patch 18's cell size and spacing and the band is one column narrower.
  geom_fruit(data = flag, geom = geom_tile, mapping = aes(y = tip, x = item, fill = value),
             width = 0.045 * xr, offset = gap * 3, colour = NA,
             pwidth = 0.045 * max(1, nlevels(flag$item) - 1)) +
  scale_fill_gradientn(colours = c(BLANK, "#f8c9b3", "#eb6834", "#9c3a12"),
                       values = c(0, 0.001, 0.5, 1), limits = c(0, 1), na.value = BLANK,
                       name = "flags\n(share of bins)",
                       breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"),
                       guide = guide_colourbar(order = 4, direction = "horizontal", title.position = "top")) +
  new_scale_fill()
## show_bin_bars: false (author, 27 Nov) drops the outer bins-per-clade bar ring and gives its radius to the tree.
if (!identical(S$show_bin_bars, FALSE))
  ## log10 bar with a stub so a 1-bin clade still shows: length = log10(n) + BAR_STUB
  p <- p + geom_fruit(geom = geom_col, mapping = aes(y = label, x = bar_len),
                      fill = INK_SOFT, width = 0.7, offset = gap * 1.6, pwidth = 0.13)

## --- ring names in the opening wedge -----------------------------------------------------
## Read each ring's radial position back from the built plot (ggtreeExtra places rings in tree coordinates), and
## write a short name, vertical, at the middle of the opening. Bar-axis ticks (1, 10, max) sit just under it.
built <- ggplot_build(p)
theta_max <- built$layout$panel_params[[1]]$theta.range[2]
n_layers <- length(built$data)
layer_x <- function(i) { d <- built$data[[i]]; c(min(d$xmin, d$x, na.rm = TRUE), max(d$xmax, d$x, na.rm = TRUE)) }
geoms <- vapply(p$layers, function(l) class(l$geom)[1], "")
tile_layers <- which(grepl("GeomTile$", geoms))
col_layer <- which(geoms == "GeomCol")
has_bars <- !identical(S$show_bin_bars, FALSE)
n_max <- max(clades$n_bins, na.rm = TRUE)
stopifnot(length(tile_layers) == 3, length(col_layer) == as.integer(has_bars))
## Without the bar ring, the leaders and the rim are anchored on the outer edge of the flag ring.
flag_edge <- layer_x(tile_layers[3])[2]
## Patch 18: the first manuscript's `width = 1` drew every ring about one tree width deep, so each ring covered the
## next; the widths are now in tree units and the rings must not overlap.
for (k in 2:3) if (layer_x(tile_layers[k])[1] < layer_x(tile_layers[k - 1])[2] - 1e-9)
  stop(sprintf("ring %d overlaps ring %d", k, k - 1))
ring_names <- data.frame(x = numeric(0), label = character(0))
for (k in 1:2) {
  r <- layer_x(tile_layers[k]); ring_names <- rbind(ring_names, data.frame(x = mean(r), label = c("diet", "phylum")[k]))
}
SHORT <- c("plant polymer" = "polymer", chitinase = "chitin", mucin = "mucin", "acquired resistance" = "AMR",
           "human lens" = "human", "veterinary lens" = "veterinary", "plant lens" = "plant")
d <- built$data[[tile_layers[3]]]
xs <- sort(unique(d$x))
items <- levels(flag$item)
stopifnot(length(xs) == length(items))
ring_names <- rbind(ring_names, data.frame(x = xs, label = unname(SHORT[items])))
if (has_bars) {
bars <- built$data[[col_layer]]
bar0 <- min(bars$xmin, na.rm = TRUE)
bar_scale <- (max(bars$xmax, na.rm = TRUE) - bar0) / max(clades$bar_len, na.rm = TRUE)
ticks <- c(1, 10, n_max)
tick_df <- data.frame(x = bar0 + (log10(ticks) + BAR_STUB) * bar_scale,
                      label = c("1", "10", sprintf("max %d", n_max)))
ring_names <- rbind(ring_names, data.frame(x = bar0 + diff(range(c(bar0, max(bars$xmax)))) / 2,
                                           label = "bins (log)"))
} else {
  tick_df <- data.frame(x = numeric(0), label = character(0))
}
## The opening runs from the last tip (y = N) round to y = theta_max + 1, where the first tip sits. Ring names
## go tangentially across its middle, so each reads across its own ring; the bar ticks hang off the last tip.
y_per_deg <- theta_max / 360
y_mid <- (n_tip + theta_max + 1) / 2
tip_ang <- p$data[p$data$isTip, c("y", "angle")]
ang_fit <- lm(angle ~ y, data = tip_ang)
txt_angle <- function(y) unname(predict(ang_fit, newdata = data.frame(y = y))) + 90
## Patch 18: the names are horizontal on the page, one row each across the opening (a staircase, innermost ring
## on the row nearest the first tip), each centred on its own ring, so no two names share a row.
ring_names <- ring_names[order(ring_names$x), ]
gap_y <- theta_max + 1 - n_tip
n_rn <- nrow(ring_names)
ring_names$y <- theta_max + 1 - 0.85 * gap_y * seq_len(n_rn) / (n_rn + 1)
y_tick <- n_tip + 0.6
p <- p + geom_text(data = ring_names, aes(x = x, y = y, label = label), inherit.aes = FALSE,
                   angle = 0, size = S$ring_header_pt / .pt, colour = INK,
                   hjust = 0.5, vjust = 0.5) +
  geom_segment(data = tick_df, aes(x = x, xend = x, y = y_tick, yend = y_tick + 0.8 * y_per_deg),
               inherit.aes = FALSE, linewidth = 0.15, colour = INK_SOFT) +
  geom_text(data = tick_df, aes(x = x, y = y_tick + 1.1 * y_per_deg, label = label), inherit.aes = FALSE,
            angle = txt_angle(y_tick), hjust = 0, size = S$bar_scale_pt / .pt, colour = INK)

## --- rim labels and leader lines ---------------------------------------------------------
outer_edge <- if (has_bars) max(bars$xmax, na.rm = TRUE) else flag_edge
lead_x <- outer_edge + 0.004 * xr
rim_x <- outer_edge + (if (is.null(S$rim_gap_frac)) 0.05 else S$rim_gap_frac) * xr
lab <- clades %>% filter(rim_label != "") %>% transmute(tip, y_rim, label = rim_pm, callout = numbers != "") %>%
  arrange(y_rim)
if (nrow(lab) > 0) {
  step <- (if (is.null(S$rim_spacing_deg)) 2.5 else S$rim_spacing_deg) * y_per_deg
  ## Push each label at least `step` past the previous one, then centre every chain of pushed labels on its clades,
  ## and repeat until no two labels are closer than `step` (a centred chain can meet the next one).
  ty <- lab$y_rim
  for (pass in 1:50) {
    for (i in seq_along(ty)[-1]) ty[i] <- max(ty[i], ty[i - 1] + step)
    chain <- cumsum(c(TRUE, diff(ty) > step + 1e-9))
    for (g in unique(chain)) {
      k <- which(chain == g)
      ty[k] <- ty[k] - (mean(ty[k]) - mean(lab$y_rim[k]))
    }
    if (all(diff(ty) >= step - 1e-6)) break
  }
  ## Keep the labels out of the opening wedge.
  lo <- 1 - 0.3 * step; hi <- n_tip + 0.3 * step
  if (min(ty) < lo) ty <- ty + (lo - min(ty))
  if (max(ty) > hi) ty <- ty - (max(ty) - hi)
  lab$y_lab <- ty
  a <- predict(ang_fit, newdata = data.frame(y = lab$y_lab))
  flip <- (a %% 360) > 90 & (a %% 360) < 270
  lab$angle <- ifelse(flip, a + 180, a)
  lab$hjust <- ifelse(flip, 1, 0)
  lab$x_lab <- rim_x
  ## A segment in polar coordinates bends round the centre, so the leaders are drawn as straight lines on the
  ## page: interpolate in Cartesian space and map each point back to (x, y).
  r0 <- built$layout$panel_params[[1]]$r.range[1]
  y_of_angle <- function(a) (a - coef(ang_fit)[1]) / coef(ang_fit)[2]
  moved <- abs(lab$y_lab - lab$y_rim) > 0.25 * step
  with_leader <- which(lab$callout | moved)
  leaders <- do.call(rbind, lapply(with_leader, function(i) {
    r <- c(lead_x, rim_x - 0.006 * xr) - r0
    aa <- predict(ang_fit, newdata = data.frame(y = c(lab$y_rim[i], lab$y_lab[i]))) * pi / 180
    t <- seq(0, 1, length.out = 60)
    cx <- r[1] * cos(aa[1]) + t * (r[2] * cos(aa[2]) - r[1] * cos(aa[1]))
    cy <- r[1] * sin(aa[1]) + t * (r[2] * sin(aa[2]) - r[1] * sin(aa[1]))
    data.frame(tip = lab$tip[i], x = sqrt(cx^2 + cy^2) + r0, y = unname(y_of_angle(atan2(cy, cx) * 180 / pi)))
  }))
  if (!is.null(leaders) && nrow(leaders) > 0)
    p <- p + geom_path(data = leaders, aes(x = x, y = y, group = tip),
                       inherit.aes = FALSE, linewidth = 0.18, colour = INK_SOFT)
  p <- p + geom_text(data = lab, aes(x = x_lab, y = y_lab, label = label, angle = angle, hjust = hjust),
                     inherit.aes = FALSE, size = S$clade_label_pt / .pt, colour = INK,
                     parse = isTRUE(S$callout_italic))
}

## --- key ---------------------------------------------------------------------------------
ring_line <- c(
  paste0("Rings, inner to outer: diet | phylum | flags (", paste(unname(ITEM_LABELS[4:7]), collapse = ", "),
         ")", if (has_bars) paste0(" | bins per clade, log scale (max ", n_max, ")") else "",
         ". Cells = share of the clade's bin tips carrying the call."),
  paste0("Rim: genus clades with >= ", S$label_min_bins, " bins are named; call-outs [n] are keyed below."))

callouts$note[is.na(callouts$note)] <- ""
key_lines <- sprintf("[%d] %s%s", callouts$number, callouts$label,
                     ifelse(callouts$note == "", "", paste0(": ", callouts$note)))
ncol_key <- 2
rows_key <- ceiling(length(key_lines) / ncol_key)
w_key <- max(nchar(key_lines))
key_grid <- sapply(seq_len(rows_key), function(i) {
  paste(formatC(na.omit(key_lines[i + (seq_len(ncol_key) - 1) * rows_key]), width = -w_key), collapse = "  ")
})
key_text <- paste(c(ring_line, "", key_grid), collapse = "\n")

if (identical(S$key_in_figure, FALSE) || identical(S$key_in_figure, "short")) key_text <- NULL
p <- p +
  labs(caption = key_text) +
  theme(plot.background = element_rect(fill = SURFACE, colour = NA),
        panel.background = element_rect(fill = SURFACE, colour = NA),
        legend.background = element_blank(), legend.key = element_blank(),
        legend.position = if (is.null(S$legend_position)) "right" else S$legend_position,
        legend.box = if (identical(S$legend_position, "bottom")) "horizontal" else "vertical",
        text = if (is.null(S$font_family)) element_text() else element_text(family = S$font_family),
        legend.box.just = "left", legend.margin = margin(0, 0, 0, 0),
        legend.title = element_text(size = S$legend_pt, colour = INK, face = "bold"),
        legend.text = element_text(size = S$legend_pt, colour = INK_SOFT),
        legend.key.size = unit(2.6, "mm"), legend.spacing.x = unit(2, "mm"),
        plot.caption = element_text(size = S$callout_pt, colour = INK_SOFT, hjust = 0, family = "mono",
                                    margin = margin(t = 1.5, unit = "mm")),
        plot.margin = margin(2, 2, 2, 2, unit = "mm")) +
  guides(colour = "none")

## key_in_figure: short -> the call-outs under the tree, names in italics.
if (identical(S$key_in_figure, "short")) {
  pm_name <- function(x) {
    nm <- sub(" \\(.*$", "", x); rest <- ifelse(grepl(" \\(", x), sub("^[^(]*", "", x), "")
    paste0("italic('", gsub("'", "", nm), "')", ifelse(rest == "", "", paste0("~'", rest, "'")))
  }
  kl <- paste0("'[", callouts$number, "]'~", pm_name(callouts$label),
               ifelse(callouts$note == "", "", paste0("*': ", gsub("'", "", callouts$note), "'")))
  ncol_k <- if (is.null(S$short_key_columns)) 1 else S$short_key_columns
  nrow_k <- ceiling(length(kl) / ncol_k)
  kd <- data.frame(lab = kl, x = (seq_along(kl) - 1) %/% nrow_k, y = -((seq_along(kl) - 1) %% nrow_k))
  key_plot <- ggplot(kd, aes(x = x, y = y, label = lab)) +
    geom_text(parse = TRUE, hjust = 0, size = S$callout_pt / .pt, colour = INK_SOFT) +
    scale_x_continuous(limits = c(0, ncol_k), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-nrow_k + 0.5, 0.5), expand = c(0, 0)) +
    theme_void() + theme(plot.background = element_rect(fill = SURFACE, colour = NA))
  key_mm <- nrow_k * S$callout_pt * 0.42 + 3
  total_mm <- if (is.null(S$height_mm)) S$max_mm else S$height_mm
  p <- patchwork::wrap_plots(p, key_plot, ncol = 1, heights = c(total_mm - key_mm, key_mm))
}
side <- mm(S$max_mm)
height <- if (is.null(S$height_mm)) side else mm(S$height_mm)
ggsave(out_pdf, p, width = side, height = height, units = "in", device = cairo_pdf, bg = SURFACE)
ggsave(out_png, p, width = side, height = height, units = "in", dpi = S$png_dpi,
       device = ragg::agg_png, bg = SURFACE)

cat(sprintf("clades drawn: %d\n", nrow(clades)))
cat(sprintf("diets: %d; phyla coloured: %d (+%d in other)\n", length(hosts), length(phyla), n_other_phyla))
cat(sprintf("genus clades named on the rim (>= %d bins): %d (%d carry a call-out); bins in them: %d of %d\n",
            S$label_min_bins, nrow(genus_key), sum(genus_key$callout != ""), sum(genus_key$bins),
            sum(clades$n_bins, na.rm = TRUE)))
cat(sprintf("call-outs: %d at %d clades\n", nrow(callouts), nrow(callout_tips)))
cat(sprintf("support labels (>= %d tips, >= %.2f): %d\n", S$support_min_tips, S$support_min, nrow(sup_xy)))
cat(sprintf("figure: %.0f x %.0f mm\n", S$max_mm, if (is.null(S$height_mm)) S$max_mm else S$height_mm))
