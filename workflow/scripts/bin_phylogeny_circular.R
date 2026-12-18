## Bin phylogeny v2: the compact circular figure.
##
## Draws the collapsed tree (bin_phylogeny_collapse.py) as a fan with ggtree, and the annotation as ggtreeExtra
## rings: host group, phylum, a specialist band (plant polymer / chitinase / mucin), a flags band (acquired
## resistance, human / animal / plant lens, plant-associated bin) and an outer bar ring for the number of Stage 3m
## bins each clade stands for. Clade names sit on the rim, support labels only on deep nodes, and the key bins are
## numbered with a key below the plot.
##
## The specialist and flag cells are the SHARE of the clade's bin tips carrying the call, not a yes/no: a 40-bin
## clade would otherwise be "present" everywhere. The two bands sit on two separate one-hue ramps (blue for
## specialist calls, orange for flags) so the bands read apart. Host and phylum are the only categorical colours,
## host from Figure 1 (settings `hosts`), phylum from the data-visualisation reference order re-stepped to six
## all-pairs-safe hues.
##
## Rim: the 12 call-outs carry "[n] name" and are the only key in the figure. Genus clades with >= label_min_bins
## bins carry a bare number, continuing after the call-outs in rim order; <genus_key.tsv> (Supplementary Table S9)
## spells them out with their bin counts. Every other clade is unlabelled. Short ring names sit in the opening
## wedge, and the bin-count bars are on a log scale with 1, 10 and the maximum written there.
##
## Host and phylum have disjoint palettes, neutrals included (host "mixed" is a light grey, phylum "other" a dark
## one), so a colour never means two things across the two rings.
##
## usage: Rscript bin_phylogeny_circular.R <collapsed.nwk> <clades.tsv> <rings.tsv> <callouts.tsv>
##                                         <settings json> <out.pdf> <out.png> <genus_key.tsv>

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
PHYLUM_HUES <- c("#332288", "#eda100", "#00606B", "#e87ba4", "#5f8f00", "#3fb7d9")  # phylum, all-pairs validated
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

## Call-outs that land on the same clade share one position: "2, 3" rather than two overlapping numbers.
callout_tips <- callouts %>% group_by(tip) %>%
  summarise(numbers = paste(number, collapse = ","), .groups = "drop")
clades <- clades %>% left_join(callout_tips, by = "tip") %>%
  mutate(numbers = ifelse(is.na(numbers), "", numbers),
         ## The number rides on the rim label rather than in a ring of its own: a separate ring of scattered
         ## digits was unreadable, and a call-out clade is always labelled however small it is.
         rim_label = ifelse(numbers != "", paste0("[", numbers, "] ", clade_label), rim_label))

## Genus clades of >= label_min_bins bins that carry no call-out get a bare number, continuing after the
## call-outs in rim order (tree y order). Everything else stays unlabelled.
tip_y <- {
  d <- ggtree::fortify(phy); d <- d[d$isTip, c("label", "y")]; setNames(d$y, d$label)
}
clades$y_rim <- unname(tip_y[clades$tip])
to_number <- clades$named & clades$numbers == ""
ord <- order(clades$y_rim[to_number])
rim_no <- integer(nrow(clades))
rim_no[which(to_number)[ord]] <- max(callouts$number) + seq_len(sum(to_number))
clades$rim_number <- ifelse(rim_no > 0, rim_no, NA_integer_)
clades$rim_label <- ifelse(clades$numbers != "", clades$rim_label,
                           ifelse(is.na(clades$rim_number), "", as.character(clades$rim_number)))
## rim_range_labels: [[first, last], ...] (author, 27 Nov): a crowded run of rim numbers gets ONE label "first–last" at the
## clade in the middle of the run; the other clades of the run are unlabelled on the rim. Every number stays in S9
## (genus_key, built from rim_number, which is not touched).
rr <- S$rim_range_labels
if (is.matrix(rr)) rr <- lapply(seq_len(nrow(rr)), function(i) as.list(rr[i, ]))
for (rg in rr) {
  in_rg <- which(!is.na(clades$rim_number) & clades$rim_number >= rg[[1]] & clades$rim_number <= rg[[2]])
  if (length(in_rg) != rg[[2]] - rg[[1]] + 1) stop(sprintf("rim range %d-%d: %d clades", rg[[1]], rg[[2]], length(in_rg)))
  mid <- in_rg[order(clades$y_rim[in_rg])][ceiling(length(in_rg) / 2)]
  clades$rim_label[in_rg] <- ""
  clades$rim_label[mid] <- sprintf("%d-%d", rg[[1]], rg[[2]])
}
## The full key: every genus clade of >= label_min_bins bins in rim order. A genus that holds a call-out keeps
## its call-out number(s) on the rim; they are in `callout` and `number` is blank.
genus_key <- clades %>% filter(named) %>% arrange(y_rim) %>%
  transmute(number = rim_number, genus = clade_label, bins = as.integer(n_bins),
            callout = numbers, gtdb_phylum = sub("^p__", "", gtdb_phylum), clade = tip)
dir.create(dirname(out_key), showWarnings = FALSE, recursive = TRUE)
readr::write_tsv(genus_key, out_key, na = "")

## Call-outs listed in `callout_offset` sit in a crowded stretch of the rim, so they leave the rim ring and are
## drawn further out, spread apart along the rim, each tied to its clade by a leader line (below).
offset_tips <- callout_tips$tip[vapply(strsplit(callout_tips$numbers, ","),
                                       function(n) any(as.integer(n) %in% S$callout_offset), TRUE)]
if (isTRUE(S$callout_italic)) {
  ## "[n] Genus species" -> plotmath with the name in italics; bare rim numbers are left as numbers
  to_pm <- function(x) ifelse(grepl("^\\[", x),
                              paste0("'", sub("^(\\[[^]]*\\] ).*$", "\\1", x), "'*italic('",
                                     gsub("'", "", sub("^\\[[^]]*\\] ", "", x)), "')"),
                              ifelse(x == "", "''", paste0("'", x, "'")))
  clades$rim_label <- to_pm(clades$rim_label)
}
clades$offset_label <- ifelse(clades$tip %in% offset_tips, clades$rim_label, "")
clades$rim_label[clades$tip %in% offset_tips] <- if (isTRUE(S$callout_italic)) "''" else ""
## Rim labels closer than rim_stagger_tips to the last inner one move to a second, outer text ring.
blank_lab <- if (isTRUE(S$callout_italic)) "''" else ""
clades$rim_label2 <- blank_lab
if (!is.null(S$rim_stagger_tips)) {
  rows <- which(!(clades$rim_label %in% c("", "''")))
  rows <- rows[order(clades$y_rim[rows])]
  last_inner <- -Inf
  for (i in rows) {
    if (clades$y_rim[i] - last_inner < S$rim_stagger_tips) {
      clades$rim_label2[i] <- clades$rim_label[i]; clades$rim_label[i] <- blank_lab
    } else last_inner <- clades$y_rim[i]
  }
}

ITEM_LABELS <- c(plant_polymer = "plant polymer", chitinase = "chitinase", mucin = "mucin",
                 acquired_resistance = "acquired resistance", lens_human = "human lens",
                 lens_animal = "animal lens", lens_plant = "plant lens",
                 plant_associated = "plant-associated")
rings <- rings %>%
  mutate(item = factor(item, levels = names(ITEM_LABELS), labels = unname(ITEM_LABELS)),
         value = suppressWarnings(as.numeric(value)))
spec <- rings %>% filter(band == "specialist") %>% droplevels()
flag <- rings %>% filter(band == "flag") %>% droplevels()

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
             width = 1, pwidth = pw_single, offset = 0.06, colour = NA) +
  scale_fill_manual(values = host_cols, labels = host_labels, breaks = names(host_cols), na.value = BLANK,
                    name = "host group", na.translate = FALSE,
                    guide = guide_legend(order = 1, ncol = 1)) +
  new_scale_fill() +
  geom_fruit(geom = geom_tile, mapping = aes(y = label, x = 1, fill = phylum_plot),
             width = 1, pwidth = pw_single, offset = gap, colour = NA) +
  scale_fill_manual(values = phylum_cols, na.value = BLANK,
                    name = sprintf("phylum (+%d in other)", n_other_phyla), na.translate = FALSE,
                    guide = guide_legend(order = 2, ncol = 1)) +
  new_scale_fill() +
  geom_fruit(data = spec, geom = geom_tile, mapping = aes(y = tip, x = item, fill = value),
             width = 1, offset = gap * 1.4, colour = NA, pwidth = 0.11) +
  scale_fill_gradientn(colours = c(BLANK, "#b7d3f6", "#3987e5", "#184f95"),
                       values = c(0, 0.001, 0.5, 1), limits = c(0, 1), na.value = BLANK,
                       name = "specialist calls\n(share of bins)",
                       breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"),
                       guide = guide_colourbar(order = 3, direction = "horizontal", title.position = "top")) +
  new_scale_fill() +
  geom_fruit(data = flag, geom = geom_tile, mapping = aes(y = tip, x = item, fill = value),
             width = 1, offset = gap, colour = NA, pwidth = 0.18) +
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

## Clade names last, as the outermost ring, so their offset composes with the rings instead of being measured
## in tree coordinates and landing on top of them.
p <- p + geom_fruit(geom = geom_text, mapping = aes(y = label, x = 0, label = rim_label),
                    size = S$clade_label_pt / .pt, colour = INK, hjust = 0,
                    offset = gap * 2.5, pwidth = if (is.null(S$rim_stagger_tips)) 0.30 else 0.05,
                    parse = isTRUE(S$callout_italic))
if (!is.null(S$rim_stagger_tips))
  p <- p + geom_fruit(geom = geom_text, mapping = aes(y = label, x = 0, label = rim_label2),
                      size = S$clade_label_pt / .pt, colour = INK, hjust = 0,
                      offset = gap * 4, pwidth = if (is.null(S$rim_ring2_pwidth)) 0.25 else S$rim_ring2_pwidth,
                      parse = isTRUE(S$callout_italic))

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
stopifnot(length(tile_layers) == 4, length(col_layer) == as.integer(has_bars))
## Without the bar ring, the leaders and the rim are anchored on the outer edge of the flag ring.
flag_edge <- layer_x(tile_layers[4])[2]
ring_names <- data.frame(x = numeric(0), label = character(0))
for (k in 1:2) {
  r <- layer_x(tile_layers[k]); ring_names <- rbind(ring_names, data.frame(x = mean(r), label = c("host", "phylum")[k]))
}
SHORT <- c("plant polymer" = "polymer", chitinase = "chitin", mucin = "mucin", "acquired resistance" = "AMR",
           "human lens" = "human", "animal lens" = "animal", "plant lens" = "plant", "plant-associated" = "PA")
for (k in 3:4) {
  d <- built$data[[tile_layers[k]]]
  xs <- sort(unique(d$x))
  items <- levels(if (k == 3) spec$item else flag$item)
  stopifnot(length(xs) == length(items))
  ring_names <- rbind(ring_names, data.frame(x = xs, label = unname(SHORT[items])))
}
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
## Neighbouring rings are closer than one text line, so the names are staggered over three rows across the
## opening, cycling far / near / middle row from the innermost ring out (the bar ring's name always on the far
## row, clear of its ticks on the near edge).
ring_names <- ring_names[order(ring_names$x), ]
gap_y <- theta_max + 1 - n_tip
rows <- c(1, -1, 0)[(seq_len(nrow(ring_names)) - 1) %% 3 + 1]
ring_names$y <- y_mid + rows * gap_y / 3.1
ring_names$y[ring_names$label == "bins (log)"] <- y_mid + gap_y / 3.1
y_tick <- n_tip + 0.6
p <- p + geom_text(data = ring_names, aes(x = x, y = y, label = label), inherit.aes = FALSE,
                   angle = txt_angle(y_mid), size = S$ring_header_pt / .pt, colour = INK,
                   hjust = 0.5, vjust = 0.5) +
  geom_segment(data = tick_df, aes(x = x, xend = x, y = y_tick, yend = y_tick + 0.8 * y_per_deg),
               inherit.aes = FALSE, linewidth = 0.15, colour = INK_SOFT) +
  geom_text(data = tick_df, aes(x = x, y = y_tick + 1.1 * y_per_deg, label = label), inherit.aes = FALSE,
            angle = txt_angle(y_tick), hjust = 0, size = S$bar_scale_pt / .pt, colour = INK)

## --- offset call-outs with leader lines --------------------------------------------------------
## The rim text ring starts at the x of the geom_fruit text layer. Offset labels go S$callout_offset_frac of the
## tree width beyond it, spread to at least S$callout_offset_step tips apart (centred on their clades), and a
## leader ties each label to its clade.
rim_layer <- max(which(geoms == "GeomText"))       # the rim ring was the last text layer when built
rim_x <- min(built$data[[rim_layer]]$x, na.rm = TRUE)
off <- clades %>% filter(offset_label != "") %>% select(tip, y_rim, offset_label) %>% arrange(y_rim)
if (nrow(off) > 0) {
  step <- S$callout_offset_step
  ty <- off$y_rim
  for (i in seq_along(ty)[-1]) ty[i] <- max(ty[i], ty[i - 1] + step)
  ty <- ty - (mean(ty) - mean(off$y_rim))          # keep the group centred on its clades
  off$y_lab <- ty
  off$x_lab <- rim_x + S$callout_offset_frac * xr
  a <- predict(ang_fit, newdata = data.frame(y = off$y_lab))
  flip <- a > 90 & a < 270
  off$angle <- ifelse(flip, a + 180, a)
  off$hjust <- ifelse(flip, 1, 0)
  ## A segment in polar coordinates bends round the centre, so the leaders are drawn as straight lines on the
  ## page: interpolate in Cartesian space and map each point back to (x, y). Radius is proportional to
  ## x - r.range[1]; angle is linear in y (the tip-angle fit above).
  ## Each leader starts just past the longest bin-count bar, so the leaders of neighbouring clades do not cross
  ## inside the rings.
  r0 <- built$layout$panel_params[[1]]$r.range[1]
  lead_x <- max(rim_x, if (has_bars) max(bars$xmax, na.rm = TRUE) else flag_edge) + 0.004 * xr
  y_of_angle <- function(a) (a - coef(ang_fit)[1]) / coef(ang_fit)[2]
  leaders <- do.call(rbind, lapply(seq_len(nrow(off)), function(i) {
    r <- c(lead_x, off$x_lab[i] - 0.006 * xr) - r0
    a <- predict(ang_fit, newdata = data.frame(y = c(off$y_rim[i], off$y_lab[i]))) * pi / 180
    t <- seq(0, 1, length.out = 60)
    cx <- r[1] * cos(a[1]) + t * (r[2] * cos(a[2]) - r[1] * cos(a[1]))
    cy <- r[1] * sin(a[1]) + t * (r[2] * sin(a[2]) - r[1] * sin(a[1]))
    data.frame(tip = off$tip[i], x = sqrt(cx^2 + cy^2) + r0, y = unname(y_of_angle(atan2(cy, cx) * 180 / pi)))
  }))
  p <- p +
    geom_path(data = leaders, aes(x = x, y = y, group = tip),
              inherit.aes = FALSE, linewidth = 0.18, colour = INK_SOFT) +
    geom_text(data = off, aes(x = x_lab, y = y_lab, label = offset_label, angle = angle, hjust = hjust),
              inherit.aes = FALSE, size = S$clade_label_pt / .pt, colour = INK, parse = isTRUE(S$callout_italic))
}

## --- key ---------------------------------------------------------------------------------
ring_line <- c(
  paste0("Rings, inner to outer: host group | phylum | specialist calls (",
         paste(unname(ITEM_LABELS[1:3]), collapse = ", "), ") | flags (",
         paste(unname(ITEM_LABELS[4:7]), collapse = ", "), ", plant-associated = PA)"),
  paste0("| Stage 3m bins per clade, log scale (max ", n_max, "). Cells = share of the clade's bin tips ",
         "carrying the call. Support on nodes with >= ", S$support_min_tips, " tips."),
  paste0("Rim: call-outs [n] are named and keyed below; genera with >= ", S$label_min_bins,
         " bins are numbered (", min(genus_key$number, na.rm = TRUE), "-", max(genus_key$number, na.rm = TRUE),
         "; key in Supplementary Table S9); other clades are unlabelled."))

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

## key_in_figure: short -> the 12 call-outs under the tree, names in italics (the numbered key 13-63 is S9).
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
cat(sprintf("host groups: %d; phyla coloured: %d (+%d in other)\n",
            length(hosts), length(phyla), n_other_phyla))
cat(sprintf("genus clades >= %d bins: %d (%d numbered, %d carry a call-out); unlabelled clades: %d\n",
            S$label_min_bins, nrow(genus_key), sum(!is.na(genus_key$number)), sum(genus_key$callout != ""),
            sum(clades$rim_label == "")))
cat(sprintf("call-outs: %d at %d clades\n", nrow(callouts), nrow(callout_tips)))
cat(sprintf("support labels (>= %d tips, >= %.2f): %d\n", S$support_min_tips, S$support_min, nrow(sup_xy)))
cat(sprintf("figure: %.0f x %.0f mm\n", S$max_mm, S$max_mm))
