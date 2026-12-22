# Device-measured text and fixed side columns keep labels clear of the points.
# All sizes are in millimetres or typographic points, independent of output dpi.
volcano_palette <- c(down="#12669F", other="#9EAFBB", up="#BF421F")
volcano_title <- c(gene="DESeq2", gsea="GSEA", gsva="GSVA  /  limma")
volcano_width <- 202
volcano_height <- 137

volcano_fit <- function(value, width, gp, lines=1L) {
  # Return at most 'lines' measured lines. The table retains the complete text.
  if (!nzchar(value)) return("")
  measure <- function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(s, gp=gp)), "mm", valueOnly=TRUE)
  if (measure(value) <= width) return(value)
  suffix <- if (lines == 1L) "..." else ""
  lo <- 0L
  hi <- nchar(value)
  while (hi-lo > 1L) {
    mid <- floor((lo+hi)/2)
    if (measure(paste0(substr(value, 1, mid), suffix)) <= width) lo <- mid else hi <- mid
  }
  if (lines == 1L) return(paste0(trimws(substr(value, 1, lo)), suffix))
  part <- substr(value, 1, lo)
  space <- max(gregexpr("[[:space:]]", part)[[1]])
  # Never leave a partial word on a line when a word boundary is available.
  if (space > 0L) lo <- space
  paste(trimws(substr(value, 1, lo)),
        volcano_fit(trimws(substring(value, lo+1L)), width, gp, lines-1L), sep="\n")
}

volcano_label_y <- function(y, bottom, top, gap) {
  if (!length(y)) return(y)
  # Project into ordered non-overlapping slots without dependence on the graphics device.
  offset <- (seq_along(y)-1L)*gap
  fit <- if (length(y) == 1L) y else stats::isoreg(y-offset)$yf
  pmin(top - max(offset), pmax(bottom, fit)) + offset
}

volcano_draw <- function(item, axes, style, rails=TRUE) {
  s <- item$stat
  d <- item$points
  method <- s$method
  gene <- method == "gene"
  ink <- "#162F41"
  muted <- "#506674"
  pale <- "#D4DFE5"
  size <- style$font_size
  gp <- function(color=ink, scale=1, face="plain")
    grid::gpar(fontfamily=style$font_family, fontsize=size*scale, col=color, fontface=face, lineheight=1.01)
  text <- function(x, y, label, color=ink, scale=1, face="plain", just="centre", width=0) {
    g <- gp(color, scale, face)
    if (width > 0) label <- volcano_fit(label, width, g)
    grid::grid.text(label, x=x, y=y, just=c(just,"centre"), gp=g)
  }
  segment <- function(x, y, x2, y2, color=pale, weight=.8, type="solid") {
    grid::grid.segments(x, y, x2, y2, gp=grid::gpar(col=color, lwd=weight, lty=type, lineend="round"))
  }
  dot <- function(x, y, color, mm, outline=NA) {
    grid::grid.points(x, y, default.units="npc", pch=21, size=grid::unit(mm, "mm"),
                      gp=grid::gpar(col=outline, fill=color, lwd=.75))
  }
  left <- if (rails) .248 else .088
  right <- if (rails) .752 else .96
  bottom <- .17
  top <- .795
  px <- function(x) left + (x/axes$x+1)*(right-left)/2
  py <- function(y) bottom + y/axes$y*(top-bottom)
  label <- unname(volcano_title[method])
  detail <- if (gene) s$definition else paste(s$annotation_source, s$collection, s$definition, sep="   /   ")
  header <- paste(label, s$contrast_id, sep="   ·   ")
  title_size <- if (volcano_fit(header, 119, gp(ink,1.22,"bold")) == header) 1.22 else 1.0
  text(.028, .949, header, ink, title_size, "bold", "left", 119)
  subtitle_size <- if (volcano_fit(detail, 119, gp(muted,.96)) == detail) .96 else .83
  subtitle <- volcano_fit(detail, 119, gp(muted,subtitle_size), 2L)
  text(.028, .893, subtitle, muted, subtitle_size, just="left")
  legend <- if (gene) c("Down","Other","Up") else c("Negative","Other","Positive")
  counts <- c(s$negative, s$other, s$positive)
  for (i in 1:3) {
    x <- c(.675, .793, .912)[i]
    color <- unname(volcano_palette[i])
    dot(x-.036, .945, color, 2.45)
    text(x-.019, .945, legend[i], muted, .86, just="left")
    text(x-.018, .894, format(counts[i], big.mark=",", scientific=FALSE),
         if (i == 2) muted else color, 1.12, "bold", "left")
  }
  segment(.028, .854, .972, .854, pale)
  text(left, .823, expression(-log[10]("adjusted P")), muted, .86, just="left")
  if (s$floored > 0)
    text(right, .823, paste(s$floored, "at display floor 1e-300"), muted, .8, just="right")
  yt <- py(axes$yt)
  segment(left, yt, right, yt, "#E3EBEF", .7)
  segment(left, bottom, right, bottom, "#869BA9")
  segment(px(0), bottom, px(0), top, "#B4C1C9", .82)
  if (gene && s$min_abs_log2fc > 0) {
    cuts <- px(c(-1, 1)*s$min_abs_log2fc)
    segment(cuts, bottom, cuts, top, "#82929D", .8, "33")
  }
  level <- py(-log10(s$alpha))
  segment(left, level, right, level, "#718693", .9, "33")
  for (key in c("other","down","up")) {
    k <- which(d$direction == key)
    if (!length(k)) next
    neutral <- key == "other"
    color <- grDevices::adjustcolor(volcano_palette[key], alpha.f=if (neutral) .54 else .79)
    diameter <- if (neutral) 1.38 else 1.75
    dot(px(d$effect[k]), py(d$score[k]), color, if (nrow(d)<100L) 1.5*diameter else diameter)
  }
  if (!nrow(d)) {
    grid::grid.rect(.5, .5, width=.45, height=.075, gp=grid::gpar(fill="white", col=NA))
    text(.5, .5, "No finite effects with adjusted P values", muted, .94)
  }
  for (key in c("down", "up")) {
    lab <- item$labels[item$labels$direction == key, , drop=FALSE]
    if (!nrow(lab)) next
    negative <- key == "down"
    lab <- lab[order(lab$score, abs(lab$effect), lab$id, method="radix"), , drop=FALSE]
    x <- px(lab$effect)
    y <- py(lab$score)
    color <- unname(volcano_palette[key])
    anchor <- if (negative) .196 else .804
    end <- if (negative) .207 else .793
    bend <- if (negative) left else right
    yl <- volcano_label_y(y, bottom+.044, top-.038, min(.107, .539/max(1,nrow(lab)-1L)))
    stroke <- grDevices::adjustcolor(color, alpha.f=.78)
    # Route left-hand callouts between tick labels, including when points are tied.
    mid <- yl
    if (negative) {
      for (tick in yt) {
        near <- abs(mid-tick) < .021
        mid[near] <- tick + ifelse(mid[near]<tick, -.021, .021)
      }
      segment(x, y, bend, mid, stroke, .74)
      segment(bend, mid, left-.034, mid, stroke, .74)
      segment(left-.034, mid, end, yl, stroke, .74)
    } else {
      segment(x, y, bend, mid, stroke, .74)
      segment(bend, mid, end, yl, stroke, .74)
    }
    dot(x, y, color, 2.7, "#FFFFFF")
    g <- gp(color, .89, "bold")
    lines <- if (nrow(lab) > 6L) 2L else 3L
    for (i in seq_len(nrow(lab))) {
      label <- volcano_fit(lab$label[i], 36, g, lines)
      # For truncated or ambiguous descriptions also show the stable ID.
      if (lab$name[i] != lab$id[i] && (endsWith(label, "...") || lab$label[i] != lab$name[i])) {
        label <- paste(volcano_fit(lab$name[i], 36, g, lines-1L),
                       volcano_fit(lab$id[i], 36, g), sep="\n")
      }
      grid::grid.text(label, anchor, yl[i], gp=g,
                      just=c(if (negative) "right" else "left", "centre"))
    }
  }
  for (i in seq_along(yt)) {
    tick <- format(axes$yt[i], digits=4, trim=TRUE)
    grid::grid.rect(left-.016, yt[i], width=.019, height=.025, gp=grid::gpar(fill="white",col=NA))
    text(left-.009, yt[i], tick, muted, .86, just="right")
  }
  segment(px(axes$xt), bottom, px(axes$xt), bottom-.011, "#869BA9")
  text(px(axes$xt), bottom-.03, format(axes$xt, digits=4, trim=TRUE), muted, .87)
  effect_label <- switch(method, gene=if (s$effect_column == "log2FoldChange_shrunk")
          expression("Shrunken "*log[2]*" fold change") else expression(log[2]*" fold change"),
      gsea="Normalized enrichment score (NES)", gsva="GSVA score difference (limma)")
  text((left+right)/2, .091, effect_label, ink, 1)
  criterion <- paste("Adjusted P <", format(s$alpha, digits=4))
  if (gene) criterion <- paste0(criterion,"   /   |log2 FC| >= ", format(s$min_abs_log2fc, digits=4))
  text(.028, .036, criterion, muted, .83, just="left")
  text(.972, .036, sprintf("%d plotted   /   %d excluded",s$tested,s$excluded), muted, .83, just="right")
}
