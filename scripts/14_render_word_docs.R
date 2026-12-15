#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(jsonlite)
  library(officer)
  library(flextable)
})

PAPER_DIR <- file.path(if (dir.exists("paper")) getwd() else dirname(getwd()), "paper")

make_ftext <- function(run, base_size = 11, base_family = "Times New Roman",
                       code_family = "Courier New", force_bold = FALSE,
                       force_italic = FALSE) {
  is_code <- isTRUE(run$code)
  sz <- if (is_code) max(7.5, base_size - 1) else base_size
  va <- if (isTRUE(run$sub)) "subscript" else if (isTRUE(run$sup)) "superscript" else "baseline"
  fp_text(
    color = "black",
    font.size = sz,
    bold = isTRUE(run$bold) || force_bold,
    italic = isTRUE(run$italic) || force_italic,
    font.family = if (is_code) code_family else base_family,
    vertical.align = va
  )
}

runs_to_fpar <- function(runs, fp_p, base_size = 11, force_bold = FALSE, force_italic = FALSE) {
  if (length(runs) == 0L) {
    return(fpar(ftext("", prop = fp_text(font.size = base_size, font.family = "Times New Roman")), fp_p = fp_p))
  }
  vals <- lapply(runs, function(r) {
    ftext(as.character(r$text), prop = make_ftext(r, base_size = base_size,
                                                  force_bold = force_bold,
                                                  force_italic = force_italic))
  })
  fpar(values = vals, fp_p = fp_p)
}

runs_to_chunk_par <- function(runs, base_size = 8.5, force_bold = FALSE) {
  if (length(runs) == 0L) {
    return(as_paragraph(as_chunk("", props = fp_text(font.size = base_size, font.family = "Times New Roman"))))
  }
  chunks <- lapply(runs, function(r) {
    as_chunk(as.character(r$text), props = make_ftext(r, base_size = base_size, force_bold = force_bold))
  })
  as_paragraph(list_values = chunks)
}

split_runs_by_newlines <- function(runs) {
  # Split rich run list into a list of run-lists on explicit "\n" breaks (used for cover letter blocks)
  lines <- list()
  cur <- list()
  for (r in runs) {
    txt <- gsub("\n+", "\n", as.character(r$text))
    trailing_nl <- endsWith(txt, "\n")
    parts <- strsplit(txt, "\n", fixed = TRUE)[[1]]
    if (trailing_nl) parts <- c(parts, "")
    if (length(parts) == 0L) next
    for (k in seq_along(parts)) {
      seg <- parts[k]
      if (nzchar(seg)) {
        r_copy <- r
        r_copy$text <- seg
        cur[[length(cur) + 1L]] <- r_copy
      }
      if (k < length(parts)) {
        lines[[length(lines) + 1L]] <- cur
        cur <- list()
      }
    }
  }
  if (length(cur) > 0L) lines[[length(lines) + 1L]] <- cur
  lines
}

render_flextable <- function(tab_block) {
  headers <- tab_block$headers
  rows <- tab_block$rows
  ncols <- length(headers)
  nrows <- length(rows)

  # Build placeholder data frame
  df <- as.data.frame(matrix("", nrow = nrows, ncol = ncols), stringsAsFactors = FALSE)
  colnames(df) <- paste0("C", seq_len(ncols))

  font_sz <- if (ncols >= 10L) 7.5 else if (ncols >= 8L) 8.0 else 9.0
  ft <- flextable(df)
  ft <- delete_part(ft, part = "header")
  ft <- add_header_row(ft, values = rep("", ncols), colwidths = rep(1L, ncols), top = TRUE)

  # Compose header cells
  for (j in seq_len(ncols)) {
    ft <- compose(ft, i = 1L, j = j, part = "header",
                  value = runs_to_chunk_par(headers[[j]], base_size = font_sz, force_bold = TRUE))
  }

  # Compose body cells and record colspan merges
  col_merges <- list()
  for (i in seq_len(nrows)) {
    row_cells <- rows[[i]]
    c_idx <- 1L
    for (cell in row_cells) {
      if (c_idx > ncols) break
      ft <- compose(ft, i = i, j = c_idx, part = "body",
                    value = runs_to_chunk_par(cell$runs, base_size = font_sz))
      cspan <- if (is.null(cell$colspan)) 1L else as.integer(cell$colspan)
      if (cspan > 1L && (c_idx + cspan - 1L) <= ncols) {
        col_merges[[length(col_merges) + 1L]] <- list(i = i, j1 = c_idx, j2 = c_idx + cspan - 1L)
      }
      c_idx <- c_idx + cspan
    }
  }

  for (mg in col_merges) {
    ft <- merge_at(ft, i = mg$i, j = mg$j1:mg$j2, part = "body")
  }

  # Merge repeated first-column group labels on Tables 4-7 and align nicely
  if (tab_block$num %in% c(4L, 5L, 6L, 7L)) {
    # Merge identical contiguous group labels via row runs inspection
    col1_texts <- vapply(rows, function(rw) paste0(vapply(rw[[1]]$runs, function(x) x$text, ""), collapse = ""), "")
    rle_g <- rle(col1_texts)
    ends <- cumsum(rle_g$lengths)
    starts <- ends - rle_g$lengths + 1L
    for (g in seq_along(rle_g$lengths)) {
      if (rle_g$lengths[g] > 1L && nzchar(rle_g$values[g])) {
        ft <- merge_at(ft, i = starts[g]:ends[g], j = 1L, part = "body")
      }
    }
  }

  # Alignment: first 1-2 text columns left, numeric columns centered (or Table 7 text col 3 left)
  text_cols <- if (tab_block$num == 1L) 1:2 else if (tab_block$num == 2L) 1L else if (tab_block$num == 3L) 1L else if (tab_block$num %in% c(4L, 5L)) 1:2 else if (tab_block$num == 6L) 1:3 else 1:3
  num_cols <- setdiff(seq_len(ncols), text_cols)

  ft <- align(ft, j = text_cols, align = "left", part = "all")
  if (length(num_cols) > 0L) {
    ft <- align(ft, j = num_cols, align = "center", part = "all")
  }
  ft <- valign(ft, valign = "top", part = "body")
  ft <- valign(ft, valign = "bottom", part = "header")
  ft <- padding(ft, padding.top = 2.5, padding.bottom = 2.5, padding.left = 3, padding.right = 3, part = "all")

  # Academic booktabs borders
  b_thick <- fp_border(color = "black", width = 1.2)
  b_thin  <- fp_border(color = "black", width = 0.75)
  b_mid   <- fp_border(color = "#999999", width = 0.5)

  ft <- border_remove(ft)
  ft <- hline_top(ft, border = b_thick, part = "header")
  ft <- hline_bottom(ft, border = b_thin, part = "header")
  ft <- hline_bottom(ft, border = b_thick, part = "body")

  # Subtle horizontal group separators inside multi-group tables
  if (tab_block$num == 1L) {
    for (r_sep in c(2L, 4L, 6L, 8L)) ft <- hline(ft, i = r_sep, border = b_mid, part = "body")
  } else if (tab_block$num == 4L) {
    ft <- hline(ft, i = 6L, border = b_thin, part = "body")
  } else if (tab_block$num == 5L) {
    ft <- hline(ft, i = 4L, border = b_thin, part = "body")
  } else if (tab_block$num == 6L) {
    ft <- hline(ft, i = 5L, border = b_thin, part = "body")
  } else if (tab_block$num == 7L) {
    for (r_sep in c(3L, 6L, 9L)) ft <- hline(ft, i = r_sep, border = b_mid, part = "body")
  }

  # Fit cleanly within 6.5 inches printable body width with readable font sizes
  col_w_map <- list(
    "1" = c(0.88, 0.86, 0.44, 0.48, 0.48, 0.48, 0.44, 0.44, 0.46, 0.50, 0.50, 0.54),
    "2" = c(2.75, 1.25, 1.25, 1.25),
    "3" = c(1.80, 0.44, 0.52, 0.48, 0.46, 0.52, 0.44, 0.48, 0.44, 0.44, 0.48),
    "4" = c(0.95, 1.30, 0.62, 0.52, 0.64, 0.62, 0.52, 0.64, 0.69),
    "5" = c(0.88, 1.12, 0.62, 0.60, 0.64, 0.42, 0.50, 0.57, 0.57, 0.58),
    "6" = c(0.76, 1.04, 1.14, 0.58, 0.58, 0.58, 0.52, 0.60, 0.70),
    "7" = c(0.95, 1.15, 3.30, 0.52, 0.58)
  )
  cw <- col_w_map[[as.character(tab_block$num)]]
  if (!is.null(cw) && length(cw) == ncols) {
    ft <- width(ft, j = seq_len(ncols), width = cw)
  } else {
    ft <- width(ft, j = seq_len(ncols), width = rep(6.5 / ncols, ncols))
  }
  ft <- set_table_properties(ft, width = 1, layout = "fixed")
  ft
}

render_listing_box <- function(lst_block) {
  code_df <- data.frame(Code = lst_block$code, stringsAsFactors = FALSE)
  ft <- flextable(code_df)
  ft <- delete_part(ft, part = "header")
  ft <- font(ft, fontname = "Courier New", part = "body")
  ft <- fontsize(ft, size = 8.5, part = "body")
  ft <- bg(ft, bg = "#F7F8FA", part = "body")
  ft <- padding(ft, padding = 6, part = "body")
  b_box <- fp_border(color = "#CCCCCC", width = 0.75)
  ft <- border_outer(ft, border = b_box, part = "body")
  ft <- width(ft, j = 1L, width = 6.5)
  ft
}

render_docx <- function(json_path, out_docx) {
  doc_data <- fromJSON(json_path, simplifyVector = FALSE)
  doc <- read_docx()
  doc <- body_set_default_section(
    doc,
    prop_section(
      page_size = page_size(width = 8.5, height = 11.0),
      page_margins = page_mar(top = 1.0, bottom = 1.0, left = 1.0, right = 1.0)
    )
  )

  fp_body   <- fp_par(text.align = "left", line_spacing = 1.15, padding.bottom = 6)
  fp_center <- fp_par(text.align = "center", line_spacing = 1.15, padding.bottom = 4)
  fp_h1     <- fp_par(text.align = "left", line_spacing = 1.15, padding.top = 12, padding.bottom = 4, keep_with_next = TRUE)
  fp_h2     <- fp_par(text.align = "left", line_spacing = 1.15, padding.top = 9, padding.bottom = 3, keep_with_next = TRUE)
  fp_cap    <- fp_par(text.align = "left", line_spacing = 1.10, padding.top = 6, padding.bottom = 3, keep_with_next = TRUE)
  fp_note   <- fp_par(text.align = "left", line_spacing = 1.08, padding.top = 3, padding.bottom = 8)
  fp_figcap <- fp_par(text.align = "left", line_spacing = 1.10, padding.top = 3, padding.bottom = 8)
  fp_list   <- fp_par(text.align = "left", line_spacing = 1.15, padding.left = 18, padding.bottom = 4)
  fp_eq     <- fp_par(text.align = "center", line_spacing = 1.15, padding.top = 4, padding.bottom = 6)
  fp_ref    <- fp_par(text.align = "left", line_spacing = 1.12, padding.left = 22, padding.bottom = 5)

  is_cov <- isTRUE(doc_data$is_cover)

  if (!is_cov) {
    # Title & Authors
    doc <- body_add_fpar(doc, runs_to_fpar(doc_data$title, fp_par(text.align = "center", line_spacing = 1.15, padding.bottom = 8),
                                           base_size = 14.5, force_bold = TRUE))
    for (al in doc_data$author_lines) {
      doc <- body_add_fpar(doc, runs_to_fpar(al, fp_par(text.align = "center", line_spacing = 1.10, padding.bottom = 2),
                                             base_size = 10.5))
    }
    doc <- body_add_par(doc, "", style = "Normal")

    # Abstract & Keywords
    if (length(doc_data$abstract) > 0L) {
      doc <- body_add_fpar(doc, fpar(ftext("Abstract", prop = fp_text(font.size = 11.5, bold = TRUE, font.family = "Times New Roman")),
                                     fp_p = fp_par(text.align = "center", padding.bottom = 4, keep_with_next = TRUE)))
      doc <- body_add_fpar(doc, runs_to_fpar(doc_data$abstract, fp_par(text.align = "left", line_spacing = 1.15, padding.bottom = 6),
                                             base_size = 10.5))
    }
    if (length(doc_data$keywords) > 0L) {
      kw_runs <- c(
        list(list(text = "Keywords: ", bold = TRUE, italic = FALSE, code = FALSE, sub = FALSE, sup = FALSE)),
        doc_data$keywords
      )
      doc <- body_add_fpar(doc, runs_to_fpar(kw_runs, fp_par(text.align = "left", line_spacing = 1.15, padding.bottom = 10),
                                             base_size = 10.5))
    }
  }

  for (blk in doc_data$blocks) {
    btype <- blk$type
    if (btype == "heading") {
      sz <- if (blk$level == 1L) 13.0 else 11.5
      fp <- if (blk$level == 1L) fp_h1 else fp_h2
      doc <- body_add_fpar(doc, runs_to_fpar(blk$runs, fp, base_size = sz, force_bold = TRUE))
    } else if (btype == "paragraph") {
      if (is_cov) {
        lines <- split_runs_by_newlines(blk$runs)
        for (k in seq_along(lines)) {
          pad_b <- if (k < length(lines)) 1.5 else 7.0
          doc <- body_add_fpar(doc, runs_to_fpar(lines[[k]], fp_par(text.align = "left", line_spacing = 1.12, padding.bottom = pad_b),
                                                 base_size = 11.0))
        }
      } else {
        doc <- body_add_fpar(doc, runs_to_fpar(blk$runs, fp_body, base_size = 11.0))
      }
    } else if (btype == "footnote") {
      fp_fn <- fp_par(text.align = "left", line_spacing = 1.10, padding.left = 14, padding.top = 2, padding.bottom = 6,
                      border.left = fp_border(color = "#999999", width = 1.0))
      doc <- body_add_fpar(doc, runs_to_fpar(blk$runs, fp_fn, base_size = 9.5))
    } else if (btype == "equation") {
      eq_runs <- blk$runs
      if (!is.null(blk$num)) {
        eq_runs <- c(eq_runs, list(list(text = paste0("     (", blk$num, ")"),
                                        bold = FALSE, italic = FALSE, code = FALSE, sub = FALSE, sup = FALSE)))
      }
      doc <- body_add_fpar(doc, runs_to_fpar(eq_runs, fp_eq, base_size = 11.0))
    } else if (btype == "list") {
      items <- blk$items
      for (idx in seq_along(items)) {
        prefix <- if (isTRUE(blk$ordered)) paste0(idx, ".  ") else "•  "
        it_runs <- c(list(list(text = prefix, bold = TRUE, italic = FALSE, code = FALSE, sub = FALSE, sup = FALSE)), items[[idx]])
        doc <- body_add_fpar(doc, runs_to_fpar(it_runs, fp_list, base_size = 11.0))
      }
    } else if (btype == "table") {
      doc <- body_add_fpar(doc, runs_to_fpar(blk$caption, fp_cap, base_size = 10.5))
      ft <- render_flextable(blk)
      doc <- body_add_flextable(doc, ft)
      if (!is.null(blk$note) && length(blk$note) > 0L) {
        doc <- body_add_fpar(doc, runs_to_fpar(blk$note, fp_note, base_size = 9.0))
      }
    } else if (btype == "figure") {
      doc <- body_add_img(doc, src = blk$path, width = blk$width_in, height = blk$height_in, unit = "in")
      doc <- body_add_fpar(doc, runs_to_fpar(blk$caption, fp_figcap, base_size = 10.0))
    } else if (btype == "listing") {
      doc <- body_add_fpar(doc, runs_to_fpar(blk$caption, fp_cap, base_size = 10.5))
      ft_code <- render_listing_box(blk)
      doc <- body_add_flextable(doc, ft_code)
      doc <- body_add_par(doc, "", style = "Normal")
    }
  }

  # References
  if (length(doc_data$references) > 0L) {
    doc <- body_add_fpar(doc, fpar(ftext("References", prop = fp_text(font.size = 13.0, bold = TRUE, font.family = "Times New Roman")),
                                   fp_p = fp_h1))
    for (ref_runs in doc_data$references) {
      doc <- body_add_fpar(doc, runs_to_fpar(ref_runs, fp_ref, base_size = 10.5))
    }
  }

  print(doc, target = out_docx)
  cat(sprintf("Wrote %s (%.1f KB)\n", out_docx, file.info(out_docx)$size / 1024))
}

render_docx("/tmp/irt_genie_full_doc.json", file.path(PAPER_DIR, "irt_genie_manuscript_full.docx"))
render_docx("/tmp/irt_genie_blind_doc.json", file.path(PAPER_DIR, "irt_genie_manuscript_blind.docx"))
render_docx("/tmp/irt_genie_cover_doc.json", file.path(PAPER_DIR, "cover_letter_brm.docx"))
