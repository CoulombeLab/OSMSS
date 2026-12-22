# server_protein_coverage.R =====================================================
# Server logic for Proteome Discoverer > Protein Coverage module.
# Visualises peptide coverage across a protein sequence using the nested
# PD CSV format. Peptides are extracted from the interleaved peptide rows
# and mapped onto the protein using "Positions in Master Proteins".
#
# - Unique peptides (mapped to one protein only) are shown in GREEN.
# - Shared peptides (mapped to multiple proteins) are shown in MAGENTA.
# - Hovering shows position, sequence, and all mapped accessions.
# - Protein length is obtained from UniProt (drawProteins).
# - Coverage % is either taken from the CSV or computed from peptide spans.
#
# Called from server.R as:
#   server_protein_coverage(input, output, session, rv, logger)
# ==============================================================================

server_protein_coverage <- function(input, output, session, rv, logger) {

  cov_rv <- reactiveValues(
    plot_data     = NULL,   # data.frame of peptide coverage records
    protein_len   = NULL,   # integer: protein length
    coverage_pct  = NULL,   # numeric: coverage %
    accession     = NULL,   # target accession
    domains_df    = NULL    # domain annotation from UniProt
  )
  register_experiment_reset(rv, cov_rv)

  # ===========================================================================
  # Domain overlay selector (populated after domains are fetched)
  # ===========================================================================
  output$cov_domain_selector <- renderUI({
    domains <- cov_rv$domains_df
    if (is.null(domains) || nrow(domains) == 0) return(NULL)
    domain_names <- domains$description
    tagList(
      hr(),
      h5(icon("layer-group"), " Protein Domains"),
      helpText("Select domains to overlay on the coverage map:"),
      div(class = "d-flex gap-2 mb-2",
        actionButton("cov_dom_all", "Select All",
                     class = "btn-sm btn-outline-primary"),
        actionButton("cov_dom_none", "Deselect All",
                     class = "btn-sm btn-outline-secondary")
      ),
      checkboxGroupInput("cov_selected_domains", NULL,
                         choices = domain_names, selected = domain_names)
    )
  })

  observeEvent(input$cov_dom_all, {
    domains <- cov_rv$domains_df
    if (!is.null(domains) && nrow(domains) > 0) {
      updateCheckboxGroupInput(session, "cov_selected_domains",
                               selected = domains$description)
    }
  })

  observeEvent(input$cov_dom_none, {
    updateCheckboxGroupInput(session, "cov_selected_domains",
                             selected = character(0))
  })

  # ===========================================================================
  # Column picker for "Positions in Master Proteins" (peptide-level column)
  # Primary source: peptide_table stored in cache (works after import without CSV)
  # Fallback: parse header row from raw CSV lines
  # ===========================================================================
  cov_pep_headers <- reactive({
    pt <- rv$lf_master_cache$peptide_table
    if (!is.null(pt) && ncol(pt) > 0) return(colnames(pt))
    req(rv$pd_raw_lines)
    pep_hdr_idx <- grep("^,.*Annotated Sequence", rv$pd_raw_lines)
    if (length(pep_hdr_idx) == 0) return(character(0))
    hdr_line <- rv$pd_raw_lines[pep_hdr_idx[1]]
    cols <- as.character(
      read.csv(text = hdr_line, header = FALSE, stringsAsFactors = FALSE,
               check.names = FALSE)
    )
    cols <- cols[!is.na(cols) & nchar(trimws(cols)) > 0]
    cols
  })

  # Auto-select "Positions in Master Proteins" column on data load
  observeEvent(cov_pep_headers(), {
    ph <- cov_pep_headers()
    if (length(ph) > 0) {
      pos_col <- grep("Positions in Master Proteins", ph, value = TRUE,
                       ignore.case = TRUE)[1]
      if (!is.na(pos_col)) {
        updateSelectInput(session, "cov_pos_col",
                          choices = ph, selected = pos_col)
      } else {
        updateSelectInput(session, "cov_pos_col", choices = ph)
      }
    }
  })

  # ===========================================================================
  # Generate coverage plot
  # ===========================================================================
  observeEvent(input$cov_generate_btn, {
    if (is.null(rv$pd_raw_lines)) {
      showNotification(
        "No peptide data available. Upload CSV or run summarization with peptide data first.",
        type = "error", duration = 8)
      return()
    }

    accession <- trimws(input$cov_accession)
    pos_col   <- input$cov_pos_col

    if (nchar(accession) == 0) {
      showNotification("Please enter a protein accession.", type = "warning")
      return()
    }
    if (is.null(pos_col) || pos_col == "") {
      showNotification("Please select the Positions column.", type = "warning")
      return()
    }

    logger(paste0("Protein Coverage: Generating for ", accession,
                  " using column '", pos_col, "'"))

    withProgress(message = "Building protein coverage...", value = 0, {
      incProgress(0.1, detail = "Parsing peptide data...")
      pd <- pd_coverage_tables(rv$pd_raw_lines, rv$pd_protein_line_idx)

      # OSMSS 4.0 (A8): this page keeps its own record (rv$cov_step_log), from
      # reading the uploaded export again (pd_coverage_read). It is kept only when
      # that read gives exactly the tables used here.
      # Proteins of the same file add to the record; another file starts a new one.
      src <- rv$pd_raw_path
      rd  <- NULL
      if (!is.null(src) && file.exists(src)) {
        if (!identical(.cov_read_cache$path, src)) {
          rd0 <- tryCatch(osmss_run_read(NULL, "read", "pd_coverage_read", src,
                                         "Proteome Discoverer proteins with peptides (.csv)", logger = logger),
                          error = function(e) NULL)
          .cov_read_cache <<- list(path = src, rd = rd0)
        }
        rd <- .cov_read_cache$rd
        if (!is.null(rd) && !identical(.osmss_hash(rd$result), .osmss_hash(pd))) rd <- NULL
      }
      if (is.null(rd)) { rv$cov_step_log <- NULL; cov_rv$script <- NULL }
      else if (is.null(rv$cov_step_log) || !identical(rv$cov_step_log$files, rd$log$files)) {
        rv$cov_step_log <- rd$log; cov_rv$script <- NULL
      }

      incProgress(0.4, detail = "Mapping peptides, fetching UniProt length and domains...")
      res <- osmss_step(rv, "cov_step_log", paste0("coverage: ", accession), "protein_coverage_compute",
                        args = list(pd = pd, accession = accession, pos_col = pos_col,
                                    cond_groups = rv$lf_cond_groups),
                        from = list(pd = osmss_ref("read")), logger = logger)
      if (!is.null(res$error)) {
        showNotification(res$error, type = "error", duration = 8)
        return()
      }

      # Store results
      cov_rv$plot_data    <- res$plot_data
      cov_rv$protein_len  <- res$protein_len
      cov_rv$coverage_pct <- res$coverage_pct
      cov_rv$accession    <- res$accession
      cov_rv$domains_df   <- res$domains_df
      cov_rv$script       <- if (!is.null(rv$cov_step_log)) paste0("coverage: ", accession) else NULL

      incProgress(1, detail = "Done!")

      plot_df  <- res$plot_data
      n_unique <- sum(plot_df$IsUnique == TRUE, na.rm = TRUE)
      n_shared <- sum(plot_df$IsUnique != TRUE, na.rm = TRUE)
      logger(paste0("Protein Coverage: ", nrow(plot_df), " peptide ranges (",
                    n_unique, " unique, ", n_shared, " shared), ",
                    res$coverage_pct, "% coverage"))

      showNotification(
        paste0("Coverage: ", res$coverage_pct, "% | ",
               nrow(plot_df), " peptides (", n_unique, " unique, ",
               n_shared, " shared)"),
        type = "message", duration = 6)
    })
  })

  # The read of the export, kept for the next protein of the same file
  .cov_read_cache <- list(path = NULL, rd = NULL)

  scriptServer("cov_script",
    log_fn    = reactive(rv$cov_step_log),
    target_fn = reactive(cov_rv$script),
    note_fn   = reactive(if (!is.null(cov_rv$plot_data) && is.null(cov_rv$script))
      paste0("OSMSS has no step record for this map, so it cannot write its script: the peptides come from data ",
             "it cannot read again from an uploaded file (for example an experiment reopened from a saved file, or ",
             "a FragPipe table converted on upload). Upload the Proteome Discoverer export again to get it.") else NULL))

  # ===========================================================================
  # Render coverage plot (plotly)
  # ===========================================================================
  output$cov_plot <- renderPlotly({
    req(cov_rv$plot_data, cov_rv$protein_len)

    df          <- cov_rv$plot_data
    protein_len <- cov_rv$protein_len
    accession   <- cov_rv$accession
    coverage    <- cov_rv$coverage_pct
    domains     <- cov_rv$domains_df

    # Filter domains by sidebar checkbox selection
    if (!is.null(domains) && nrow(domains) > 0) {
      sel <- input$cov_selected_domains
      if (is.null(sel)) sel <- character(0)
      domains <- domains[domains$description %in% sel, , drop = FALSE]
    }

    # ---- Layout constants ----
    protein_y     <- 0       # centre of protein bar
    protein_h     <- 0.4     # half-height of protein bar
    domain_h      <- 0.35    # half-height of domain bars
    peptide_h     <- 0.15    # half-height of peptide tracks
    peptide_gap   <- 0.38    # vertical gap between peptide rows
    peptide_start <- -1.0    # y-offset for first peptide track row

    # ---- Assign peptide tracks (pack non-overlapping into rows) ----
    df <- df[order(df$Start, df$End), ]
    # Remove rows with NA positions
    df <- df[!is.na(df$Start) & !is.na(df$End), , drop = FALSE]

    if (nrow(df) == 0) {
      return(
        plot_ly(x = 0, y = 0, type = "scatter", mode = "markers",
                marker = list(size = 0, opacity = 0),
                hoverinfo = "none", showlegend = FALSE) %>%
          layout(title = list(
            text = paste0("No valid peptide positions for ", accession),
            font = list(size = 14)
          ))
      )
    }

    df$Track <- NA_integer_
    track_ends <- numeric(0)

    for (i in seq_len(nrow(df))) {
      placed <- FALSE
      for (t in seq_along(track_ends)) {
        if (df$Start[i] > track_ends[t] + 1) {
          df$Track[i] <- t
          track_ends[t] <- df$End[i]
          placed <- TRUE
          break
        }
      }
      if (!placed) {
        track_ends <- c(track_ends, df$End[i])
        df$Track[i] <- length(track_ends)
      }
    }

    # Compute y positions for each track
    df$y_center <- peptide_start - (df$Track - 1) * peptide_gap

    # ---- Build shapes ----
    shapes <- list()

    # Protein bar (full length)
    shapes[[length(shapes) + 1]] <- list(
      type = "rect",
      x0 = 1, x1 = protein_len,
      y0 = protein_y - protein_h, y1 = protein_y + protein_h,
      fillcolor = "rgba(189, 195, 199, 0.7)",
      line = list(color = "#7f8c8d", width = 1.5)
    )

    # Domain annotations
    if (!is.null(domains) && nrow(domains) > 0) {
      dom_colors <- DOMAIN_COLORS
      for (d in seq_len(nrow(domains))) {
        col_idx <- ((d - 1) %% length(dom_colors)) + 1
        shapes[[length(shapes) + 1]] <- list(
          type = "rect",
          x0 = domains$begin[d], x1 = domains$end[d],
          y0 = protein_y - domain_h, y1 = protein_y + domain_h,
          fillcolor = paste0(dom_colors[col_idx], "CC"),
          line = list(color = "#333", width = 1)
        )
      }
    }

    # Peptide rectangles
    for (i in seq_len(nrow(df))) {
      fill_col <- if (isTRUE(df$IsUnique[i])) "rgba(39, 174, 96, 0.75)"
                  else "rgba(192, 57, 183, 0.75)"
      border_col <- if (isTRUE(df$IsUnique[i])) "#1a9641" else "#8e24aa"

      shapes[[length(shapes) + 1]] <- list(
        type = "rect",
        x0 = df$Start[i], x1 = df$End[i],
        y0 = df$y_center[i] - peptide_h,
        y1 = df$y_center[i] + peptide_h,
        fillcolor = fill_col,
        line = list(color = border_col, width = 1)
      )
    }

    # ---- Build hover traces (invisible scatter for hover) ----
    psm_label <- if ("PSMs" %in% colnames(df)) df$PSMs else rep(NA_integer_, nrow(df))
    abund_label <- if ("AbundanceText" %in% colnames(df)) df$AbundanceText else rep("", nrow(df))
    df$hover <- paste0(
      "<b>Position:</b> [", df$Start, "-", df$End, "]",
      "<br><b>Sequence:</b> ", df$Sequence,
      "<br><b># PSMs:</b> ", ifelse(is.na(psm_label), "?", psm_label),
      "<br><b>Proteins:</b> ", df$AllProteins,
      "<br><b>Type:</b> ", ifelse(df$IsUnique == TRUE & !is.na(df$IsUnique), "Unique", "Shared"),
      ifelse(nchar(abund_label) > 0,
             paste0("<br><br><b>Abundance:</b><br>", abund_label),
             "")
    )

    # Midpoint x for hover targets
    df$x_mid <- (df$Start + df$End) / 2

    # Anchor trace: invisible markers at protein endpoints to force correct axis range
    p <- plot_ly(x = c(1, protein_len), y = c(protein_y, protein_y),
                 type = "scatter", mode = "markers",
                 marker = list(size = 0.1, opacity = 0),
                 hoverinfo = "none", showlegend = FALSE)

    # Unique peptide traces (green)
    unique_df <- df[which(df$IsUnique == TRUE), , drop = FALSE]
    if (nrow(unique_df) > 0) {
      p <- add_trace(p,
        data = unique_df,
        x = ~x_mid, y = ~y_center,
        type = "scatter", mode = "markers",
        name = "Unique peptide",
        marker = list(size = 1, color = "rgba(39, 174, 96, 0)", opacity = 0),
        hoverinfo = "text", text = ~hover
      )
    }

    # Shared peptide traces (magenta)
    shared_df <- df[which(df$IsUnique != TRUE), , drop = FALSE]
    if (nrow(shared_df) > 0) {
      p <- add_trace(p,
        data = shared_df,
        x = ~x_mid, y = ~y_center,
        type = "scatter", mode = "markers",
        name = "Shared peptide",
        marker = list(size = 1, color = "rgba(192, 57, 183, 0)", opacity = 0),
        hoverinfo = "text", text = ~hover
      )
    }

    # Domain hover annotations
    if (!is.null(domains) && nrow(domains) > 0) {
      dom_hover <- paste0(
        "<b>", domains$description, "</b>",
        "<br>[", domains$begin, "-", domains$end, "]"
      )
      dom_x_mid <- (domains$begin + domains$end) / 2
      p <- add_trace(p,
        x = dom_x_mid, y = rep(protein_y, nrow(domains)),
        type = "scatter", mode = "markers",
        name = "Domains",
        marker = list(size = 1, opacity = 0),
        hoverinfo = "text", text = dom_hover,
        showlegend = FALSE
      )
    }

    # ---- Annotations ----
    annotations <- list()

    # Coverage % above the protein bar
    annotations[[1]] <- list(
      x = protein_len / 2, y = protein_y + protein_h + 0.35,
      text = paste0("<b>", accession, "</b>  |  Coverage: <b>",
                    coverage, "%</b>  |  Length: ", protein_len, " aa"),
      showarrow = FALSE,
      font = list(size = 14, color = "#2c3e50"),
      xanchor = "center"
    )

    # Domain labels
    if (!is.null(domains) && nrow(domains) > 0) {
      for (d in seq_len(nrow(domains))) {
        annotations[[length(annotations) + 1]] <- list(
          x = (domains$begin[d] + domains$end[d]) / 2,
          y = protein_y + protein_h + 0.12,
          text = domains$description[d],
          showarrow = FALSE,
          font = list(size = 8, color = "#555"),
          xanchor = "center"
        )
      }
    }

    # Legend markers (manual since shapes don't have legend)
    # Add invisible legend-only traces with valid coordinates
    p <- add_trace(p,
      x = c(-999), y = c(-999),
      type = "scatter", mode = "markers",
      name = "Unique peptide",
      marker = list(size = 12, color = "rgba(39, 174, 96, 0.75)",
                    symbol = "square"),
      showlegend = TRUE, hoverinfo = "none"
    )
    p <- add_trace(p,
      x = c(-999), y = c(-999),
      type = "scatter", mode = "markers",
      name = "Shared peptide",
      marker = list(size = 12, color = "rgba(192, 57, 183, 0.75)",
                    symbol = "square"),
      showlegend = TRUE, hoverinfo = "none"
    )

    # Y-axis range
    min_y <- min(df$y_center) - 0.5
    max_y <- protein_y + protein_h + 0.7

    p <- layout(p,
      title = list(
        text = paste0("Protein Coverage Map \u2014 ", accession),
        font = list(size = 16)
      ),
      xaxis = list(
        title = "Residue Position",
        range = c(0, protein_len + 5),
        autorange = FALSE,
        zeroline = FALSE
      ),
      yaxis = list(
        title = "",
        range = c(min_y, max_y),
        autorange = FALSE,
        showticklabels = FALSE,
        zeroline = FALSE,
        showgrid = FALSE
      ),
      shapes = shapes,
      annotations = annotations,
      legend = list(orientation = "h", y = -0.1),
      hovermode = "closest",
      margin = list(t = 60)
    )

    p
  })

  # ===========================================================================
  # Status summary
  # ===========================================================================
  output$cov_status <- renderPrint({
    if (is.null(cov_rv$plot_data)) {
      cat("Upload a Proteome Discoverer CSV, enter a protein accession,\n")
      cat("and click Generate to see the coverage map.\n")
    } else {
      df <- cov_rv$plot_data
      n_unique <- sum(df$IsUnique == TRUE, na.rm = TRUE)
      n_shared <- sum(df$IsUnique != TRUE, na.rm = TRUE)
      cat(paste0("Protein: ", cov_rv$accession, "\n"))
      cat(paste0("Length:  ", cov_rv$protein_len, " amino acids\n"))
      cat(paste0("Coverage: ", cov_rv$coverage_pct, "%\n\n"))
      cat(paste0("Peptide ranges: ", nrow(df), "\n"))
      cat(paste0("  Unique (green):  ", n_unique, "\n"))
      cat(paste0("  Shared (magenta): ", n_shared, "\n"))
    }
  })
}
