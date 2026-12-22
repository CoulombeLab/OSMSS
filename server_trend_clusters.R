# server_trend_clusters.R ======================================================
# Server logic for Proteome Discoverer > Replicated Quantitation >
# Trend Clusters module.
# MSstats-based pipeline for replicated multi-condition data:
#   - User creates named condition groups (e.g., "0h", "6h", "24h")
#   - Assigns protein-level abundance columns to each group (replicates)
#   - Peptide-level data parsed → MSstats long format → dataProcess → imputation
#   - Protein-level summaries averaged per condition → Z-score → Fuzzy c-means
#   - Two pipeline modes:
#       IP:     invariant-protein median normalization → TMP → LOD imputation (0.5× run min)
#       Global: equalizeMedians  → TMP → AFT imputation (MBimpute=TRUE)
# Called from server.R as: server_trend_clusters(input, output, session, rv, logger)
# ==============================================================================

server_trend_clusters <- function(input, output, session, rv, logger) {

  # ---- Module-local reactive values ----
  tcl <- reactiveValues(
    cond_groups       = list(),   # named list: list(name = c(col1, col2, ...))
    protein_df        = NULL,     # raw protein data.frame
    zscore_df         = NULL,     # long-form: Accession, GeneName, Condition, ZScore, Cluster
    cluster_means     = NULL,     # long-form: Cluster, Condition, MeanZ
    cluster_info      = NULL,     # data.frame: Cluster, n_proteins
    n_clusters        = 6L,       # k for clustering
    render_count      = 0L,       # force re-render counter
    highlight_gene    = NULL,     # gene to highlight
    col_labels        = NULL,     # condition labels (group names)
    pipeline          = "ip",     # pipeline mode ("ip" or "global")
    memberships       = NULL,     # full membership matrix (n_proteins x k) for fuzzy c-means
    membership_thresh = 0.5,      # fuzzy c-means membership threshold for display
    zscore_wide       = NULL,     # wide-form Z-score matrix (one col per condition)
    avg_wide          = NULL,     # wide-form averaged abundances (one col per condition)
    cond_order        = NULL,     # custom condition order set by user (NULL = default)
    script            = NULL,     # OSMSS 4.0 (A8): list(key, id) of the logged step
    # Pending state while waiting for IgG modal response
    pending           = NULL      # list(msstats_input, acc_to_gene, cond_names, protein_df, k, pipeline_label)
  )
  register_experiment_reset(rv, tcl)
  methodsTextServer("tcl_methods", provenance = rv$provenance, section = "trend_clusters")
  # OSMSS 4.0 (A8): Script tab, from the step log of the clustered data
  scriptServer("tcl_script",
    log_fn    = reactive({ t <- tcl$script; if (is.null(t)) NULL else rv[[t$key]] }),
    target_fn = reactive(tcl$script$id),
    note_fn   = reactive(if (!is.null(tcl$zscore_df) && is.null(tcl$script)) OSMSS_SCRIPT_NO_RECORD else NULL))

  # =========================================================================
  # SUMMARIZATION CACHE  -" Summarize / Export / Import
  # =========================================================================
  output$tcl_export_summarization <- downloadHandler(
    filename = function() paste0("LF_Summarization_", format(Sys.time(), "%Y%m%d_%H%M"), ".rds"),
    content = function(file) {
      cache <- rv$lf_master_cache
      if (is.null(cache)) {
        showNotification("No summarization to export.", type = "warning")
        saveRDS(list(type = "lf_summarization_empty", error = "No cache"), file)
        return()
      }
      saveRDS(list(type = "lf_summarization", version = 1L, osmss_version = osmss_save_version(rv$provenance, "protein"),
                   cache = cache, meta = rv$lf_master_cache_meta), file)
      logger("TCL: Summarization exported")
    }
  )

  observe({
    if (is.null(rv$lf_master_cache)) {
      shinyjs::disable("tcl_export_summarization")
    } else {
      shinyjs::enable("tcl_export_summarization")
    }
  })

  # =========================================================================
  # Helper: Parse protein-level data from shared CSV
  # =========================================================================
  parse_protein_data <- function() {
    header_line   <- rv$pd_raw_lines[1]
    protein_lines <- rv$pd_raw_lines[rv$pd_protein_line_idx]
    text_block    <- paste(c(header_line, protein_lines), collapse = "\n")
    protein_df <- tryCatch(
      read.csv(text = text_block, header = TRUE, stringsAsFactors = FALSE,
               check.names = FALSE, na.strings = c("", "NA")),
      error = function(e) { logger(paste0("!!! Protein CSV parse error: ", e$message)); NULL }
    )
    if (is.null(protein_df)) return(NULL)
    if (!isTRUE(rv$pd_has_gn) && !is.null(rv$pd_gene_col) &&
        rv$pd_gene_col %in% colnames(protein_df)) {
      gene_names <- as.character(protein_df[[rv$pd_gene_col]])
      gene_names[is.na(gene_names)] <- ""
    } else {
      descriptions <- protein_df[["Description"]]
      gene_names <- stringr::str_extract(descriptions, "GN=([^ ]+)")
      gene_names <- stringr::str_replace(gene_names, "^GN=", "")
      gene_names[is.na(gene_names)] <- ""
    }
    accessions <- as.character(protein_df[["Accession"]])
    list(protein_df = protein_df, gene_names = gene_names, accessions = accessions)
  }

  # ===========================================================================
  # React to shared CSV data  -" reset state

  # ===========================================================================
  observeEvent(rv$pd_protein_headers, {
    req(rv$pd_protein_headers)
    tcl$zscore_df      <- NULL
    tcl$cluster_means  <- NULL
    tcl$cluster_info   <- NULL
    tcl$protein_df     <- NULL
    tcl$highlight_gene <- NULL
    tcl$col_labels     <- NULL
    logger("TrendClusters: Shared CSV data updated, state reset")
  })

  # ===========================================================================
  # CONDITION ORDER  -" label + reorder modal
  # ===========================================================================

  # Helper: get the default condition list for current data source
  .tcl_default_conds <- function() {
    src <- rv$data_source
    if (identical(src, "tmt")) {
      rv$tmt_conditions
    } else if (identical(src, "dia")) {
      names(rv$dia_cond_groups)
    } else {
      names(rv$lf_cond_groups)
    }
  }

  output$tcl_cond_order_label <- renderUI({
    ord <- tcl$cond_order
    defaults <- .tcl_default_conds()
    if (is.null(ord) || length(ord) == 0) {
      if (is.null(defaults) || length(defaults) == 0) {
        tags$p(class = "text-muted small", "No conditions loaded yet.")
      } else {
        tags$p(class = "small",
               tags$span(class = "badge bg-secondary", "Default"),
               " ", paste(defaults, collapse = " \u2192 "))
      }
    } else {
      tags$p(class = "small",
             tags$span(class = "badge bg-info", "Custom"),
             " ", paste(ord, collapse = " \u2192 "))
    }
  })

  observeEvent(input$tcl_reorder_btn, {
    defaults <- .tcl_default_conds()
    if (is.null(defaults) || length(defaults) == 0) {
      showNotification("No conditions available to reorder. Load data first.", type = "warning")
      return()
    }
    current <- if (!is.null(tcl$cond_order) && length(tcl$cond_order) > 0) {
      matched <- intersect(tcl$cond_order, defaults)
      extras  <- setdiff(defaults, tcl$cond_order)
      c(matched, extras)
    } else {
      defaults
    }
    showModal(modalDialog(
      title = tags$span(icon("arrows-up-down"), " Reorder Conditions"),
      tagList(
        helpText(class = "small text-muted",
          "Drag conditions to set the X-axis order (left to right). ",
          "Click Apply to use this order."),
        sortable::rank_list(
          text       = "Condition Order (drag to reorder):",
          labels     = current,
          input_id   = "tcl_cond_order_sorted",
          options    = sortable::sortable_options(multiDrag = FALSE),
          class      = "default-sortable"
        ),
        tags$div(class = "mt-2",
          actionButton("tcl_cond_order_reset", "Reset to Default",
                       class = "btn-outline-secondary btn-sm",
                       icon = icon("rotate-left")))
      ),
      size = "m", easyClose = TRUE,
      footer = tagList(
        modalButton("Cancel"),
        actionButton("tcl_cond_order_save", "Apply Order",
                     class = "btn-success", icon = icon("check"))
      )
    ))
  })

  observeEvent(input$tcl_cond_order_save, {
    new_order <- input$tcl_cond_order_sorted
    if (is.null(new_order) || length(new_order) == 0) {
      showNotification("No conditions to order.", type = "warning")
      return()
    }
    tcl$cond_order <- new_order
    removeModal()
    logger(paste0("TrendClusters: Condition order set to: ",
                  paste(new_order, collapse = " -> ")))
  })

  observeEvent(input$tcl_cond_order_reset, {
    tcl$cond_order <- NULL
    removeModal()
    logger("TrendClusters: Condition order reset to default.")
  })

  # ===========================================================================

  # TMT Trend Clusters (unified route  -" called when rv$data_source == "tmt")
  # ===========================================================================
  .run_tcl_tmt <- function() {
    # the protein table is built from the TMT summary (tmt_limma_cache);
    # tmt_master_cache is cleared when a design or shared-peptide change makes it stale
    if (is.null(rv$tmt_master_cache) || is.null(rv$tmt_limma_cache)) {
      showNotification("Please run Summarize Data first (Upload Data tab).", type = "warning")
      return()
    }
    default_conds <- rv$tmt_conditions
    cond_order <- if (!is.null(tcl$cond_order) && length(tcl$cond_order) >= 3) {
      intersect(tcl$cond_order, default_conds)
    } else {
      default_conds
    }
    if (is.null(cond_order) || length(cond_order) < 3) {
      showNotification("Trend Clusters requires at least 3 conditions.", type = "warning")
      return()
    }

    k            <- max(2L, min(20L, as.integer(isolate(input$tcl_n_clusters) %||% 6L)))
    tcl$n_clusters      <- k
    tcl$membership_thresh <- isolate(input$tcl_membership) %||% 0.5
    missing_mode <- isolate(input$tcl_missing_mode) %||% "omit"
    tcl$method   <- "fcm"

    logger(paste0("TrendClusters [TMT]: k=", k,
                  ", conditions=", paste(cond_order, collapse = " -> ")))

    withProgress(message = "Running TMT Trend Clusters...", value = 0.3, {
      # OSMSS 4.0 (A8): one logged step on the TMT summary (global.R)
      st <- osmss_page_step(rv, "tmt", "trend clusters", "tcl_compute_tmt",
        args = list(cache = rv$tmt_limma_cache, cond_order = cond_order, k = k,
                    missing_mode = missing_mode),
        logger = logger)
      .tcl_store(st, "TrendClusters [TMT]")
    })
  }

  # ===========================================================================
  # DIA Trend Clusters (unified route  -" called when rv$data_source == "dia")
  # ===========================================================================
  .run_tcl_dia <- function() {
    if (is.null(rv$dia_master_cache)) {
      showNotification("Please complete the DIA Upload Wizard first.", type = "warning")
      return()
    }
    grps <- rv$dia_cond_groups
    if (length(grps) < 3L) {
      showNotification("Trend Clusters requires at least 3 conditions.", type = "warning")
      return()
    }

    k       <- max(2L, min(20L, as.integer(isolate(input$tcl_n_clusters) %||% 6L)))
    tcl$n_clusters      <- k
    tcl$membership_thresh <- isolate(input$tcl_membership) %||% 0.5
    tcl$method          <- "fcm"
    # The missing-value mode control is implemented for the TMT route only.
    # Say so rather than silently ignoring it.
    .tcl_mm <- isolate(input$tcl_missing_mode) %||% "omit"
    if (!identical(.tcl_mm, "omit")) {
      logger(paste0("TrendClusters [DIA]: missing-value mode '", .tcl_mm,
                    "' is not implemented on the DIA route and was ignored; ",
                    "missingness is handled by group-aware filtering."))
      showNotification(
        paste0("Missing-value mode '", .tcl_mm, "' does not apply to DIA data. ",
               "DIA trend clustering uses group-aware filtering instead."),
        type = "warning", duration = 8)
    }
    withProgress(message = "Running DIA Trend Clusters...", value = 0.3, {
      # OSMSS 4.0 (A8): one logged step on the DIA summary (global.R)
      st <- osmss_page_step(rv, "dia", "trend clusters", "tcl_compute_dia",
        args = list(cache = rv$dia_master_cache, cond_groups = grps, cond_order = tcl$cond_order,
                    k = k,
                    min_sd = isolate(input$tcl_min_sd) %||% 0),
        logger = logger)
      .tcl_store(st, "TrendClusters [DIA]")
    })
  }

  # ===========================================================================
  # GENERATE  -" MSstats peptide-level pipeline → protein summaries → clustering
  # ===========================================================================
  observeEvent(input$tcl_plot_btn, {
    # Route to TMT or DIA path if appropriate data source is active
    src <- rv$data_source
    if (identical(src, "tmt")) {
      .run_tcl_tmt()
      return()
    } else if (identical(src, "dia")) {
      .run_tcl_dia()
      return()
    }

    # LF DDA path — requires wizard cache
    if (is.null(rv$lf_master_cache)) {
      showNotification(
        "Please complete the Upload Wizard (Summarize Data step) before running Trend Clusters.",
        type = "warning", duration = 8)
      return()
    }

    grps <- rv$lf_cond_groups
    if (length(grps) < 2) {
      showNotification("Define at least 2 condition groups first.", type = "warning")
      return()
    }
    if (length(grps) < 3) {
      showNotification(
        paste0(
          "Trend Clusters requires at least 3 conditions to detect meaningful ",
          "expression trajectories. With only 2 groups, use the DE module instead."
        ),
        type = "warning", duration = 10)
      return()
    }

    k <- as.integer(if (!is.null(input$tcl_n_clusters)) input$tcl_n_clusters else 6L)
    if (k < 2) k <- 2L
    if (k > 20) k <- 20L
    tcl$n_clusters <- k

    # Require e1071 for fuzzy c-means (no K-means fallback)
    if (!requireNamespace("e1071", quietly = TRUE)) {
      showNotification(
        "e1071 package is required for fuzzy c-means clustering. Install with: install.packages('e1071')",
        type = "error", duration = 10)
      return()
    }

    pipeline <- if (!is.null(rv$lf_pipeline)) rv$lf_pipeline else "ip"
    tcl$pipeline <- pipeline
    tcl$membership_thresh <- if (!is.null(input$tcl_membership))
      input$tcl_membership else 0.5

    # Reset viewing state
    tcl$highlight_gene <- NULL
    updateTextInput(session, "tcl_gene_search", value = "")

    # Check if re-summarization needed and confirm with user
    cache <- rv$lf_master_cache; meta <- rv$lf_master_cache_meta
    needs_resummarize <- is.null(cache) || is.null(meta) ||
      !identical(meta$pipeline, pipeline) ||
      (identical(pipeline, "ip") && !identical(meta$ip_sub, isolate(rv$lf_ip_sub)))

    if (needs_resummarize && isTRUE(rv$lf_cache_stale)) {
      showModal(modalDialog(
        title = tags$span(icon("rotate"), " Re-Summarization Required"),
        tags$div(class = "alert alert-info mb-0",
          tags$p(
            tags$b("A new analysis pipeline has been selected."),
            tags$br(),
            "The data will be re-summarized with the current settings before ",
            "running Trend Clusters. This may take a few minutes."
          ),
          tags$p(class = "text-muted small mb-0",
            "Pipeline: ", tags$b(pipeline),
            if (identical(pipeline, "ip")) paste0(" (", isolate(rv$lf_ip_sub), ")") else "")
        ),
        size = "m", easyClose = FALSE,
        footer = tagList(
          modalButton("Cancel"),
          actionButton("tcl_confirm_resummarize", "Continue",
                       class = "btn-primary", icon = icon("play"))
        )
      ))
      return()
    }

    # Use cache if available and matches current pipeline
    if (!is.null(cache) && !is.null(meta) &&
        identical(meta$pipeline, pipeline) &&
        (pipeline != "ip" || identical(meta$ip_sub, isolate(rv$lf_ip_sub)))) {
      logger(paste0("TCL [", pipeline, "]: Using cached summarization"))
      .run_tcl_from_cache(cache, k)
      return()
    }

    # No matching cache — direct user to wizard
    showNotification(
      "Please complete the Upload Wizard (Summarize Data step) before running Trend Clusters.",
      type = "warning", duration = 8)
  })

  observeEvent(input$tcl_confirm_resummarize, {
    removeModal()
    rv$lf_cache_stale <- FALSE
    # Re-trigger the run
    shinyjs::click("tcl_plot_btn")
  })

  # ===========================================================================
  # PIPELINE CACHE: Run Trend Clusters from pre-built lf_master_cache
  # ===========================================================================
  .run_tcl_from_cache <- function(cache, k) {
    processed   <- cache$processed
    acc_to_gene <- cache$acc_to_gene
    pld         <- processed$ProteinLevelData
    grps        <- rv$lf_cond_groups
    cond_names  <- names(grps)
    n_conds     <- length(cond_names)

    if (n_conds < 3) {
      showNotification(
        paste0(
          "Trend Clusters requires at least 3 conditions to detect meaningful ",
          "expression trajectories. With only 2 groups, use the DE module instead."
        ),
        type = "warning", duration = 10)
      return()
    }

    withProgress(message = paste0("Trend Clusters \u2014 From Cache (k=", k, ")"), value = 0.3, {
      # OSMSS 4.0 (A8): one logged step on the label-free summary (global.R)
      st <- osmss_page_step(rv, "lf_dda", "trend clusters", "tcl_compute_lf",
        args = list(cache = cache, cond_groups = grps, k = k,
                    pipeline = isolate(rv$lf_pipeline), ip_sub = isolate(rv$lf_ip_sub),
                    igg_conditions = rv$lf_igg_conditions %||% character(0)),
        logger = logger)
      .tcl_store(st, "TCL [Cache]")
    })
  }

  # A Trend Clusters step's result into the page
  .tcl_store <- function(st, tag) {
    r <- st$result
    if (!is.null(r$error)) { showNotification(r$error, type = "error"); return(invisible()) }
    for (nt in r$notes) showNotification(nt, type = "warning", duration = 6)
    for (nm in names(r$tcl)) tcl[[nm]] <- r$tcl[[nm]]
    tcl$render_count <- isolate(tcl$render_count) + 1L
    rv$provenance$trend_clusters <- r$provenance
    # the membership threshold only filters the plot (not part of the step); the
    # label-free record has always named it membership_thresh
    .thr <- if (isTRUE(r$provenance$from_cache)) "membership_thresh" else "membership_threshold"
    rv$provenance$trend_clusters[[.thr]] <- tcl$membership_thresh
    tcl$script <- if (!is.null(st$id)) list(key = st$key, id = st$id) else NULL
    logger(paste0(tag, ": Done  -  ", nrow(r$tcl$zscore_wide), " proteins, k=", r$k))
  }


  # ===========================================================================
  # Highlight control
  # ===========================================================================
  observeEvent(input$tcl_gene_search_btn, {
    gene <- trimws(input$tcl_gene_search)
    tcl$highlight_gene <- if (nchar(gene) == 0) NULL else gene
    tcl$render_count <- isolate(tcl$render_count) + 1L
  })

  # ===========================================================================
  # POST-ANALYSIS: Membership threshold live filter
  # When the user moves the slider AFTER analysis, re-render with filter.
  # ===========================================================================
  observeEvent(input$tcl_membership, {
    tcl$membership_thresh <- input$tcl_membership
    # The slider re-renders without re-clustering, so the recorded threshold
    # would otherwise go stale. Applies to whichever route produced the plot
    # currently on screen; the diagnostics themselves are not recomputed.
    if (!is.null(rv$provenance$trend_clusters))
      rv$provenance$trend_clusters$membership_threshold <- input$tcl_membership
    # Re-render only if analysis already ran
    if (!is.null(tcl$zscore_df)) {
      tcl$render_count <- isolate(tcl$render_count) + 1L
    }
  }, ignoreInit = TRUE)

  # ===========================================================================
  # Profile Plot  -" renderPlotly (delegates to shared render_trend_subplots)
  # ===========================================================================
  output$tcl_profile_plotly <- renderPlotly({
    req(tcl$zscore_df, tcl$cluster_means)
    tcl$render_count   # force-refresh dependency

    pipeline_label <- switch(
      tcl$pipeline %||% "global",
      ip     = if (identical(isolate(rv$lf_ip_sub), "invariant")) "Invariant-protein median (ProDA)" else "IP (SAINTexpress input, no normalization)",
      dia    = "DIA (log2, median-centered)",
      tmt    = "TMT",
      global = "Global (eqMedians + AFT)",
      tcl$pipeline
    )

    long_df       <- tcl$zscore_df
    cluster_means <- tcl$cluster_means
    col_labels    <- tcl$col_labels

    # Apply custom condition order if the user has set one
    cond_order <- tcl$cond_order
    if (!is.null(cond_order) && length(cond_order) > 0 && !is.null(col_labels)) {
      new_order <- intersect(cond_order, col_labels)
      if (length(new_order) == length(col_labels)) {
        old_positions <- match(new_order, col_labels)
        old_to_new    <- setNames(seq_along(new_order), old_positions)
        long_df$CondIdx       <- old_to_new[as.character(long_df$CondIdx)]
        cluster_means$CondIdx <- old_to_new[as.character(cluster_means$CondIdx)]
        long_df$Condition       <- factor(as.character(long_df$Condition),       levels = new_order)
        cluster_means$Condition <- factor(as.character(cluster_means$Condition), levels = new_order)
        col_labels <- new_order
      }
    }

    render_trend_subplots(
      long_df       = long_df,
      cluster_means = cluster_means,
      cluster_info  = tcl$cluster_info,
      col_labels    = col_labels,
      k             = tcl$n_clusters,
      highlight     = tcl$highlight_gene,
      exact_match   = isTRUE(input$tcl_exact_match),
      title         = paste0("Replicated Trend Profiles \u2014 ", pipeline_label,
                              " (k = ", tcl$n_clusters, ")"),
      method        = "fcm",
      mem_thresh    = tcl$membership_thresh
    )
  })

  # ===========================================================================
  # Cluster membership table  -" renderDT
  # ===========================================================================
  output$tcl_cluster_table <- renderDT({
    req(tcl$zscore_df)
    long_df <- tcl$zscore_df
    prot_df <- long_df[!duplicated(long_df$Accession),
                       c("Accession", "GeneName", "Cluster", "Membership")]
    prot_df <- prot_df[order(prot_df$Cluster, prot_df$GeneName), ]
    rownames(prot_df) <- NULL
    prot_df$Membership <- round(prot_df$Membership, 3)
    colnames(prot_df) <- c("Accession", "Gene", "Cluster", "Membership")

    datatable(prot_df,
      options = list(
        pageLength = 25,
        scrollY = "400px",
        dom = "frtip",
        order = list(list(2, "asc"))
      ),
      filter = "top",
      rownames = FALSE,
      class = "compact stripe hover"
    )
  })

  # ===========================================================================
  # Proteins routed out of clustering (insufficient condition coverage)
  #
  # PARITY NOTE (retained deliberately — not dead code to remove):
  # This table has no uiOutput slot in ui.R, so it is never displayed. It is kept
  # because the PTM Trends tab exposes the equivalent view (ptm_trends_excluded_table,
  # ui.R ~3026) together with a download button (ptm_trends_download_excluded,
  # ui.R ~1598). Wiring this one up is a candidate for OSMSS v4 so the label-free
  # Trend Clusters tab reaches parity with PTM Trends.
  # ===========================================================================
  output$tcl_excluded_table <- renderDT({
    req(tcl$excluded_df)
    datatable(tcl$excluded_df,
      options = list(pageLength = 25, scrollY = "400px", dom = "frtip"),
      filter = "top", rownames = FALSE, class = "compact stripe hover")
  })

  # ===========================================================================
  # CSV Download
  # ===========================================================================
  output$tcl_download_csv <- downloadHandler(
    filename = function() {
      paste0("TrendClusters_k", tcl$n_clusters, "_",
             format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv")
    },
    content = function(file) {
      req(tcl$zscore_wide, tcl$protein_df, tcl$avg_wide)

      zw  <- tcl$zscore_wide
      pdf <- tcl$protein_df
      aw  <- tcl$avg_wide
      grps <- rv$lf_cond_groups

      # Build export: Cluster | Accession | Gene | Membership | Log2 per condition | Z-score per condition
      export_df <- data.frame(
        Cluster   = zw$Cluster,
        Accession = zw$Accession,
        Gene      = zw$GeneName,
        stringsAsFactors = FALSE
      )

      # Membership score (always present  -" fuzzy c-means only)
      if ("MaxMembership" %in% colnames(zw)) {
        export_df$MaxMembership <- round(zw$MaxMembership, 4)
      }

      # Log2 intensity per condition (MSstats-summarized)
      for (col in colnames(aw)) {
        export_df[[col]] <- aw[[col]]
      }

      # Raw abundance columns from protein data (match by accession)
      all_rep_cols <- unlist(grps, use.names = FALSE)
      if ("Accession" %in% colnames(pdf)) {
        row_idx <- match(zw$Accession, pdf[["Accession"]])
        for (col in all_rep_cols) {
          if (col %in% colnames(pdf)) {
            export_df[[col]] <- as.numeric(pdf[[col]][row_idx])
          }
        }
      }

      # Z-score columns
      zcols <- grep("^ZScore_", colnames(zw), value = TRUE)
      for (col in zcols) {
        export_df[[col]] <- zw[[col]]
      }

      # Sort by cluster then gene
      export_df <- export_df[order(export_df$Cluster, export_df$Gene), ]

      write.csv(export_df, file, row.names = FALSE)
      logger(paste0("TrendClusters: CSV exported  -  ", nrow(export_df), " proteins"))
    }
  )

  # ===========================================================================
  # Status summary
  # ===========================================================================
  output$tcl_status <- renderPrint({
    if (is.null(tcl$zscore_df)) {
      cat("Load data, define condition groups, and generate the analysis to see results.\n")
    } else {
      info <- tcl$cluster_info
      info <- info[order(info$Cluster), ]
      n_total <- sum(info$n_proteins)
      pipeline_label <- switch(
        tcl$pipeline %||% "global",
        ip     = if (identical(isolate(rv$lf_ip_sub), "invariant")) "Invariant-protein median (ProDA)" else "IP (SAINTexpress input, no normalization)",
        dia    = "DIA (log2, median-centered)",
        tmt    = "TMT",
        global = "Global (eqMedians + AFT)",
        tcl$pipeline
      )
      cat(paste0("Pipeline: ", pipeline_label, "\n"))
      cat(paste0("Clustering: Fuzzy c-means\n"))
      cat(paste0("Total proteins clustered: ", n_total, "\n"))
      cat(paste0("Number of clusters (k): ", tcl$n_clusters, "\n"))
      cat(paste0("Conditions: ", length(tcl$col_labels), "\n"))
      cat(paste0("  (", paste(tcl$col_labels, collapse = " -> "), ")\n\n"))

      # Show group composition
      grps <- rv$lf_cond_groups
      cat("Condition groups:\n")
      for (i in seq_along(grps)) {
        cat(paste0("  ", names(grps)[i], ": ", length(grps[[i]]), " replicate(s)\n"))
      }
      cat("\n")

      for (i in seq_len(nrow(info))) {
        cat(paste0("  Cluster ", info$Cluster[i], ": ",
                    info$n_proteins[i], " proteins\n"))
      }
      hl <- tcl$highlight_gene
      if (!is.null(hl) && nchar(hl) > 0) {
        long_df <- tcl$zscore_df
        matches <- long_df[grepl(hl, long_df$GeneName, ignore.case = TRUE), ]
        unique_matches <- unique(matches[, c("Accession", "GeneName", "Cluster")])
        if (nrow(unique_matches) > 0) {
          cat(paste0("\nHighlighted '", hl, "':\n"))
          for (j in seq_len(nrow(unique_matches))) {
            cat(paste0("  ", unique_matches$GeneName[j],
                        " (", unique_matches$Accession[j],
                        ") -> Cluster ", unique_matches$Cluster[j], "\n"))
          }
        } else {
          cat(paste0("\nHighlighted '", hl, "': no matches\n"))
        }
      }
    }
  })
}
