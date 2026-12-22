# server_heatmap.R ==============================================================
# Server logic for Heatmap module.
# Two LF DDA pipelines (reads from wizard cache — rv$lf_master_cache):
#   1. IP (Immunoprecipitation) - invariant-protein median normalization via ProDA
#   2. Global (Whole Tissue)    - ProDA median normalization
# TMT: reads rv$tmt_limma_cache (limma route) or rv$tmt_master_cache (legacy).
# DIA: reads rv$dia_master_cache.
# Output: protein x sample matrix — row z-score + hierarchical clustering.
# Called from server.R as: server_heatmap(input, output, session, rv, logger)
# ==============================================================================

server_heatmap <- function(input, output, session, rv, logger) {

  # =========================================================================
  # Reactive storage
  # =========================================================================
  hm <- reactiveValues(
    # Results
    abundance_mat    = NULL,   # numeric matrix (rows = proteins, cols = samples)
    stats_df         = NULL,   # data.frame with GeneName, Accession, Variance
    gene_names       = NULL,   # character vector aligned with abundance_mat rows
    accessions       = NULL,
    all_genes        = NULL,   # unique gene names for selectize
    heatmap_obj      = NULL,   # list(plot, height, n_genes, n_samples, mode)
    render_count     = 0L,
    # Invariant reference proteins used for normalization
    ebn_refs         = NULL,   # character vector of accessions, or NULL
    ebn_acc_to_gene  = NULL,   # named character: accession -> gene name (for display)
    # Custom column order (NULL = default clustering order)
    col_order        = NULL,   # character vector of column names in user-chosen order
    # Column-to-group mapping for averaging (named char vec, or NULL)
    col_to_group     = NULL,   # e.g. c("Rep1" = "Cond1", "Rep2" = "Cond1", ...)
    # Pre-imputation matrix (after channel selection and batch correction), or
    # NULL. Used for variance ranking only -- never displayed or exported.
    observed_mat     = NULL
  )
  register_experiment_reset(rv, hm)
  methodsTextServer("hm_methods", provenance = rv$provenance, section = "heatmap")
  # OSMSS 4.0 (A8): Script tab, from the step log of the heatmap's data
  scriptServer("hm_script",
    log_fn    = reactive({ t <- hm$script; if (is.null(t)) NULL else rv[[t$key]] }),
    target_fn = reactive(hm$script$id),
    note_fn   = reactive(if (!is.null(hm$heatmap_obj) && is.null(hm$script)) OSMSS_SCRIPT_NO_RECORD else NULL))

  # =========================================================================
  # Shared helpers
  # =========================================================================

  # Parse protein-level data from PD CSV
  .parse_protein_df <- function() {
    req(rv$pd_raw_lines, rv$pd_protein_line_idx)
    header_line   <- rv$pd_raw_lines[1]
    protein_lines <- rv$pd_raw_lines[rv$pd_protein_line_idx]
    text_block    <- paste(c(header_line, protein_lines), collapse = "\n")
    tryCatch(
      read.csv(text = text_block, header = TRUE, stringsAsFactors = FALSE,
               check.names = FALSE, na.strings = c("", "NA")),
      error = function(e) {
        logger(paste0("!!! [Heatmap] Protein CSV parse error: ", e$message))
        NULL
      }
    )
  }


  # Require a package, showing notification if missing
  require_pkg <- function(pkg) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      showNotification(
        paste0("Package '", pkg, "' is not installed. ",
               "Install via: BiocManager::install('", pkg, "')"),
        type = "error", duration = 10)
      return(FALSE)
    }
    TRUE
  }

  # Build plotly heatmap -- delegates to shared build_heatmap_plotly() in global.R
  .build_heatmap <- function(mat, title_txt = "Heatmap", mode_label = "",
                             col_order_mode = "cluster", scale_mode = "zscore",
                             na_display = "zero", col_groups = NULL, ordered = NULL) {
    build_heatmap_plotly(mat, title_txt, mode_label,
                        col_order_mode = col_order_mode, col_groups = col_groups,
                        scale_mode = scale_mode,
                        na_display = na_display,
                        log_fn = logger, ordered = ordered)
  }

  # =========================================================================
  #  GENERATE HEATMAP -- dispatcher
  # =========================================================================
  .hm_dispatch <- function() {
    pipeline <- isolate(rv$lf_pipeline)
    if (is.null(pipeline)) pipeline <- "ip"
    logger(paste0("Heatmap: Generating (pipeline = ", pipeline, ")..."))

    grps <- rv$lf_cond_groups
    if (length(grps) < 2) {
      showNotification("Define at least 2 condition groups first (Step 2).",
                       type = "warning"); return()
    }
    cache <- rv$lf_master_cache
    meta  <- rv$lf_master_cache_meta
    if (is.null(cache) || is.null(meta)) {
      showNotification(
        "Please complete the Upload Wizard (Summarize Data step) before generating the heatmap.",
        type = "warning", duration = 8)
      return()
    }
    logger(paste0("HM [", pipeline, "]: Using cached summarization"))
    .run_heatmap_from_cache(cache)
  }

  # =========================================================================
  # TMT Heatmap (unified route  -" called when rv$data_source == "tmt")
  # =========================================================================
  .run_hm_tmt <- function() {
    if (is.null(rv$tmt_limma_cache)) {
      showNotification("Please run TMT Summarize Data first (Upload Data tab).", type = "warning")
      return()
    }

    missing_mode <- isolate(input$hm_missing_mode) %||% "omit"
    logger(paste0("Heatmap [TMT]: Starting (missing=", missing_mode,
                  ", route=", rv$tmt_analysis_route %||% "legacy", ")"))

    shinyjs::disable("hm_generate")
    on.exit(shinyjs::enable("hm_generate"), add = TRUE)

    withProgress(message = "Running TMT Heatmap (Limma)...", value = 0.3, {
      # OSMSS 4.0 (A8): the matrix, then the heatmap, as logged steps (global.R)
      .log0 <- isolate(rv[[OSMSS_ROUTE_LOG[["tmt"]]]])   # restored if the heatmap cannot be drawn
      st <- osmss_page_step(rv, "tmt", "heatmap matrix", "heatmap_prepare_tmt",
        args = list(cache = rv$tmt_limma_cache, missing_mode = missing_mode,
                    tmt_route = rv$tmt_analysis_route), logger = logger)
      .hm_from_prep(st, "Heatmap [TMT limma]: Done  -  ", .log0)
    })
  }


  # =========================================================================
  # DIA Heatmap (unified route  -" called when rv$data_source == "dia")
  # =========================================================================
  .run_hm_dia <- function() {
    if (is.null(rv$dia_master_cache)) {
      showNotification("Please complete the DIA Upload Wizard first.", type = "warning")
      return()
    }

    shinyjs::disable("hm_generate")
    on.exit(shinyjs::enable("hm_generate"), add = TRUE)

    withProgress(message = "Building DIA Heatmap...", value = 0.3, {
      # OSMSS 4.0 (A8): the matrix, then the heatmap, as logged steps (global.R)
      .log0 <- isolate(rv[[OSMSS_ROUTE_LOG[["dia"]]]])   # restored if the heatmap cannot be drawn
      st <- osmss_page_step(rv, "dia", "heatmap matrix", "heatmap_prepare_dia",
        args = list(cache = rv$dia_master_cache, cond_groups = rv$dia_cond_groups,
                    batch_groups = if (isTRUE(rv$dia_batch_corrected)) rv$dia_batch_groups else NULL,
                    missing_mode = isolate(input$hm_missing_mode) %||% "omit",
                    n_top = isolate(input$hm_n_top) %||% 50L,
                    selected_genes = isolate(input$hm_gene_filter) %||% character(0)),
        logger = logger)
      .hm_from_prep(st, "[Heatmap DIA] Done: ", .log0)
    })
  }

  # =========================================================================
  # GENERATE HEATMAP button handler  -" source router + LF DDA path
  # =========================================================================
  observeEvent(input$hm_generate, {
    # Route to TMT or DIA path if appropriate data source is active
    src <- rv$data_source
    if (identical(src, "tmt")) {
      .run_hm_tmt()
      return()
    } else if (identical(src, "dia")) {
      .run_hm_dia()
      return()
    }

    # LF DDA path (unchanged)
    if (is.null(rv$lf_master_cache) && is.null(rv$pd_raw_lines)) {
      showNotification("Please run the Upload Wizard first to summarize data.", type = "warning")
      return()
    }

    shinyjs::disable("hm_generate")
    on.exit(shinyjs::enable("hm_generate"), add = TRUE)

    pipeline <- isolate(rv$lf_pipeline)
    if (is.null(pipeline)) pipeline <- "ip"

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
              "generating the heatmap. This may take a few minutes."
            ),
            tags$p(class = "text-muted small mb-0",
              "Pipeline: ", tags$b(pipeline),
              if (identical(pipeline, "ip")) paste0(" (", isolate(rv$lf_ip_sub), ")") else "")
          ),
          size = "m", easyClose = FALSE,
          footer = tagList(
            modalButton("Cancel"),
            actionButton("hm_confirm_resummarize", "Continue",
                         class = "btn-primary", icon = icon("play"))
          )
        ))
        return()
    }

    .hm_dispatch()
  })

  observeEvent(input$hm_confirm_resummarize, {
    removeModal()
    rv$lf_cache_stale <- FALSE
    .hm_dispatch()
  })


  # =========================================================================
  #  Select top genes & build heatmap from results
  # =========================================================================
  # A data type's heatmap matrix (step result) into the page, then the heatmap
  .hm_from_prep <- function(st, done_tag, log0 = NULL) {
    pr <- st$result
    if (!is.null(pr$error)) { showNotification(pr$error, type = "error"); return(invisible()) }
    # the page takes the new matrix only when its heatmap can be drawn
    ok <- .finalize_heatmap(pr, prep_step = if (!is.null(st$id)) list(key = st$key, id = st$id) else NULL,
                            mode_label = pr$mode_label, new_prep = TRUE)
    if (!isTRUE(ok)) {
      # the page keeps the heatmap it had: so does the step record
      if (!is.null(st$key)) rv[[st$key]] <- log0
      return(invisible())
    }
    if (!is.null(pr$all_genes)) {   # DIA: the picker offers every protein
      hm$all_genes <- pr$all_genes
      updateSelectizeInput(session, "hm_gene_filter",
                           choices = hm$all_genes, selected = character(0), server = TRUE)
    }
    logger(paste0(done_tag, nrow(pr$abundance_mat), " proteins x ", ncol(pr$abundance_mat), " samples."))
  }

  # The heatmap from a matrix step's result, with the current view choices:
  # one logged step (heatmap_compute, global.R), then the plot. new_prep: a new
  # matrix from Generate, stored on the page only when the heatmap succeeds.
  # Returns TRUE when drawn.
  .finalize_heatmap <- function(prep, prep_step = hm$prep_step, mode_label = "",
                                update_gene_list = TRUE, new_prep = FALSE) {
    if (is.null(prep)) return(FALSE)
    args <- list(prep = prep, n_top = isolate(input$hm_n_top),
                 selected_genes = isolate(input$hm_gene_filter) %||% character(0),
                 avg_by_condition = isTRUE(isolate(input$hm_avg_by_cond)),
                 scale_mode = isolate(input$hm_scale_mode) %||% "zscore",
                 col_order_choice = isolate(input$hm_col_order_mode) %||% "group",
                 manual_col_order = hm$col_order,
                 # the matrix's own missing-value mode (the radio applies at Generate)
                 missing_mode = prep$provenance$missing_mode %||% isolate(input$hm_missing_mode) %||% "omit",
                 mode_label = mode_label)
    k <- prep_step
    r <- if (!is.null(k)) {
      osmss_step(rv, k$key, "heatmap", "heatmap_compute", args = args,
                 from = list(prep = osmss_ref(k$id)), logger = logger)
    } else do.call(heatmap_compute, c(args, list(logger = logger)))
    if (!is.null(r$error)) {
      showNotification(r$error, type = if (grepl("match", r$error)) "warning" else "error")
      # as before 4.0: a gene filter that matched nothing is cleared, so the next try works
      updateSelectizeInput(session, "hm_gene_filter", selected = character(0), server = TRUE)
      return(FALSE)
    }
    if (isTRUE(new_prep)) {
      hm$prep         <- prep
      hm$prep_step    <- prep_step
      hm$observed_mat <- prep$observed_mat
      hm$col_to_group <- prep$col_to_group
      hm$full_mat     <- prep$full_mat
      hm$acc_to_gene  <- prep$acc_to_gene
      hm$na_display   <- prep$na_display
      rv$provenance$heatmap <- prep$provenance
    }
    # the Script tab only for a step actually recorded on the current data
    .st <- if (!is.null(k)) Filter(function(x) identical(x$id, "heatmap"), isolate(rv[[k$key]])$steps %||% list()) else list()
    hm$script <- if (length(.st) && identical(.st[[1]]$from$prep$step, k$id)) list(key = k$key, id = "heatmap") else NULL
    for (nt in r$notes) showNotification(nt, type = "warning")
    hm$abundance_mat <- r$abundance_mat
    hm$gene_names    <- r$gene_names
    hm$accessions    <- r$accessions
    if (update_gene_list) hm$all_genes <- r$all_genes
    updateSelectizeInput(session, "hm_gene_filter",
                         choices = hm$all_genes, selected = character(0), server = TRUE)

    existing_prov <- tryCatch(
      if (is.reactivevalues(rv$provenance$heatmap))
        isolate(reactiveValuesToList(rv$provenance$heatmap))
      else
        isolate(rv$provenance$heatmap),
      error = function(e) list()
    )
    if (length(existing_prov) > 0) {
      for (nm in names(r$prov)) rv$provenance$heatmap[[nm]] <- r$prov[[nm]]
      # rv$lf_cond_groups is NULL on the DIA and TMT routes: only assign when set
      .hm_lf_conds <- names(rv$lf_cond_groups)
      if (length(.hm_lf_conds) > 0)
        rv$provenance$heatmap$condition_names <- .hm_lf_conds
    }

    pa <- r$plot_args
    hm$heatmap_obj <- .build_heatmap(r$sub_mat, r$title, mode_label,
                                     col_order_mode = pa$col_order_mode, col_groups = pa$col_groups,
                                     scale_mode = pa$scale_mode, na_display = pa$na_display,
                                     ordered = r$ordered)
    hm$render_count <- isolate(hm$render_count) + 1
    hm$stats_df <- r$stats_df

    logger(paste0("Heatmap: Built with ", r$n_showing, " genes x ",
                  ncol(r$sub_mat), " samples (", mode_label,
                  if (r$avg_mode && !is.null(r$ctg)) ", averaged" else "", ")"))
    showNotification(
      paste0("Heatmap generated: ", r$n_showing, " genes x ",
             ncol(r$sub_mat), " samples."),
      type = "message", duration = 5)
    TRUE
  }

  # =========================================================================
  #  PIPELINE CACHE: Run Heatmap from pre-built lf_master_cache
  # =========================================================================
  .run_heatmap_from_cache <- function(cache) {
    bg <- rv$lf_batch_groups
    .bg_on <- isTRUE(rv$lf_batch_corrected) && !is.null(bg) && length(bg) >= 2
    if (.bg_on) {
      if (notify_missing_pkgs("limma", "Heatmap batch correction")) return()
      require_pkg("limma")
    }
    withProgress(message = "Heatmap \u2014 From Cache...", value = 0.3, {
      # OSMSS 4.0 (A8): the matrix, then the heatmap, as logged steps (global.R)
      .log0 <- isolate(rv[[OSMSS_ROUTE_LOG[["lf_dda"]]]])   # restored if the heatmap cannot be drawn
      st <- osmss_page_step(rv, "lf_dda", "heatmap matrix", "heatmap_prepare_lf",
        args = list(cache = cache, cond_groups = rv$lf_cond_groups, batch_groups = if (.bg_on) bg else NULL,
                    missing_mode = isolate(input$hm_missing_mode) %||% "omit",
                    de_engine = isolate(rv$lf_master_cache_meta$de_engine),
                    pipeline = isolate(rv$lf_pipeline), ip_sub = isolate(rv$lf_ip_sub),
                    igg_conditions = rv$lf_igg_conditions %||% character(0)),
        logger = logger)
      .hm_from_prep(st, "HM [Cache]: Complete. ", .log0)
    })
  }


  # =========================================================================
  #  RDS SAVE / LOAD
  # =========================================================================
  output$hm_download_csv <- downloadHandler(
    filename = function() {
      mode_safe <- gsub("[^a-zA-Z0-9_]", "_",
                         if (!is.null(hm$heatmap_obj)) hm$heatmap_obj$mode else "heatmap")
      paste0("Heatmap_", mode_safe, "_", Sys.Date(), ".csv")
    },
    content = function(file) {
      req(hm$stats_df)
      write.csv(hm$stats_df, file, row.names = FALSE)
      logger("Heatmap: CSV downloaded")
    }
  )

  # =========================================================================
  #  Column Reorder -- drag-and-drop modal (sortable::rank_list)
  # =========================================================================

  # Label showing current column order status
  output$hm_col_order_label <- renderUI({
    ord <- hm$col_order
    if (is.null(ord) || length(ord) == 0) {
      tags$p(class = "text-muted small", "Default (hierarchical clustering)")
    } else {
      tags$p(class = "small",
             tags$span(class = "badge bg-info", "Custom"),
             " ", paste(ord, collapse = " \u2192 "))
    }
  })

  # Open reorder modal
  observeEvent(input$hm_reorder_cols, {
    req(hm$abundance_mat)
    current_cols <- colnames(hm$abundance_mat)

    # If user already has a custom order, use that; otherwise matrix order
    if (!is.null(hm$col_order) && length(hm$col_order) > 0) {
      matched <- intersect(hm$col_order, current_cols)
      extras  <- setdiff(current_cols, hm$col_order)
      current_cols <- c(matched, extras)
    }

    showModal(modalDialog(
      title = tags$span(icon("arrows-up-down"), " Reorder Heatmap Columns"),
      tagList(
        helpText(class = "small text-muted",
          "Drag columns to set the display order (left to right). ",
          "Click Apply to use this order; the heatmap will re-render."),
        sortable::rank_list(
          text       = "Column Order (drag to reorder):",
          labels     = current_cols,
          input_id   = "hm_col_order_sorted",
          options    = sortable::sortable_options(multiDrag = FALSE),
          class      = "default-sortable"
        ),
        tags$div(class = "mt-2",
          actionButton("hm_col_order_reset", "Reset to Default",
                       class = "btn-outline-secondary btn-sm",
                       icon = icon("rotate-left"))
        )
      ),
      size = "m", easyClose = TRUE,
      footer = tagList(
        modalButton("Cancel"),
        actionButton("hm_col_order_save", "Apply Order",
                     class = "btn-success", icon = icon("check"))
      )
    ))
  })

  # Save column order
  observeEvent(input$hm_col_order_save, {
    new_order <- input$hm_col_order_sorted
    if (is.null(new_order) || length(new_order) == 0) {
      showNotification("No columns to order.", type = "warning")
      return()
    }
    hm$col_order <- new_order
    removeModal()
    logger(paste0("Heatmap: Column order set to: ",
                  paste(new_order, collapse = " -> ")))

    # Auto-refresh the heatmap with new order
    if (!is.null(hm$abundance_mat)) {
      mode_label <- if (!is.null(hm$heatmap_obj)) hm$heatmap_obj$mode else ""
      .finalize_heatmap(hm$prep, mode_label = mode_label, update_gene_list = FALSE)
    }
  })

  # Reset column order to default (clustering)
  observeEvent(input$hm_col_order_reset, {
    hm$col_order <- NULL
    logger("Heatmap: Column order reset to default (hierarchical clustering)")
    showNotification("Column order reset to default.", type = "message", duration = 3)
  })

  # =========================================================================
  #  Re-render when gene filter or N changes (without re-running pipeline)
  # =========================================================================
  observeEvent(input$hm_refresh, {
    req(hm$abundance_mat)

    mode_label <- if (!is.null(hm$heatmap_obj)) hm$heatmap_obj$mode else ""
    .finalize_heatmap(hm$prep, mode_label = mode_label, update_gene_list = FALSE)
  })

  # =========================================================================
  #  Heatmap Scale toggle
  # =========================================================================
  observeEvent(input$hm_scale_mode, {
    req(hm$abundance_mat)
    mode_label <- if (!is.null(hm$heatmap_obj)) hm$heatmap_obj$mode else ""
    .finalize_heatmap(hm$prep, mode_label = mode_label, update_gene_list = FALSE)
  })

  # =========================================================================
  #  Average by condition toggle
  # =========================================================================
  observeEvent(input$hm_avg_by_cond, {
    req(hm$abundance_mat)

    if (isTRUE(input$hm_avg_by_cond) && is.null(hm$col_to_group)) {
      showNotification(
        "Average by condition is only available for IP/Global pipelines (condition groups required).",
        type = "warning", duration = 6)
      updateCheckboxInput(session, "hm_avg_by_cond", value = FALSE)
      return()
    }

    # Reset manual column order when toggling (columns change)
    hm$col_order <- NULL

    mode_label <- if (!is.null(hm$heatmap_obj)) hm$heatmap_obj$mode else ""
    .finalize_heatmap(hm$prep, mode_label = mode_label, update_gene_list = FALSE)
  })

  # =========================================================================
  #  Render heatmap
  # =========================================================================
  output$hm_plotly <- renderPlotly({
    req(hm$heatmap_obj)
    hm$render_count  # dependency
    hm$heatmap_obj$plot
  })

  output$hm_plot_container <- renderUI({
    h <- if (!is.null(hm$heatmap_obj)) hm$heatmap_obj$height else 600
    plotlyOutput("hm_plotly", height = paste0(h, "px"))
  })

  # =========================================================================
  #  Invariant Reference Protein Info (displayed below heatmap)
  # =========================================================================
  output$hm_ebn_info <- renderUI({
    refs <- hm$ebn_refs
    if (is.null(refs) || length(refs) == 0) return(NULL)

    # Build display labels: GeneName (Accession) when gene name available
    acc_map <- hm$ebn_acc_to_gene
    labels <- if (!is.null(acc_map)) {
      sapply(refs, function(acc) {
        gn <- acc_map[acc]
        if (!is.na(gn) && nzchar(gn) && gn != acc) {
          paste0(gn, " (", acc, ")")
        } else {
          acc
        }
      }, USE.NAMES = FALSE)
    } else {
      refs
    }

    tags$div(
      class = "alert alert-info py-2 px-3 mt-3 mb-0",
      style = "font-size: 0.88em;",
      tags$strong(icon("dna"), " Invariant Reference Proteins"),
      tags$span(class = "badge bg-primary ms-2", length(refs)),
      tags$p(class = "mb-0 mt-1",
        "The following proteins were used as endogenous normalization standards ",
        "(invariant-protein median normalization via ProDA):"),
      tags$div(class = "mt-1",
        style = "max-height: 120px; overflow-y: auto;",
        tags$small(paste(labels, collapse = " \u2022 "))
      )
    )
  })

  # =========================================================================
  #  Statistics table
  # =========================================================================
  output$hm_stats_table <- DT::renderDT({
    req(hm$stats_df)
    df <- hm$stats_df

    # Identify numeric columns beyond GeneName/Accession for rounding
    numeric_cols <- names(df)[sapply(df, is.numeric)]

    DT::datatable(
      df,
      options = list(pageLength = 25, scrollX = TRUE,
                     order = list(list(2, "desc"))),
      rownames = FALSE,
      filter = "top"
    ) %>% DT::formatRound(columns = numeric_cols, digits = 3)
  })

  # =========================================================================
  #  Status
  # =========================================================================
  output$hm_status <- renderPrint({
    if (is.null(hm$heatmap_obj)) {
      cat("Upload a CSV, define condition groups, and generate the heatmap.\n")
      cat("Pipelines:\n")
      cat("  IP (Immunoprecipitation) - invariant-protein median normalization (ProDA)\n")
      cat("  Global (Whole Tissue)    - equalizeMedians \u2192 TMP \u2192 AFT imputation\n")
      cat("  PD Normalized            - Direct use of PD-normalized abundances\n")
      cat("\nIP and Global read from wizard cache (ProDA + QFeatures summarization).\n")
      cat("Proteins ranked by variance. Row Z-score applied for display.\n")
      cat("Row/column ordering: Hierarchical clustering (Euclidean distance, Ward.D2 linkage)\n")
    } else {
      obj <- hm$heatmap_obj
      # If DE was run via SAINT, annotate the mode label accordingly
      de_prov <- tryCatch(isolate(rv$provenance$de), error = function(e) NULL)
      is_saint_de <- !is.null(de_prov) &&
        identical(de_prov$analysis_mode %||% de_prov$de_engine, "saint")
      mode_display <- if (is_saint_de) {
        bait <- de_prov$bait_protein %||% "unknown"
        paste0("IP (SAINTexpress)  -  Bait: ", bait)
      } else {
        obj$mode
      }
      cat(paste0("Heatmap: ", obj$n_genes, " genes x ", obj$n_samples,
                 " samples\n"))
      cat(paste0("Mode: ", mode_display, "\n"))
      cat(paste0("Row scaling: ",
                 if (identical(isolate(input$hm_scale_mode) %||% "zscore", "abundance"))
                   "none (log2 abundance)" else "Row Z-score", "\n"))
      cat("Row/column ordering: Hierarchical clustering (Euclidean distance, Ward.D2 linkage)\n")
      if (!is.null(hm$ebn_refs) && length(hm$ebn_refs) > 0) {
        cat(paste0("Invariant reference proteins: ", length(hm$ebn_refs), "\n"))
      }
      if (!is.null(hm$stats_df)) {
        cat(paste0("Total proteins: ", nrow(hm$stats_df), "\n"))
      }
    }
  })
}
