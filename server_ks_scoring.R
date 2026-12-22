# server_ks_scoring.R
# ==============================================================================
# Kinase-Substrate (KS) Scoring — Shiny Module (OSMSS v4)
#
# Implements the PhosR kinaseSubstrateScore() algorithm in base R (no PhosR
# package required).  The module accepts a PhosR-format CSV upload and produces:
#   • KS Site Heatmap     — combined + motif-fallback scores (pheatmap)
#   • Kinase Activity     — median substrate Z-score per kinase (pheatmap)
#
# Modes
#   Pre-filter ON  : user selects sites (and optionally kinases) from dropdowns
#   Auto (DE-guided): sites split by padj<0.05 & log2FC>0 / <0 → two heatmaps
#   Fallback        : no DE columns present → all sites scored together
# ==============================================================================

server_ks_scoring <- function(input, output, session, rv, logger) {

  # ---------------------------------------------------------------------------
  # Reference data — reactive on species selector (human / mouse)
  # ---------------------------------------------------------------------------
  # Built on first use from the installed PhosR package (see ensure_phosr_reference() in global.R)

  .ks_ref_ready <- function() {
    if (!all(file.exists(phosr_ref_files())))
      showNotification("Preparing PhosR reference data (first use only)...", type = "message", duration = 5)
    ok <- ensure_phosr_reference(logger)
    if (!ok) showNotification(
      tagList("Kinase-Site Analysis needs the PhosR package. Install it in R with ",
              tags$code("BiocManager::install('PhosR')"), ", then restart OSMSS."),
      type = "error", duration = NULL)
    ok
  }

  .kinase_family_cache <- NULL
  .kinase_family <- function() {
    if (is.null(.kinase_family_cache)) {
      req(.ks_ref_ready())
      .kinase_family_cache <<- readRDS(phosr_ref_files()[["kinase_family"]])
    }
    .kinase_family_cache
  }

  .ks_ref <- reactive({
    req(.ks_ref_ready())
    s <- .ks_species()
    logger(paste0("[KS] Reference: ", s$species,
                  if (s$species == "mouse") paste0(" | motif weights: ",
                    if (s$mouse_weights == "mouse") "mouse (PhosR native)" else "human (default)")))
    ks_reference(s$species, s$mouse_weights)
  })

  # ---------------------------------------------------------------------------
  # Module state
  # ---------------------------------------------------------------------------
  ks_rv <- reactiveValues(
    df                   = NULL,     # parsed CSV (data.frame)
    mat_raw              = NULL,     # sites × samples matrix (after dedup)
    seqs_all             = NULL,     # named: PhosR_ID -> 15-mer flanking sequence
    has_de_cols          = FALSE,    # TRUE when log2FC / adj.pvalue columns present
    plex_labels          = NULL,     # named char: sample -> Mixture (TMT only; NULL for DIA)
    condition_labels     = NULL,     # named char: sample -> Condition (TMT only; NULL for DIA)
    mode                 = NULL,     # "prefilter" | "auto" | "all"
    result_up            = NULL,     # from ks_score() (global.R): up / pre-filter
    result_down          = NULL,     # from ks_score(): down (auto only)
    result_activity_full = NULL,     # full-dataset activity result (multi-condition rerun)
    activity_mode        = "de",    # "de" | "full" — which result the activity tab shows
    status               = "Upload a PhosR CSV to begin.",
    running              = FALSE
  )

  # ---------------------------------------------------------------------------
  # Scoring code: ks_run_pipeline() and helpers in global.R (OSMSS 4.0, A8), so
  # the page and its Script tab run the same code.
  # ---------------------------------------------------------------------------

  # ---------------------------------------------------------------------------
  # CSV upload: parse, deduplicate, update dropdowns (ks_read_csv, recorded as
  # the first step of this page's own record, rv$ks_step_log)
  # ---------------------------------------------------------------------------
  observeEvent(input$ks_csv_upload, {
    req(input$ks_csv_upload)
    rv$ks_step_log <- NULL; ks_rv$script <- NULL
    tryCatch({
      rd <- osmss_run_read(NULL, "read", "ks_read_csv", input$ks_csv_upload$datapath,
                           "PhosR export from PTM DE (.csv)", logger = logger)
      r <- rd$result
      if (!is.null(r$error)) { ks_rv$status <- r$error; return() }
      rv$ks_step_log <- rd$log
      ks_rv$input                <- r
      ks_rv$plex_labels          <- r$plex_labels
      ks_rv$condition_labels     <- r$condition_labels
      ks_rv$df                   <- r$df
      ks_rv$mat_raw              <- r$mat_raw
      ks_rv$seqs_all             <- r$seqs_all
      ks_rv$has_de_cols          <- r$has_de_cols
      ks_rv$result_up            <- NULL
      ks_rv$result_down          <- NULL
      ks_rv$result_activity_full <- NULL
      ks_rv$activity_mode        <- "de"
      ks_rv$mode                 <- NULL
      sample_cols <- r$sample_cols
      plex_note <- if (!is.null(ks_rv$plex_labels))
        paste0(" | TMT: ", length(unique(ks_rv$plex_labels)), " plex(es) detected — RUV correction will be applied")
      else ""
      ks_rv$status <- paste0("Loaded: ", nrow(r$mat_raw), " sites, ", length(sample_cols), " samples.", plex_note)

      # Populate dropdowns (server-side for performance with large site lists)
      updateSelectizeInput(session, "ks_site_filter", choices = r$df$PhosR_ID, server = TRUE)
      updateSelectizeInput(session, "ks_kinase_filter", choices = .ks_ref()$all_kinase_ids, server = TRUE)
      # Sample-order picker (client-side: the drag_drop plugin needs it)
      updateSelectizeInput(session, "ks_sample_order", choices = sample_cols,
                           selected = sample_cols, server = FALSE)
    }, error = function(e) {
      ks_rv$status <- paste("Error reading CSV:", conditionMessage(e))
    })
  })

  # The species / weight choices, as the scoring functions take them
  .ks_species <- function() list(species = input$ks_species %||% "human",
                                 mouse_weights = if (identical(input$ks_mouse_weights, "mouse")) "mouse" else "human")

  # ---------------------------------------------------------------------------
  # Run button: ks_score(), recorded as a step
  # ---------------------------------------------------------------------------
  observeEvent(input$ks_run_btn, {
    if (is.null(ks_rv$df) || is.null(ks_rv$mat_raw)) {
      ks_rv$status <- "Please upload a PhosR CSV in Step 1 first."
      return()
    }
    req(.ks_ref_ready())
    ks_rv$running <- TRUE
    ks_rv$status  <- "Running KS scoring... (this may take 15-60 seconds)"
    showNotification("KS scoring running — this may take 15–60 seconds...",
                     id = "ks_running_notif", type = "message", duration = NULL)
    withProgress(message = "KS Scoring", value = 0, {
    tryCatch({
      incProgress(0.1, detail = "Scoring sites...")
      args <- c(list(input = ks_rv$input), .ks_species(),
                list(pre_filter_on      = isTRUE(input$ks_prefilter_on),
                     selected_sites     = input$ks_site_filter,
                     selected_kinases   = input$ks_kinase_filter,
                     show_all_kinases   = isTRUE(input$ks_show_all_kinases),
                     show_all_sig_sites = isTRUE(input$ks_show_all_sig_sites)))
      res <- osmss_step(rv, "ks_step_log", "kinase scoring", "ks_score", args = args,
                        from = list(input = osmss_ref("read")), logger = logger)
      incProgress(0.8, detail = "Done.")
      if (!is.null(res$error)) {
        ks_rv$status  <- res$error
        ks_rv$running <- FALSE
        removeNotification("ks_running_notif")
        return()
      }
      ks_rv$result_up   <- res$result_up
      ks_rv$result_down <- res$result_down
      ks_rv$mode        <- res$mode
      ks_rv$status      <- res$status
      ks_rv$script      <- if (!is.null(rv$ks_step_log)) "kinase scoring" else NULL
      ks_rv$running <- FALSE
      removeNotification("ks_running_notif")
      showNotification(ks_rv$status, type = "message", duration = 8)
    }, error = function(e) {
      ks_rv$status  <- paste("Scoring error:", conditionMessage(e))
      ks_rv$running <- FALSE
      removeNotification("ks_running_notif")
      showNotification(paste("KS Scoring failed:", conditionMessage(e)),
                       type = "error", duration = 15)
    })
    }) # end withProgress
  })

  # ---------------------------------------------------------------------------
  # Full-dataset activity rerun (multi-condition button): ks_full_activity(),
  # recorded as a step. Only the activity result is stored; the up/down heatmaps
  # are unchanged.
  # ---------------------------------------------------------------------------
  observeEvent(input$ks_run_full_activity, {
    req(!is.null(ks_rv$mat_raw))
    req(.ks_ref_ready())
    ks_rv$running <- TRUE
    showNotification(
      "Recomputing kinase activity with all PTMs — this may take 30–90 seconds...",
      id = "ks_full_notif", type = "message", duration = NULL)
    withProgress(message = "KS Activity (all PTMs)", value = 0, {
    tryCatch({
      incProgress(0.2, detail = "Scoring all sites...")
      args <- c(list(input = ks_rv$input), .ks_species(),
                list(show_all_kinases = isTRUE(input$ks_show_all_kinases)))
      res_full <- osmss_step(rv, "ks_step_log", "kinase activity, all sites", "ks_full_activity",
                             args = args, from = list(input = osmss_ref("read")), logger = logger)
      incProgress(0.7, detail = "Done.")
      ks_rv$result_activity_full <- res_full
      ks_rv$activity_mode        <- "full"
      ks_rv$running              <- FALSE
      ks_rv$script <- if (!is.null(rv$ks_step_log)) "kinase activity, all sites" else NULL
      removeNotification("ks_full_notif")
      showNotification(
        paste0("Full-dataset activity computed: ", length(res_full$selected_sites),
               " sites, ", length(res_full$selected_kinases), " kinases."),
        type = "message", duration = 8)
    }, error = function(e) {
      ks_rv$running <- FALSE
      removeNotification("ks_full_notif")
      showNotification(paste("Full-activity rerun failed:", conditionMessage(e)),
                       type = "error", duration = 15)
    })
    }) # end withProgress
  })

  scriptServer("ks_script",
    log_fn    = reactive(rv$ks_step_log),
    target_fn = reactive(ks_rv$script),
    note_fn   = reactive(if (!is.null(ks_rv$result_up %||% ks_rv$result_down) && is.null(ks_rv$script))
                           OSMSS_SCRIPT_NO_RECORD_UPLOAD else NULL))

  # ---------------------------------------------------------------------------
  # ---------------------------------------------------------------------------
  # pheatmap render helpers
  # ---------------------------------------------------------------------------

  # Build row labels from PhosR_IDs ("GENE RESIDUE" format)
  .row_labels <- function(ids, df_local) {
    gene_map <- setNames(df_local$Gene,    df_local$PhosR_ID)
    res_map  <- setNames(df_local$Residue, df_local$PhosR_ID)
    vapply(ids, function(pid) {
      gene <- gene_map[pid]
      r    <- res_map[pid]
      if (!is.na(gene) && nchar(trimws(gene)) > 0L)
        paste0(trimws(gene), " ", r)
      else
        pid
    }, character(1L))
  }

  # Render KS site heatmap (pheatmap); called inside renderPlot
  .render_ks_heatmap <- function(res) {
    req(!is.null(res))

    score_mat        <- res$score_mat
    selected_sites   <- res$selected_sites
    selected_kinases <- res$selected_kinases
    missing_sites    <- res$missing_sites

    req(length(selected_sites) > 0L, length(selected_kinases) > 0L)

    heat_mat <- score_mat[selected_sites, selected_kinases, drop = FALSE]

    # Append N/A rows for sites not found / below quantification cutoff
    if (length(missing_sites) > 0L) {
      na_rows   <- matrix(NA_real_,
                          nrow     = length(missing_sites),
                          ncol     = ncol(heat_mat),
                          dimnames = list(missing_sites, colnames(heat_mat)))
      heat_disp <- rbind(heat_mat, na_rows)
    } else {
      heat_disp <- heat_mat
    }

    # Row labels
    found_labs <- .row_labels(selected_sites, ks_rv$df)
    if (length(missing_sites) > 0L) {
      miss_labs  <- setNames(
        paste0("[N/A] ", sub(";$", "", missing_sites)),
        missing_sites)
      row_labels <- c(found_labs, miss_labs)
    } else {
      row_labels <- found_labs
    }

    # Kinase family annotation (columns)
    kfam_df <- as.data.frame(.kinase_family(), stringsAsFactors = FALSE)
    ann_col <- data.frame(
      Group  = kfam_df[match(selected_kinases, rownames(kfam_df)), "kinase_group"],
      Family = kfam_df[match(selected_kinases, rownames(kfam_df)), "kinase_family"],
      stringsAsFactors = TRUE
    )
    rownames(ann_col) <- selected_kinases
    ann_col[is.na(ann_col$Group),  "Group"]  <- "Unknown"
    ann_col[is.na(ann_col$Family), "Family"] <- "Unknown"

    # PSP / status row annotation
    psp_known_sites <- unique(unlist(.ks_ref()$substrate_list, use.names = FALSE))
    psp_flag <- ifelse(
      rownames(heat_disp) %in% psp_known_sites, "PSP known",
      ifelse(rownames(heat_disp) %in% missing_sites, "not in dataset",
             "motif only"))

    psp_lev <- c("PSP known", "motif only", "not in dataset")
    ann_row <- data.frame(
      PSP = factor(psp_flag, levels = psp_lev),
      row.names = rownames(heat_disp)
    )
    ann_colors <- list(
      PSP = c("PSP known"      = "#E69F00",
              "motif only"     = "#CCCCCC",
              "not in dataset" = "#EEEEEE")
    )
    if (length(missing_sites) > 0L) {
      status_vec     <- c(rep("found",              nrow(heat_mat)),
                          rep("below cutoff / N/A", length(missing_sites)))
      ann_row$Status <- factor(status_vec, levels = c("found", "below cutoff / N/A"))
      ann_colors$Status <- c("found" = "#F5F5F5", "below cutoff / N/A" = "#CC3333")
    }

    # Title
    dir_suffix <- switch(res$mode,
      auto_up   = " — Upregulated (padj<0.05, log2FC>0)",
      auto_down = " — Downregulated (padj<0.05, log2FC<0)",
      prefilter = " — Selected Sites",
      all       = " — All Sites",
      "")
    missing_note <- if (length(missing_sites) > 0L)
      paste0("\n[", length(missing_sites), " site(s) not in dataset: ",
             paste(head(sub(";$", "", missing_sites), 4L), collapse = ", "),
             if (length(missing_sites) > 4L) ", ..." else "", "]")
    else ""

    title_str <- paste0(
      res$score_label, dir_suffix, "\n",
      nrow(heat_mat), " sites \u00d7 ", length(selected_kinases), " kinases",
      missing_note)

    pheatmap::pheatmap(
      mat               = heat_disp,
      labels_row        = row_labels,
      annotation_col    = ann_col,
      annotation_row    = ann_row,
      annotation_colors = ann_colors,
      cluster_rows      = res$cluster_rows && nrow(heat_mat) > 1L,
      cluster_cols      = res$cluster_cols && ncol(heat_mat) > 1L,
      clustering_method = "ward.D2",
      na_col            = "#EEEEEE",
      cellwidth         = 9,
      cellheight        = 9,
      border_color      = "grey85",
      fontsize_row      = 6,
      fontsize_col      = 6,
      main              = title_str
    )
  }

  # Render kinase activity heatmap
  .render_activity_heatmap <- function(res, show_all = FALSE, sample_order = NULL) {
    req(!is.null(res))

    kin_summary      <- res$kin_summary
    ks_activity_mat  <- res$ks_activity_mat
    ks_activity_type <- res$ks_activity_type  # named char: kinase -> "PSP confirmed" / "Proxy"

    # All scored kinases are now in ks_activity_mat; fall back gracefully
    # if for some reason ks_activity_type is missing (old result object)
    if (is.null(ks_activity_type))
      ks_activity_type <- setNames(
        rep("PSP confirmed", nrow(ks_activity_mat)), rownames(ks_activity_mat))

    all_in_mat <- intersect(kin_summary$Kinase, rownames(ks_activity_mat))

    # When a user kinase filter was applied (cluster_cols == FALSE signals this),
    # restrict the activity heatmap to the same kinase set used in the KS heatmap.
    user_kin_filter <- !isTRUE(res$cluster_cols)
    if (user_kin_filter) {
      act_kinases <- intersect(res$selected_kinases, rownames(ks_activity_mat))
    } else if (show_all) {
      act_kinases <- all_in_mat
    } else {
      act_kinases <- head(all_in_mat, 40L)
    }
    req(length(act_kinases) > 0L)

    act_mat   <- ks_activity_mat[act_kinases, , drop = FALSE]
    act_types <- ks_activity_type[act_kinases]

    # Drop all-NA rows (kinases whose proxy could not be computed, e.g. mouse
    # kinases with no PWM entry). pheatmap's hclust cannot handle all-NA rows.
    valid_rows <- rowSums(!is.na(act_mat)) > 0L
    act_mat    <- act_mat[valid_rows,  , drop = FALSE]
    act_types  <- act_types[valid_rows]
    act_kinases <- rownames(act_mat)

    # Apply custom sample order when provided
    if (!is.null(sample_order) && length(sample_order) > 0L) {
      valid_cols   <- sample_order[sample_order %in% colnames(act_mat)]
      leftover     <- setdiff(colnames(act_mat), valid_cols)   # any not in list
      act_mat      <- act_mat[, c(valid_cols, leftover), drop = FALSE]
      cluster_cols_val <- FALSE
    } else {
      cluster_cols_val <- ncol(act_mat) > 1L
    }

    n_psp   <- sum(act_types == "PSP confirmed",   na.rm = TRUE)
    n_proxy <- sum(act_types == "Proxy (top sites)", na.rm = TRUE)
    title_str <- paste0(
      "Kinase Activity \u2014 Z-score profile (",
      if (user_kin_filter) paste0(nrow(act_mat), " selected kinases")
      else if (show_all) paste0(nrow(act_mat), " kinases") else "top 40",
      ": ", n_psp, " PSP-confirmed, ", n_proxy, " proxy",
      if (!is.null(sample_order) && length(sample_order) > 0L) ", custom sample order" else "",
      ")")

    kfam_df <- as.data.frame(.kinase_family(), stringsAsFactors = FALSE)
    ann_row <- data.frame(
      Source = factor(act_types,
                      levels = c("PSP confirmed", "Proxy (top sites)")),
      Group  = kfam_df[match(act_kinases, rownames(kfam_df)), "kinase_group"],
      Family = kfam_df[match(act_kinases, rownames(kfam_df)), "kinase_family"],
      stringsAsFactors = TRUE
    )
    rownames(ann_row) <- act_kinases
    ann_row[is.na(ann_row$Group),  "Group"]  <- "Unknown"
    ann_row[is.na(ann_row$Family), "Family"] <- "Unknown"
    ann_colors <- list(
      Source = c("PSP confirmed"    = "#E69F00",
                 "Proxy (top sites)" = "#BBBBBB")
    )

    pheatmap::pheatmap(
      mat               = act_mat,
      annotation_row    = ann_row,
      annotation_colors = ann_colors,
      cluster_rows      = nrow(act_mat) > 1L,
      cluster_cols      = cluster_cols_val,
      clustering_method = "ward.D2",
      cellwidth         = 12,
      cellheight        = 9,
      border_color      = "grey85",
      fontsize_row      = 7,
      fontsize_col      = 7,
      main              = title_str
    )
  }

  # ---------------------------------------------------------------------------
  # Dynamic height helper
  # ---------------------------------------------------------------------------
  .plot_height <- function(n_sites, base = 120, per_row = 10, min_h = 400, max_h = 2000) {
    max(min_h, min(max_h, base + n_sites * per_row))
  }

  # ---------------------------------------------------------------------------
  # renderPlot outputs
  # ---------------------------------------------------------------------------
  output$ks_heatmap_up <- renderPlot({
    req(!is.null(ks_rv$result_up))
    .render_ks_heatmap(ks_rv$result_up)
  }, height = function() {
    res <- ks_rv$result_up
    if (is.null(res)) return(600)
    .plot_height(length(res$selected_sites) + length(res$missing_sites))
  })

  output$ks_heatmap_down <- renderPlot({
    req(!is.null(ks_rv$result_down))
    .render_ks_heatmap(ks_rv$result_down)
  }, height = function() {
    res <- ks_rv$result_down
    if (is.null(res)) return(600)
    .plot_height(length(res$selected_sites))
  })

  # Helper: pick the activity result to display based on current mode
  .activity_res <- function() {
    if (ks_rv$activity_mode == "full" && !is.null(ks_rv$result_activity_full))
      ks_rv$result_activity_full
    else if (!is.null(ks_rv$result_up))
      ks_rv$result_up
    else
      ks_rv$result_down
  }

  output$ks_activity_heatmap <- renderPlot({
    res <- .activity_res()
    req(!is.null(res))
    custom_order <- if (isTRUE(input$ks_custom_sample_order)) input$ks_sample_order else NULL
    .render_activity_heatmap(res,
                             show_all     = isTRUE(input$ks_show_all_kinases),
                             sample_order = custom_order)
  }, height = function() {
    res <- .activity_res()
    if (is.null(res)) return(540)
    n_kin <- if (isTRUE(input$ks_show_all_kinases))
      nrow(res$ks_activity_mat)
    else
      min(40L, nrow(res$ks_activity_mat))
    max(400, min(2000, 120 + n_kin * 14))
  })

  # ---------------------------------------------------------------------------
  # Status text
  # ---------------------------------------------------------------------------
  output$ks_status_text <- renderText({ ks_rv$status })

  # ---------------------------------------------------------------------------
  # Visibility flags (used by conditionalPanel in ui.R)
  # NOTE: must use renderText(), not reactive() — only render functions send
  # values to the JS client for conditionalPanel evaluation.
  # ---------------------------------------------------------------------------
  output$ks_has_result_up   <- renderText({ if (!is.null(ks_rv$result_up))   "yes" else "" })
  output$ks_has_result_down <- renderText({ if (!is.null(ks_rv$result_down))  "yes" else "" })
  output$ks_activity_mode   <- renderText({ ks_rv$activity_mode })
  output$ks_has_plex        <- renderText({ if (!is.null(ks_rv$plex_labels))  "yes" else "" })

  outputOptions(output, "ks_has_result_up",   suspendWhenHidden = FALSE)
  outputOptions(output, "ks_has_result_down",  suspendWhenHidden = FALSE)
  outputOptions(output, "ks_activity_mode",    suspendWhenHidden = FALSE)
  outputOptions(output, "ks_has_plex",         suspendWhenHidden = FALSE)

  # ---------------------------------------------------------------------------
  # Download handlers — PDF with dynamic dimensions
  # ---------------------------------------------------------------------------
  # Inches per cell for pheatmap output (cellwidth/cellheight = 9pt = 9/72 in)
  .pdf_dims_heatmap <- function(n_sites, n_kinases) {
    cell_in <- 9 / 72
    w <- max(10, n_kinases * cell_in + 5)   # +5 for row labels + annotations
    h <- max(8,  n_sites   * cell_in + 4)   # +4 for col labels + annotations
    list(width = w, height = h)
  }
  .pdf_dims_activity <- function(n_kinases, n_samples) {
    cell_in_r <- 9  / 72   # cellheight for kinase rows
    cell_in_c <- 12 / 72   # cellwidth  for sample cols
    w <- max(8, n_samples  * cell_in_c + 4)
    h <- max(8, n_kinases  * cell_in_r + 3)
    list(width = w, height = h)
  }

  .pdf_download <- function(render_fn, name_stem, dims_fn = NULL) {
    downloadHandler(
      filename = function() {
        paste0(name_stem, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".pdf")
      },
      content = function(file) {
        tmp <- tempfile(fileext = ".pdf")
        dims <- if (!is.null(dims_fn)) dims_fn() else list(width = 18, height = 10)
        tryCatch({
          grDevices::pdf(tmp, width = dims$width, height = dims$height)
          render_fn()
          grDevices::dev.off()
          file.copy(tmp, file, overwrite = TRUE)
        }, error = function(e) {
          try(grDevices::dev.off(), silent = TRUE)
          writeLines(paste("PDF generation failed:", conditionMessage(e)), file)
        })
      },
      contentType = "application/pdf"
    )
  }

  output$ks_pdf_up <- .pdf_download(
    function() .render_ks_heatmap(ks_rv$result_up),
    "ks_heatmap_up",
    dims_fn = function() {
      res <- ks_rv$result_up
      if (is.null(res)) return(list(width = 18, height = 10))
      .pdf_dims_heatmap(
        length(res$selected_sites) + length(res$missing_sites),
        length(res$selected_kinases)
      )
    }
  )

  output$ks_pdf_down <- .pdf_download(
    function() .render_ks_heatmap(ks_rv$result_down),
    "ks_heatmap_down",
    dims_fn = function() {
      res <- ks_rv$result_down
      if (is.null(res)) return(list(width = 18, height = 10))
      .pdf_dims_heatmap(
        length(res$selected_sites),
        length(res$selected_kinases)
      )
    }
  )

  output$ks_pdf_activity <- .pdf_download(
    function() {
      res          <- .activity_res()
      custom_order <- if (isTRUE(input$ks_custom_sample_order)) input$ks_sample_order else NULL
      .render_activity_heatmap(res,
                               show_all     = isTRUE(input$ks_show_all_kinases),
                               sample_order = custom_order)
    },
    "ks_kinase_activity",
    dims_fn = function() {
      res <- .activity_res()
      if (is.null(res)) return(list(width = 14, height = 10))
      n_kin <- if (isTRUE(input$ks_show_all_kinases))
        nrow(res$ks_activity_mat)
      else
        min(40L, nrow(res$ks_activity_mat))
      .pdf_dims_activity(n_kin, ncol(res$ks_activity_mat))
    }
  )

  # ---------------------------------------------------------------------------
  # Kinase ranking plot (ggplot2 lollipop) — all kinases from score_mat,
  # ranked by mean score, colored by kinase group.  Works at any scale.
  # ---------------------------------------------------------------------------
  .render_kinase_ranking <- function(res) {
    req(!is.null(res))
    score_mat <- res$score_mat
    req(ncol(score_mat) > 0L)

    kin_means <- sort(colMeans(score_mat, na.rm = TRUE), decreasing = TRUE,
                      na.last = NA)
    kfam_df   <- as.data.frame(.kinase_family(), stringsAsFactors = FALSE)

    df_plot <- data.frame(
      Kinase     = names(kin_means),
      Mean_Score = as.numeric(kin_means),
      stringsAsFactors = FALSE
    )
    df_plot$Group <- kfam_df[match(df_plot$Kinase, rownames(kfam_df)), "kinase_group"]
    df_plot$Group[is.na(df_plot$Group)] <- "Other"
    df_plot$Kinase <- factor(df_plot$Kinase, levels = rev(df_plot$Kinase))

    # Group colour palette (up to ~10 groups)
    grp_lvls <- unique(as.character(df_plot$Group))
    pal <- setNames(
      c("#E69F00","#56B4E9","#009E73","#F0E442","#0072B2",
        "#D55E00","#CC79A7","#999999","#44AA99","#882255","#DDDDDD"),
      c(grp_lvls, rep("Other", max(0L, 11L - length(grp_lvls))))[seq_along(grp_lvls)]
    )

    ggplot2::ggplot(df_plot,
        ggplot2::aes(x = Mean_Score, y = Kinase, colour = Group)) +
      ggplot2::geom_segment(
        ggplot2::aes(x = 0, xend = Mean_Score, y = Kinase, yend = Kinase),
        linewidth = 0.4, alpha = 0.6) +
      ggplot2::geom_point(size = 2) +
      ggplot2::scale_colour_manual(values = pal, name = "Kinase Group") +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.04))) +
      ggplot2::labs(
        x     = "Mean KS Score",
        y     = NULL,
        title = paste0("Kinase Ranking \u2014 ",
                       nrow(df_plot), " kinases, ",
                       length(res$selected_sites), " sites")
      ) +
      ggplot2::theme_minimal(base_size = 8) +
      ggplot2::theme(
        axis.text.y     = ggplot2::element_text(size = 6),
        legend.position = "right",
        panel.grid.major.y = ggplot2::element_blank(),
        panel.grid.minor   = ggplot2::element_blank()
      )
  }

  output$ks_ranking_plot <- renderPlot({
    res <- if (!is.null(ks_rv$result_up)) ks_rv$result_up else ks_rv$result_down
    req(!is.null(res))
    .render_kinase_ranking(res)
  }, height = function() {
    res <- if (!is.null(ks_rv$result_up)) ks_rv$result_up else ks_rv$result_down
    if (is.null(res)) return(600)
    n_scored <- sum(!is.nan(colMeans(res$score_mat, na.rm = TRUE)))
    max(500, min(4000, n_scored * 9 + 120))
  })

  output$ks_pdf_ranking <- .pdf_download(
    function() {
      res <- if (!is.null(ks_rv$result_up)) ks_rv$result_up else ks_rv$result_down
      print(.render_kinase_ranking(res))
    },
    "ks_kinase_ranking",
    dims_fn = function() {
      res <- if (!is.null(ks_rv$result_up)) ks_rv$result_up else ks_rv$result_down
      if (is.null(res)) return(list(width = 8, height = 12))
      n_kin <- sum(!is.nan(colMeans(res$score_mat, na.rm = TRUE)))
      list(width = 8, height = max(6, n_kin * 0.14 + 1.5))
    }
  )
}
