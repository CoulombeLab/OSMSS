# server_pca.R ==================================================================
# Server logic for Proteome Discoverer > PCA Analysis module.
# Two processing pipelines:
#   1. Global (Whole Tissue)    - equalizeMedians → TMP → AFT imputation → PCA
#   2. IP (Immunoprecipitation) - invariant-protein median normalization (ProDA) → PCA
#
# Both use peptide-level summarization driven by the Upload Wizard's condition
# groups; PCA itself consumes rv$lf_master_cache.
#
# Output: PC1 vs PC2 scatter plot + scree plot + CV analysis.
# Called from server.R as: server_pca(input, output, session, rv, logger)
# ==============================================================================

server_pca <- function(input, output, session, rv, logger) {

  # =========================================================================
  # Reactive storage
  # =========================================================================
  pca_rv <- reactiveValues(
    # Pipeline mode
    pipeline         = "global",  # "global" | "ip"
    # Condition groups (Global / IP modes)
    cond_groups      = list(),    # named list: cond_name -> c(col1, col2, ...)
    # Results
    pca_result       = NULL,      # prcomp() output
    pca_scores       = NULL,      # data.frame of PC scores + Sample + Group
    pca_mat          = NULL,      # transposed matrix used for PCA (rows=samples, cols=proteins)
    cv_groups        = NULL,      # named list: group_name -> vector of sample row names
    # Reference-panel state
    pending          = NULL,      # list(...) saved state for the IgG modal
    ebn_refs         = NULL       # character vector of invariant reference protein accessions
  )
  register_experiment_reset(rv, pca_rv)
  methodsTextServer("pca_methods", provenance = rv$provenance, section = "pca")

  # =========================================================================
  # SUMMARIZATION CACHE — Summarize / Export / Import
  # =========================================================================
  output$pca_export_summarization <- downloadHandler(
    filename = function() paste0("LF_Summarization_", format(Sys.time(), "%Y%m%d_%H%M"), ".rds"),
    content = function(file) {
      cache <- rv$lf_master_cache
      if (is.null(cache)) {
        showNotification("No summarization to export.", type = "warning")
        saveRDS(list(type = "lf_summarization_empty", error = "No cache"), file)
        return()
      }
      saveRDS(list(type = "lf_summarization", version = 1L, osmss_version = OSMSS_VERSION,
                   cache = cache, meta = rv$lf_master_cache_meta), file)
      logger("PCA: Summarization exported")
    }
  )

  observe({
    if (is.null(rv$lf_master_cache)) {
      shinyjs::disable("pca_export_summarization")
    } else {
      shinyjs::enable("pca_export_summarization")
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

  # =========================================================================
  # Reset state when new CSV is loaded
  # =========================================================================
  observeEvent(rv$pd_protein_headers, {
    req(rv$pd_protein_headers)
    pca_rv$pca_result  <- NULL
    pca_rv$pca_scores  <- NULL
    pca_rv$pca_mat     <- NULL
    pca_rv$cv_groups   <- NULL
    pca_rv$pending     <- NULL
    pca_rv$ebn_refs    <- NULL
    logger("PCA: Shared CSV data updated, state reset")
  })

  # =========================================================================
  # CV Group Assignment (all modes)
  # =========================================================================
  observeEvent(input$pca_cv_assign_groups, {
    req(pca_rv$pca_scores)
    scores_df <- pca_rv$pca_scores

    # If groups already assigned via MSstats pipeline, pre-fill from those
    current_groups <- pca_rv$cv_groups
    sample_names <- scores_df$Sample

    col_inputs <- lapply(seq_along(sample_names), function(i) {
      sname <- sample_names[i]
      # Default: use Group column if available, else derive from sample name
      default_group <- if (!is.null(scores_df$Group) && !is.na(scores_df$Group[i])) {
        scores_df$Group[i]
      } else if (!is.null(current_groups)) {
        grp <- names(which(sapply(current_groups, function(g) sname %in% g)))
        if (length(grp) > 0) grp[1] else paste0("Group", ((i - 1) %% 2) + 1)
      } else {
        paste0("Group", ((i - 1) %% 2) + 1)
      }

      fluidRow(
        column(7, tags$p(class = "small mb-0 mt-2", tags$code(sname))),
        column(5, textInput(paste0("pca_cv_grp_", i), label = NULL,
                            value = default_group, width = "100%"))
      )
    })

    showModal(modalDialog(
      title = tags$span(icon("layer-group"), " Assign Samples to Groups"),
      tagList(
        helpText(class = "small",
          "Enter a group name for each sample. ",
          "CV will be calculated within each group."),
        hr(),
        tagList(col_inputs)
      ),
      size = "m", easyClose = TRUE,
      footer = tagList(
        modalButton("Cancel"),
        actionButton("pca_cv_grp_confirm", "Confirm Groups", class = "btn-success")
      )
    ))
  })

  observeEvent(input$pca_cv_grp_confirm, {
    req(pca_rv$pca_scores)
    sample_names <- pca_rv$pca_scores$Sample

    group_map <- list()
    for (i in seq_along(sample_names)) {
      grp_name <- trimws(input[[paste0("pca_cv_grp_", i)]])
      if (nchar(grp_name) == 0) grp_name <- paste0("Group", i)
      if (is.null(group_map[[grp_name]])) group_map[[grp_name]] <- c()
      group_map[[grp_name]] <- c(group_map[[grp_name]], sample_names[i])
    }

    pca_rv$cv_groups <- group_map
    logger(paste0("PCA CV: Assigned ", length(group_map), " groups: ",
                  paste(names(group_map), collapse = ", ")))
    removeModal()
  })

  # CV group assignment label
  output$pca_cv_group_label <- renderUI({
    grps <- pca_rv$cv_groups
    if (is.null(grps) || length(grps) == 0) {
      tags$p(class = "text-muted small", "No groups assigned yet.")
    } else {
      tagList(
        lapply(names(grps), function(g) {
          tags$p(class = "small mb-1",
                 tags$span(class = "badge bg-secondary", g),
                 paste0(" (", length(grps[[g]]), " samples)"))
        })
      )
    }
  })

  # =========================================================================
  # RUN PCA - Dispatcher
  # =========================================================================
  # A PCA step's result into the page, and its step for the Script tab. The
  # uncorrected PCA is kept whenever batch or covariates were removed from the
  # main PCA, so the two can be compared ("Uncorrected PCA" tab).
  .pca_store <- function(r, st) {
    pca_rv$pca_result    <- r$pca_result
    pca_rv$pca_scores    <- r$pca_scores
    pca_rv$pca_mat       <- r$pca_mat
    pca_rv$cv_groups     <- r$cv_groups
    pca_rv$pca_result_de <- r$uncorrected$result
    pca_rv$pca_scores_de <- r$uncorrected$scores
    pca_rv$script <- if (!is.null(st$id)) list(key = st$key, id = st$id) else NULL
  }
  scriptServer("pca_script",
    log_fn    = reactive({ t <- pca_rv$script; if (is.null(t)) NULL else rv[[t$key]] }),
    target_fn = reactive(pca_rv$script$id),
    note_fn   = reactive(if (!is.null(pca_rv$pca_result) && is.null(pca_rv$script))
      "OSMSS has no record of the steps behind this PCA (data saved before OSMSS 4.0, or a summary made without a step record), so it cannot write its script. Upload and summarize the data again to get it." else NULL))
  .pca_extra_cols <- function(df) if (is.null(df)) character(0) else
    setdiff(names(df), c(grep("^PC[0-9]+$", names(df), value = TRUE), "Sample", "Group", "hover"))

  output$pca_color_by_ui <- renderUI({
    ex <- union(.pca_extra_cols(pca_rv$pca_scores), .pca_extra_cols(pca_rv$pca_scores_de))
    if (!length(ex)) return(NULL)
    selectInput("pca_color_by", "Colour points by:", choices = c("Condition" = "Group", setNames(ex, ex)),
                selected = isolate(input$pca_color_by) %||% "Group")
  })

  .pca_dispatch <- function() {
    pipeline <- isolate(rv$lf_pipeline)
    if (is.null(pipeline)) pipeline <- "global"
    pca_rv$pipeline <- pipeline

    # Reset previous results
    pca_rv$pca_result <- NULL
    pca_rv$pca_scores <- NULL
    pca_rv$pca_mat    <- NULL
    pca_rv$cv_groups  <- NULL
    pca_rv$pending    <- NULL
    pca_rv$script     <- NULL

    cache <- rv$lf_master_cache
    meta  <- rv$lf_master_cache_meta
    if (!is.null(cache) && !is.null(meta) &&
        identical(meta$pipeline, pipeline) &&
        (pipeline != "ip" || identical(meta$ip_sub, isolate(rv$lf_ip_sub)))) {
      logger(paste0("PCA [", pipeline, "]: Using cached summarization"))
      .run_pca_from_cache(cache)
    } else {
      showNotification(
        "No summarized data found. Please run the Upload Wizard to summarize your data before running PCA.",
        type = "warning", duration = 8
      )
      return(invisible(NULL))
    }
  }

  # =========================================================================
  # TMT PCA (unified route — called when rv$data_source == "tmt")
  # =========================================================================
  .run_pca_tmt <- function() {
    is_limma_route <- isTRUE(rv$tmt_analysis_route %in% c("limma_protein", "limma_qf"))
    if (is_limma_route && is.null(rv$tmt_limma_cache)) {
      showNotification("Please run TMT Summarize Data first (Upload Data tab).",
                       type = "warning")
      return()
    }
    if (!is_limma_route && is.null(rv$tmt_master_cache)) {
      showNotification("Please run TMT Summarize Data first (Upload Data tab).",
                       type = "warning")
      return()
    }

    # ── Limma-route PCA (protein_matrix directly from cache) ──────────────
    if (is_limma_route) {
      lc  <- rv$tmt_limma_cache
      ann <- lc$annotation_map
      conditions <- lc$conditions
      if (is.null(conditions) || length(conditions) < 2) {
        showNotification("Need at least 2 conditions.", type = "warning"); return()
      }
      shinyjs::disable("pca_run_btn")
      on.exit(shinyjs::enable("pca_run_btn"), add = TRUE)
      withProgress(message = "Running TMT PCA (Limma)...", value = 0.3, {
        # OSMSS 4.0 (A8): one logged step (pca_compute_tmt, global.R)
        st <- osmss_page_step(rv, "tmt", "pca", "pca_compute_tmt", args = list(cache = lc),
                              logger = function(m) logger(paste0("PCA [TMT limma]: ", m)))
        r <- st$result
        if (!is.null(r$error)) { showNotification(r$error, type = if (grepl("conditions", r$error)) "warning" else "error"); return() }
        if (r$batch_removed)
          logger(paste0("PCA [TMT limma]: plex batch correction applied (", r$n_plexes, " plexes)."))
        .pca_store(r, st)
        rv$provenance$pca <- list(
          source          = "tmt",
          pipeline        = "tmt",
          pipeline_label  = "TMT quantitative proteomics pipeline",
          route           = rv$tmt_analysis_route,
          n_samples       = as.numeric(r$n_samples),
          n_proteins      = as.numeric(r$n_proteins),
          centering       = TRUE,
          scaling         = FALSE,
          batch_corrected = r$batch_removed,
          covariates_removed = r$covariates_removed,
          pc1_var         = as.numeric(r$var_explained[1]),
          pc2_var         = as.numeric(r$var_explained[min(2, length(r$var_explained))]),
          condition_names = as.character(unique(r$pca_scores$Group)),
          software_used   = "prcomp (base R)"
        )
        incProgress(0.7)
        logger(paste0("PCA [TMT limma]: Done. ", r$n_samples, " samples, ", r$n_proteins, " proteins."))
      })
      return()
    }

    conditions <- rv$tmt_conditions
    if (is.null(conditions) || length(conditions) < 2) {
      showNotification("Need at least 2 conditions.", type = "warning")
      return()
    }

    logger("PCA [TMT]: Starting pipeline (scale.=FALSE, using cached summarization)")

    shinyjs::disable("pca_run_btn")
    on.exit(shinyjs::enable("pca_run_btn"), add = TRUE)

    processed <- rv$tmt_master_cache

    withProgress(message = "Running TMT PCA...", value = 0, {
      incProgress(0.50, detail = "Building protein \u00d7 sample matrix...")
      pld <- processed$ProteinLevelData
      if (is.null(pld) || nrow(pld) == 0) {
        showNotification("No protein data in TMT cache.", type = "error"); return()
      }
      pld <- pld[!is.na(pld$Abundance), ]
      pld$Protein      <- as.character(pld$Protein)
      pld$Condition    <- as.character(pld$Condition)
      pld$BioReplicate <- as.character(pld$BioReplicate)
      pld <- pld[pld$Condition != "Norm", ]
      if (nrow(pld) == 0) { showNotification("No data after removing Norm.", type = "error"); return() }

      wide <- reshape(
        pld[, c("Protein", "Abundance", "BioReplicate")],
        idvar = "BioReplicate", timevar = "Protein", direction = "wide"
      )
      colnames(wide) <- sub("^Abundance\\.", "", colnames(wide))
      rownames(wide) <- wide$BioReplicate
      wide$BioReplicate <- NULL

      bio_cond_map <- unique(pld[, c("BioReplicate", "Condition")])
      rownames(bio_cond_map) <- bio_cond_map$BioReplicate
      sample_groups <- bio_cond_map[rownames(wide), "Condition"]

      mat <- as.matrix(wide)
      valid_cols <- colSums(is.na(mat)) == 0
      mat <- mat[, valid_cols, drop = FALSE]

      if (ncol(mat) < 2 || nrow(mat) < 3) {
        showNotification("Too few valid proteins/samples.", type = "error"); return()
      }

      # Batch correction (unbridged multi-plex)
      design_opt_pca <- rv$tmt_master_cache_design
      ann_pca        <- rv$tmt_master_cache_ann
      use_ref_norm_pca <- identical(as.integer(design_opt_pca), 2L)
      did_batch_pca <- FALSE
      if (!use_ref_norm_pca && !is.null(ann_pca)) {
        bio_ann_pca  <- ann_pca[!ann_pca$Condition %in% "Norm", , drop = FALSE]
        n_plexes_pca <- length(unique(bio_ann_pca$Run))
        if (n_plexes_pca > 1) {
          bio_run_map  <- unique(pld[, c("BioReplicate", "Run"), drop = FALSE])
          sample_runs  <- bio_run_map$Run[match(rownames(mat), bio_run_map$BioReplicate)]
          if (!any(is.na(sample_runs)) && length(unique(sample_runs)) > 1 &&
              !tmt_plex_correctable(sample_runs)) {
            logger(paste0("PCA [TMT]: plex batch correction skipped  -  at least one ",
                          "plex holds a single non-reference channel (correction would ",
                          "set each such sample to its condition mean)."))
          } else if (!any(is.na(sample_runs)) && length(unique(sample_runs)) > 1) {
            mat_t <- t(mat)
            mat_t <- limma::removeBatchEffect(
              mat_t,
              batch  = factor(sample_runs),
              design = model.matrix(~ factor(sample_groups))
            )
            mat <- t(mat_t)
            did_batch_pca <- TRUE
          }
        }
      }

      incProgress(0.70, detail = "Computing PCA...")
      pca_out   <- prcomp(mat, center = TRUE, scale. = FALSE)
      scores_df <- as.data.frame(pca_out$x)
      scores_df$Sample <- rownames(scores_df)
      scores_df$Group  <- sample_groups

      pca_rv$pca_result <- pca_out
      pca_rv$pca_scores <- scores_df
      pca_rv$script     <- NULL   # older TMT route: no step record
      pca_rv$pca_mat    <- mat
      pca_rv$cv_groups  <- split(rownames(mat), sample_groups)

      .pca_var <- summary(pca_out)$importance[2, ] * 100
      rv$provenance$pca <- list(
        source           = "tmt",
        pipeline         = "tmt",
        pipeline_label   = "TMT quantitative proteomics pipeline",
        n_samples        = as.numeric(nrow(mat)),
        n_proteins       = as.numeric(ncol(mat)),
        design_option    = as.numeric(design_opt_pca),
        global_norm      = TRUE,
        reference_norm   = use_ref_norm_pca,
        mb_impute        = FALSE,
        batch_corrected  = did_batch_pca,
        centering        = TRUE,
        scaling          = FALSE,
        pc1_var          = as.numeric(.pca_var[1]),
        pc2_var          = as.numeric(.pca_var[2]),
        condition_names  = as.character(unique(scores_df$Group)),
        software_used    = "prcomp (base R)"
      )
      incProgress(1, detail = "Done!")
      logger(paste0("PCA [TMT]: Done! ", nrow(scores_df), " samples, ",
                    ncol(mat), " proteins"))
    })
  }

  # =========================================================================
  # DIA PCA (unified route — called when rv$data_source == "dia")
  # =========================================================================
  .run_pca_dia <- function() {
    if (is.null(rv$dia_master_cache)) {
      showNotification("Please complete the DIA Upload Wizard first.",
                       type = "warning")
      return()
    }

    shinyjs::disable("pca_run_btn")
    on.exit(shinyjs::enable("pca_run_btn"), add = TRUE)

    grps <- rv$dia_cond_groups
    withProgress(message = "Running DIA PCA...", value = 0.2, {
      # OSMSS 4.0 (A8): one logged step (pca_compute_dia, global.R)
      st <- osmss_page_step(rv, "dia", "pca", "pca_compute_dia",
        args = list(cache = rv$dia_master_cache, cond_groups = grps,
                    batch_groups = if (isTRUE(rv$dia_batch_corrected)) rv$dia_batch_groups else NULL),
        logger = function(m) logger(paste0("[PCA DIA] ", m)))
      r <- st$result
      .pca_store(r, st)
      rv$provenance$pca <- list(
        source          = "dia",
        pipeline        = "dia",
        pipeline_label  = "DIA proteomics pipeline",
        n_proteins      = r$n_proteins,
        n_samples       = r$n_samples,
        batch_corrected = r$batch_removed,
        covariates_removed = r$covariates_removed,
        centering       = TRUE,
        scaling         = FALSE,
        pc1_var         = round(r$var_explained[1], 1),
        pc2_var         = round(r$var_explained[min(2, length(r$var_explained))], 1),
        condition_names = names(grps),
        software_used   = "prcomp (base R)"
      )
      incProgress(0.8)
    })
    logger(paste0("[PCA DIA] Completed: ", r$n_proteins, " proteins, ",
                  r$n_input_samples, " samples."))
  }

  # =========================================================================
  # RUN PCA button handler — source router + LF DDA path
  # =========================================================================
  observeEvent(input$pca_run_btn, {
    # Route to TMT or DIA path if appropriate data source is active
    src <- rv$data_source
    if (identical(src, "tmt")) {
      .run_pca_tmt()
      return()
    } else if (identical(src, "dia")) {
      .run_pca_dia()
      return()
    }

    # LF DDA path (unchanged)
    if (is.null(rv$lf_master_cache) && is.null(rv$pd_raw_lines)) {
      showNotification("Please run the Upload Wizard first to summarize data.", type = "warning")
      return()
    }

    shinyjs::disable("pca_run_btn")
    on.exit(shinyjs::enable("pca_run_btn"), add = TRUE)

    pipeline <- isolate(rv$lf_pipeline)
    if (is.null(pipeline)) pipeline <- "global"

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
            "running PCA. This may take a few minutes."
          ),
          tags$p(class = "text-muted small mb-0",
            "Pipeline: ", tags$b(pipeline),
            if (identical(pipeline, "ip")) paste0(" (", isolate(rv$lf_ip_sub), ")") else "")
        ),
        size = "m", easyClose = FALSE,
        footer = tagList(
          modalButton("Cancel"),
          actionButton("pca_confirm_resummarize", "Continue",
                       class = "btn-primary", icon = icon("play"))
        )
      ))
      return()
    }

    .pca_dispatch()
  })

  observeEvent(input$pca_confirm_resummarize, {
    removeModal()
    rv$lf_cache_stale <- FALSE
    .pca_dispatch()
  })

  # =========================================================================
  #  PIPELINE CACHE: Run PCA from pre-built lf_master_cache
  # =========================================================================
  .run_pca_from_cache <- function(cache) {
    # Single-trunk architecture: always use cache$processed.
    # When batch correction is active, apply protein-level removeBatchEffect
    # for PCA visualization only. DE results are unaffected.
    processed_vis <- cache$processed
    acc_to_gene   <- cache$acc_to_gene
    pld           <- processed_vis$ProteinLevelData
    grps          <- rv$lf_cond_groups

    withProgress(message = "PCA \u2014 From Cache...", value = 0, {
      incProgress(0.2, detail = "Running PCA...")
      # IP/AP-MS: presence/absence IS the result, so complete cases instead of
      # filling gaps. Gated on the experiment type (rv$lf_pipeline); the original
      # SAINT test is OR-ed in so that route cannot regress.
      .is_ip_route_pca <- identical(isolate(rv$lf_pipeline) %||% "", "ip") ||
        identical(cache$pipeline_label, "IP (SAINTexpress)")
      bg <- rv$lf_batch_groups
      .bg_on <- isTRUE(rv$lf_batch_corrected) && !is.null(bg) && length(bg) >= 2
      if (.bg_on) {
        if (notify_missing_pkgs("limma", "PCA batch correction")) return()
        require_pkg("limma")
      }
      # OSMSS 4.0 (A8): one logged step (pca_compute_lf, global.R)
      st <- osmss_page_step(rv, "lf_dda", "pca", "pca_compute_lf",
        args = list(cache = cache, batch_groups = if (.bg_on) bg else NULL, ip_route = .is_ip_route_pca),
        logger = function(m) logger(paste0("PCA [Cache]: ", m)))
      r <- st$result
      if (!is.null(r$error)) { showNotification(r$error, type = "error"); return() }
      .pca_store(r, st)
      pca_rv$pipeline   <- isolate(rv$lf_pipeline)
      .n_prots_complete_case  <- r$n_prots_complete_case
      .n_prots_raw            <- r$n_prots_input
      .n_prebatch_imputed_pca <- r$n_imputed
      batch_applied <- r$batch_removed
      pca_var       <- r$var_explained
      scores_df     <- r$pca_scores
      mat_t         <- r$pca_mat

      # Provenance
      pipeline <- isolate(rv$lf_pipeline); ip_sub <- isolate(rv$lf_ip_sub)
      # SAINT cache uses raw log2 intensities — no panel normalisation or LOD
      # imputation was applied.  Flag this so the methods-text branch fires
      # even before a SAINT DE result is available.
      .is_saint_pca <- identical(cache$pipeline_label, "IP (SAINTexpress)")
      # ProDA cache carries normalization_method; MSstats cache does not.
      .is_proda_pca <- !.is_saint_pca && !is.null(cache$normalization_method)
      rv$provenance$pca <- list(
        pipeline         = pipeline, ip_sub = ip_sub,
        skip_impute      = isTRUE(isolate(rv$lf_skip_impute)),
        pipeline_label   = cache$pipeline_label %||% pipeline,
        is_saint_pca     = .is_saint_pca,
        is_proda_pca     = .is_proda_pca,
        ip_complete_case = isTRUE(.is_ip_route_pca),
        n_prots_complete_case = .n_prots_complete_case,
        n_samples        = as.numeric(nrow(mat_t)),
        n_proteins       = as.numeric(ncol(mat_t)),
        n_prots_input        = as.numeric(.n_prots_raw),
        n_prots_after_filter = as.numeric(r$n_prots_after_filter),
        prebatch_imputation_method = "column_median",
        prebatch_n_imputed         = .n_prebatch_imputed_pca,
        # Engine before pipeline label: a global (non-IP) run analysed with the
        # ProDA engine is the default non-IP path, and testing pipeline first
        # reported "equalizeMedians" from the label regardless of what the
        # cache said -- including when normalization threw and the cache says
        # *_FAILED_not_applied, which the switch default correctly maps to
        # "none". The SAINT test stays first.
        normalization    = if (.is_saint_pca) "none"
                           else if (.is_proda_pca) switch(cache$normalization_method,
                             global_median              = "equalizeMedians",
                             invariant_median                 = "invariantMedian",
                             invariant_low_confidence         = "invariantMedian",
                             invariant_fallback_global_median = "equalizeMedians",
                             "none"
                           )
                           else if (pipeline == "global") "equalizeMedians"
                           else "FALSE",
        summary_method   = if (.is_proda_pca) NA_character_ else "TMP",
        mb_impute        = (pipeline == "global"),
        lod_imputation   = if (.is_saint_pca || .is_proda_pca) FALSE else (pipeline == "ip"),
        ebn_ref_proteins = cache$ebn_ref_vector %||% character(0),
        igg_conditions   = rv$lf_igg_conditions %||% character(0),
        batch_corrected  = batch_applied,
        covariates_removed = r$covariates_removed,
        centering        = TRUE, scaling = FALSE,
        pc1_var          = round(pca_var[1], 1),
        pc2_var          = round(pca_var[2], 1),
        condition_names  = names(grps),
        software_used    = "prcomp (base R)",
        from_cache       = TRUE
      )

      incProgress(1, detail = "Complete!")
      logger(paste0("PCA [Cache]: Complete. ", nrow(scores_df), " samples, ",
                    ncol(mat_t), " proteins."))
    })
  }

  # =========================================================================
  # PCA Scatter Plot (PC1 vs PC2) - group coloring
  # =========================================================================
  output$pca_scatter <- renderPlotly({
    req(pca_rv$pca_result, pca_rv$pca_scores)

    pca_out   <- pca_rv$pca_result
    scores_df <- pca_rv$pca_scores

    var_explained <- summary(pca_out)$importance[2, ] * 100
    pc1_var <- round(var_explained[1], 1)
    pc2_var <- round(var_explained[2], 1)

    .col <- input$pca_color_by %||% "Group"
    if (!.col %in% names(scores_df)) .col <- "Group"
    p <- osmss_pca_scatter(scores_df, show_labels = isTRUE(input$pca_show_labels),
                           color_by = .col, symbol_by = if (.col != "Group") "Group" else NULL)

    pipeline <- pca_rv$pipeline
    # DIA and TMT runs do not set pca_rv$pipeline (it keeps the label-free default)
    if (isTRUE(isolate(rv$data_source) %in% c("dia", "tmt"))) pipeline <- isolate(rv$data_source)
    pipeline_title <- switch(pipeline,
      "dia"       = "DIA proteins",
      "tmt"       = "TMT proteins",
      "global"    = "Global (eqMedians + AFT)",
      "ip"        = if (identical(isolate(rv$lf_ip_sub), "invariant")) "Invariant-protein median (ProDA)" else "IP (SAINTexpress input, no normalization)",
      "PCA"
    )

    p %>% layout(
      title = list(text = paste0("PCA \u2014 ", pipeline_title),
                   font = list(size = 16)),
      xaxis = list(title = paste0("PC1 (", pc1_var, "% variance)"),
                   zeroline = TRUE, zerolinecolor = "#ccc"),
      yaxis = list(title = paste0("PC2 (", pc2_var, "% variance)"),
                   zeroline = TRUE, zerolinecolor = "#ccc"),
      hovermode = "closest"
    )
  })

  # =========================================================================
  # PCA Plot 2: Uncorrected (raw TMP output for batch comparison)
  # When batch correction is active, the main PCA shows protein-level
  # removeBatchEffect. This second tab shows the raw TMP output so users
  # can compare before/after correction.
  # =========================================================================
  output$pca_scatter_de <- renderPlotly({
    req(pca_rv$pca_result_de, pca_rv$pca_scores_de)

    pca_out   <- pca_rv$pca_result_de
    scores_df <- pca_rv$pca_scores_de

    var_explained <- summary(pca_out)$importance[2, ] * 100
    pc1_var <- round(var_explained[1], 1)
    pc2_var <- round(var_explained[2], 1)

    # Before batch correction: colour = batch, shape = condition, so a batch
    # effect shows as points clustering by colour rather than by shape.
    # Default colour: batch, else the first covariate; the person can choose another
    .ex  <- .pca_extra_cols(scores_df)
    .col <- input$pca_color_by %||% "Group"
    if (.col == "Group" || !.col %in% names(scores_df)) .col <- if (length(.ex)) .ex[1] else "Group"
    p <- osmss_pca_scatter(scores_df, show_labels = isTRUE(input$pca_show_labels),
                           color_by = .col, symbol_by = if (.col != "Group") "Group" else NULL)
    .what <- paste(c(if ("Batch" %in% names(scores_df)) "batch", if (length(setdiff(.ex, "Batch"))) "covariate"),
                   collapse = " and ")

    p %>% layout(
      title = list(
        text = paste0("PCA \u2014 before ", .what, " correction",
                      if (.col != "Group") paste0("<br><sub>colour = ", if (.col == "Batch") "batch" else .col,
                                                  ", shape = condition</sub>") else ""),
        font = list(size = 16)),
      xaxis = list(title = paste0("PC1 (", pc1_var, "% variance)"),
                   zeroline = TRUE, zerolinecolor = "#ccc"),
      yaxis = list(title = paste0("PC2 (", pc2_var, "% variance)"),
                   zeroline = TRUE, zerolinecolor = "#ccc"),
      hovermode = "closest"
    )
  })

  # =========================================================================
  # Scree Plot
  # =========================================================================
  output$pca_scree <- renderPlotly({
    req(pca_rv$pca_result)

    pca_out <- pca_rv$pca_result
    var_explained <- summary(pca_out)$importance[2, ] * 100
    cum_var       <- summary(pca_out)$importance[3, ] * 100
    n_pcs <- length(var_explained)

    scree_df <- data.frame(
      PC         = factor(paste0("PC", seq_len(n_pcs)),
                          levels = paste0("PC", seq_len(n_pcs))),
      Variance   = var_explained,
      Cumulative = cum_var
    )

    plot_ly(scree_df) %>%
      add_bars(x = ~PC, y = ~Variance, name = "Individual",
               marker = list(color = "#3498db", opacity = 0.8)) %>%
      add_trace(x = ~PC, y = ~Cumulative, name = "Cumulative",
                type = "scatter", mode = "lines+markers",
                line = list(color = "#e74c3c", width = 2),
                marker = list(color = "#e74c3c", size = 8)) %>%
      layout(
        title = list(text = "Scree Plot \u2014 Variance Explained",
                     font = list(size = 16)),
        xaxis = list(title = "Principal Component"),
        yaxis = list(title = "% Variance Explained", range = c(0, 105)),
        legend = list(orientation = "h", y = -0.2),
        barmode = "overlay"
      )
  })

  # =========================================================================
  # CV Analysis Plot (density of CV per group)
  # =========================================================================
  output$pca_cv_plot <- renderPlotly({
    req(pca_rv$cv_groups, pca_rv$pca_mat)

    groups <- pca_rv$cv_groups
    mat    <- pca_rv$pca_mat   # rows = samples, cols = proteins

    if (length(groups) == 0) return(plotly_empty())

    # Calculate CV for each protein within each group
    cv_data <- list()
    for (grp_name in names(groups)) {
      grp_samples <- groups[[grp_name]]
      grp_idx     <- which(rownames(mat) %in% grp_samples |
                           pca_rv$pca_scores$Sample %in% grp_samples)
      if (length(grp_idx) < 2) next

      grp_mat <- mat[grp_idx, , drop = FALSE]

      # Convert from log2 to linear for CV calculation
      grp_linear <- 2^grp_mat

      col_means <- colMeans(grp_linear, na.rm = TRUE)
      col_sds   <- apply(grp_linear, 2, sd, na.rm = TRUE)
      cv_vals   <- (col_sds / col_means) * 100

      cv_vals <- cv_vals[is.finite(cv_vals) & !is.na(cv_vals)]

      if (length(cv_vals) > 0) {
        cv_data[[grp_name]] <- data.frame(
          CV    = cv_vals,
          Group = grp_name,
          stringsAsFactors = FALSE
        )
      }
    }

    if (length(cv_data) == 0) {
      return(plotly_empty() %>% layout(title = "No valid CV data"))
    }

    all_cv <- do.call(rbind, cv_data)

    group_colors <- c("#e74c3c", "#3498db", "#2ecc71", "#f39c12",
                      "#9b59b6", "#1abc9c", "#e67e22", "#34495e")

    p <- plot_ly()
    for (i in seq_along(names(groups))) {
      grp <- names(groups)[i]
      grp_cv <- all_cv[all_cv$Group == grp, ]
      if (nrow(grp_cv) == 0) next

      dens <- density(grp_cv$CV, from = 0,
                      to = max(all_cv$CV, na.rm = TRUE) * 1.1,
                      n = 256, na.rm = TRUE)

      col <- group_colors[((i - 1) %% length(group_colors)) + 1]

      p <- p %>% add_trace(
        x = dens$x, y = dens$y,
        type = "scatter", mode = "lines",
        name = paste0(grp, " (median=", round(median(grp_cv$CV), 1), "%)"),
        fill = "tozeroy",
        fillcolor = paste0(col, "33"),
        line = list(color = col, width = 2)
      )

      med_cv <- median(grp_cv$CV)
      med_y  <- approx(dens$x, dens$y, xout = med_cv)$y
      p <- p %>% add_segments(
        x = med_cv, xend = med_cv, y = 0, yend = med_y,
        line = list(color = col, width = 2, dash = "dash"),
        showlegend = FALSE, hoverinfo = "text",
        text = paste0(grp, " median: ", round(med_cv, 1), "%")
      )
    }

    p %>% layout(
      title = list(text = "Coefficient of Variation \u2014 Density by Group",
                   font = list(size = 16)),
      xaxis = list(title = "CV (%)", rangemode = "tozero"),
      yaxis = list(title = "Density"),
      legend = list(orientation = "h", y = -0.15),
      hovermode = "x unified"
    )
  })

  # =========================================================================
  # Status
  # =========================================================================
  output$pca_status <- renderPrint({
    if (is.null(pca_rv$pca_result)) {
      cat("Upload a CSV, configure the pipeline, and run PCA.\n")
    } else {
      pca_out <- pca_rv$pca_result
      var_ex  <- summary(pca_out)$importance[2, ] * 100
      pipeline <- pca_rv$pipeline
      # Check if DE was run via SAINT — override label if so
      de_prov <- tryCatch(isolate(rv$provenance$de), error = function(e) NULL)
      is_saint_de <- !is.null(de_prov) &&
        identical(de_prov$analysis_mode %||% de_prov$de_engine, "saint")
      pipeline_label <- if (is_saint_de) {
        bait <- de_prov$bait_protein %||% "unknown"
        paste0("IP (SAINTexpress) — Bait: ", bait)
      } else {
        switch(pipeline,
          "global"    = "Global (eqMedians + AFT)",
          "ip"        = if (identical(isolate(rv$lf_ip_sub), "invariant")) "Invariant-protein median (ProDA)" else "IP (SAINTexpress input, no normalization)",
          "PCA"
        )
      }
      cat(paste0("Pipeline: ", pipeline_label, "\n"))
      cat(paste0("Samples: ", nrow(pca_rv$pca_scores), "\n"))
      cat(paste0("Proteins: ", ncol(pca_rv$pca_mat), "\n"))
      cat(paste0("PC1: ", round(var_ex[1], 1), "% | PC2: ",
                 round(var_ex[2], 1), "%\n"))
      cat(paste0("Total PCs: ", length(var_ex), "\n"))

      # Show groups
      scores_df <- pca_rv$pca_scores
      if (!is.null(scores_df$Group)) {
        grp_tbl <- table(scores_df$Group)
        cat("\nSample groups:\n")
        for (g in names(grp_tbl)) {
          cat(paste0("  ", g, ": ", grp_tbl[g], " sample(s)\n"))
        }
      }

      # Show invariant reference proteins
      ebn_refs <- pca_rv$ebn_refs
      if (!is.null(ebn_refs) && length(ebn_refs) > 0) {
        cat(paste0("\nInvariant Reference Proteins (", length(ebn_refs), "):\n"))
        for (ref in ebn_refs) {
          cat(paste0("  ", ref, "\n"))
        }
      }
    }
  })
}
