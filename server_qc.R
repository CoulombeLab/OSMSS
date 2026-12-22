# server_qc.R ==================================================================
# Explore Data > Quality Control. Plots of the loaded summaries (label-free DDA,
# DIA or TMT proteins; phospho sites and the global proteome uploaded with them):
# intensities before and after normalization, each sample
# against the typical sample, missing values, sample correlation and
# within-condition variability with the weight limma arrayWeights would give
# each condition (the 4.0 test is unweighted unless the advanced setting is on). Reads the cache of the active data source; changes nothing.
# Plot functions: qc_* in global.R.
# Called from server.R as: server_qc(input, output, session, rv, logger)
# ==============================================================================

server_qc <- function(input, output, session, rv, logger) {

  # Every summary that is loaded, as choices; the default follows the data
  # uploaded last (rv$data_source).
  qc_choices <- reactive({
    ch <- character(0)
    if (!is.null(rv$lf_master_cache))  ch["Proteins (label-free DDA)"] <- "lf_dda"
    if (!is.null(rv$dia_master_cache)) ch["Proteins (DIA)"]            <- "dia"
    if (!is.null(rv$tmt_limma_cache))  ch["Proteins (TMT)"]            <- "tmt"
    pc <- rv$dia_ptm_master_cache
    if (!is.null(pc) && is.matrix(pc$ptm_abs_matrix)) ch["PTM sites"]  <- "ptm_sites"
    if (!is.null(pc) && is.matrix(pc$global_matrix))
      ch["Global proteome of the PTM experiment"] <- "ptm_global"
    ch
  })
  qc_default <- reactive({
    ch  <- qc_choices(); src <- rv$data_source %||% ""
    if (src %in% c("dia_ptm", "tmt_ptm") && "ptm_sites" %in% ch) return("ptm_sites")
    if (src %in% ch) return(src)
    if (length(ch)) unname(ch[1]) else NULL
  })
  output$qc_source_ui <- renderUI({
    ch <- qc_choices()
    if (length(ch) < 2L) return(NULL)
    # keep the person's choice when the list is rebuilt
    cur <- isolate(input$qc_source)
    radioButtons("qc_source", "Data to check:", choices = ch,
                 selected = if (!is.null(cur) && cur %in% ch) cur else qc_default())
  })

  # OSMSS 4.0 (A8): the QC values are one logged step on the summary, so the
  # Script tab gives the R code behind them.
  qc_target <- reactiveVal(NULL)
  qc_res <- reactive({
    ch  <- qc_choices()
    src <- if (!is.null(input$qc_source) && input$qc_source %in% ch) input$qc_source else qc_default()
    if (is.null(src)) { qc_target(NULL); return(NULL) }
    cache <- switch(src,
                    dia        = rv$dia_master_cache,
                    tmt        = rv$tmt_limma_cache,
                    lf_dda     = rv$lf_master_cache,
                    ptm_sites  = , ptm_global = rv$dia_ptm_master_cache,
                    NULL)
    if (is.null(cache)) { qc_target(NULL); return(NULL) }
    route <- if (startsWith(src, "ptm")) "dia_ptm" else src
    st <- tryCatch(isolate(osmss_page_step(rv, route, paste0("qc: ", src), "qc_compute",
                                           args = list(cache = cache, source = src), logger = logger)),
                   error = function(e) { logger(paste0("QC: could not read the summary: ", conditionMessage(e))); NULL })
    r <- st$result
    if (is.null(r) || !is.null(r$error)) { qc_target(NULL); return(NULL) }
    qc_target(if (!is.null(st$id)) list(key = st$key, id = st$id) else NULL)
    r
  })
  qc_data <- reactive(qc_res()$qc)

  qc_var <- reactive({
    r <- qc_res(); req(r$qc)
    r$variability
  })

  scriptServer("qc_script",
    log_fn    = reactive({ t <- qc_target(); if (is.null(t)) NULL else rv[[t$key]] }),
    target_fn = reactive(qc_target()$id),
    note_fn   = reactive(if (is.null(qc_res())) "Summarize a dataset to see the script of its quality control."
                         else if (is.null(qc_target())) OSMSS_SCRIPT_NO_RECORD else NULL))

  .qc_req <- function() {
    qc <- qc_data()
    shiny::validate(shiny::need(!is.null(qc), paste0(
      "No data to check yet. Summarize a dataset first (Protein > Upload Data, or PTM > Upload Data).")))
    qc
  }

  output$qc_status <- renderUI({
    qc <- qc_data()
    if (is.null(qc)) return(tags$div(class = "alert alert-secondary small py-2",
      "No summarized data loaded yet."))
    src_lbl <- names(qc_choices())[match(qc$source, qc_choices())]
    chk <- qc_res()$normalization_check
    tags$div(class = "alert alert-info small py-2",
      tags$b(src_lbl), paste0(": ", nrow(qc$after), " ", qc$feature, ", ", ncol(qc$after), " samples, ",
                              length(qc$colors), " conditions."), tags$br(),
      paste0("Normalization: ", qc$norm_label, "."),
      if (!isTRUE(qc$has_before))
        tagList(tags$br(), tags$i("No copy of the data before normalization is available for this summary ",
                                  "(summaries made before OSMSS 4.0 do not keep one); summarize again to see it.")),
      if (!is.null(chk) && nzchar(chk$message %||% ""))
        tagList(tags$br(), "Before normalization: ", chk$message))
  })

  output$qc_dist_plot <- plotly::renderPlotly({
    qc <- .qc_req()
    qc_plot_distributions(qc)
  })
  output$qc_dist_note <- renderUI({
    qc <- qc_data(); req(qc)
    if (isTRUE(qc$normalized)) return(NULL)
    tags$p(class = "small text-muted fst-italic",
      if (isTRUE(qc$has_before)) "OSMSS did not change these values (no normalization applied, or none was needed), so only one box per sample is shown."
      else "Only the normalized values are available for this summary.")
  })

  output$qc_ref_plot <- plotly::renderPlotly({
    qc <- .qc_req()
    qc_plot_vs_reference(qc, input$qc_ref_view %||% "after")
  })

  output$qc_missing_plot <- plotly::renderPlotly({
    qc <- .qc_req()
    qc_plot_missing(qc)
  })
  output$qc_missing_int_plot <- plotly::renderPlotly({
    qc <- .qc_req()
    qc_plot_missing_by_intensity(qc)
  })

  output$qc_cor_plot <- plotly::renderPlotly({
    qc <- .qc_req()
    qc_plot_correlation(qc)
  })

  output$qc_var_plot <- plotly::renderPlotly({
    qc <- .qc_req()
    qc_plot_variability(qc, qc_var())
  })
  output$qc_var_note <- renderUI({
    qc <- qc_data(); req(qc); v <- qc_var()
    tagList(
      if (length(v$noisy))
        tags$div(class = "alert alert-warning small py-2 mb-2",
          tags$b(paste0("Condition", if (length(v$noisy) > 1L) "s " else " ",
                        paste(v$noisy, collapse = ", "), if (length(v$noisy) > 1L) " are" else " is",
                        " clearly noisier than the others")),
          paste0(" (weight below half that of the other conditions: about twice their variance or more). Check those samples first. ",
                 "If the extra noise is real, the upload wizard's Advanced settings offer “Sample weights in the test”, ",
                 "which lets a noisier condition count less in the shared variance. OSMSS's default test weights every sample equally.")),
      tags$p(class = "small text-muted fst-italic",
        if (!is.null(v$weights))
          "Weights: what limma arrayWeights (one weight per condition, bridge channels left out, on the features quantified in every sample) would give each condition. OSMSS's limma test is unweighted by default (standard limma) and uses such weights only when the Advanced setting “Sample weights in the test” is chosen in the upload wizard."
        else if (isTRUE(v$weights_requested))
          "No weights shown: they need at least 50 features quantified in every sample and two conditions with replicates."
        else
          "Label-free data are tested with proDA (or SAINTexpress / a background test for IP data), none of which weight conditions."))
  })
}
