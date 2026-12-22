# module_script.R ==============================================================
# OSMSS 4.0 (reviewer point A8): the Script tab. Writes the step log (global.R,
# "STEP LOG") out as R code that reruns an analysis outside OSMSS:
#   Part 1 - the source of every OSMSS function and constant the analysis uses
#            (found by following calls from the logged functions), copied from
#            the running code, with the packages they need;
#   Part 2 - the run: the input file location, then one call per logged step,
#            with the choices that were made, in the order they ran.
# The script stops at the analysis result (tables), not at plots.
# ==============================================================================

.SCRIPT_BASE_PKGS <- c("base", "stats", "utils", "methods", "graphics", "grDevices", "datasets")

# R code for a value: deparse without line noise.
.script_deparse <- function(x) {
  d <- deparse(x, width.cutoff = 70L,
               control = c("keepNA", "keepInteger", "niceNames", "showAttributes", "digits17"))
  paste(d, collapse = "\n")
}

# A step id as an R variable name ("de: Treated vs Control" -> de_Treated_vs_Control).
.script_var <- function(ids) {
  v <- gsub("^_+|_+$", "", gsub("[^A-Za-z0-9]+", "_", ids))
  v[!grepl("^[A-Za-z]", v)] <- paste0("step_", v[!grepl("^[A-Za-z]", v)])
  # never the name of a function (an R or OSMSS one), so the script reads clearly
  clash <- vapply(v, exists, logical(1), mode = "function")
  v[clash] <- paste0(v[clash], "_result")
  make.unique(v, sep = "_")
}

.script_ref <- function(var, path) {
  out <- var
  for (p in path) out <- paste0(out, if (make.names(p) == p) paste0("$", p) else paste0("[[", .script_deparse(p), "]]"))
  out
}

# OSMSS functions and constants that `names` use, directly or through each
# other, in the order found. Calls by name in a string (do.call("f"), get("f"))
# are followed when the string names an OSMSS function.
osmss_script_dependencies <- function(names, env = globalenv()) {
  is_osmss <- function(x) exists(x, envir = env, inherits = FALSE)
  found <- character(0); queue <- names; pkgs <- character(0)
  while (length(queue)) {
    nm <- queue[1]; queue <- queue[-1]
    if (nm %in% found || !is_osmss(nm)) next
    found <- c(found, nm)
    obj <- get(nm, envir = env, inherits = FALSE)
    if (!is.function(obj)) next
    g <- codetools::findGlobals(obj, merge = FALSE)
    used <- unique(c(g$functions, g$variables))
    txt  <- paste(deparse(obj), collapse = "\n")
    strs <- unique(regmatches(txt, gregexpr('"[A-Za-z.][A-Za-z0-9._]*"', txt))[[1]])
    strs <- gsub('"', "", strs)
    strs <- strs[vapply(strs, function(s) is_osmss(s) && is.function(get(s, envir = env)), logical(1))]
    own  <- c(used[vapply(used, is_osmss, logical(1))], strs)
    queue <- c(queue, setdiff(own, c(found, queue)))
    other <- setdiff(used, own)
    for (o in other) {
      w <- tryCatch(find(o), error = function(e) character(0))
      w <- sub("^package:", "", w[startsWith(w, "package:")])
      if (length(w) && !(w[1] %in% .SCRIPT_BASE_PKGS)) pkgs <- c(pkgs, w[1])
    }
  }
  # packages called as pkg::fn
  for (nm in found) {
    obj <- get(nm, envir = env, inherits = FALSE)
    txt <- if (is.function(obj)) paste(deparse(obj), collapse = "\n") else ""
    m   <- unique(sub("::$", "", regmatches(txt, gregexpr("[A-Za-z][A-Za-z0-9.]*::", txt))[[1]]))
    pkgs <- c(pkgs, m[vapply(m, function(p) nzchar(system.file(package = p)), logical(1))])
  }
  # packages that do the work behind another one (installed ones only)
  for (p in intersect(names(.SCRIPT_IMPLIED_PKGS), pkgs))
    pkgs <- c(pkgs, Filter(function(q) nzchar(system.file(package = q)), .SCRIPT_IMPLIED_PKGS[[p]]))
  list(objects = found, packages = setdiff(unique(pkgs), .SCRIPT_BASE_PKGS))
}
# clusterProfiler's GSEA runs in DOSE (and fgsea, when installed); newer msigdbr
# keeps its data in msigdbdf.
.SCRIPT_IMPLIED_PKGS <- list(clusterProfiler = c("DOSE", "fgsea"), msigdbr = "msigdbdf")

# Packages a script needs, with the version the analysis ran with (from the log;
# else the installed one) and where to get them.
.script_package_lines <- function(pkgs, recorded) {
  if (!length(pkgs)) return(character(0))
  pkgs <- sort(unique(pkgs))
  ver  <- vapply(pkgs, function(p) recorded[[p]] %||%
            tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_), "")
  bioc <- vapply(pkgs, function(p) !is.null(suppressWarnings(utils::packageDescription(p)$biocViews)), logical(1))
  c("# Packages this analysis used, with their versions (install missing ones with",
    "# install.packages(\"name\"), or BiocManager::install(\"name\") for Bioconductor ones):",
    paste0("#   ", pkgs, " ", ver, ifelse(bioc, " (Bioconductor)", " (CRAN)")),
    paste0(".osmss_packages <- ", .script_deparse(stats::setNames(unname(ver), pkgs))),
    "for (.p in names(.osmss_packages)) {",
    "  if (!requireNamespace(.p, quietly = TRUE)) stop(\"Please install the R package \", .p, \" first.\")",
    "  if (!is.na(.osmss_packages[[.p]]) && as.character(utils::packageVersion(.p)) != .osmss_packages[[.p]])",
    "    message(\"Note: \", .p, \" \", utils::packageVersion(.p), \" is installed; OSMSS used \", .osmss_packages[[.p]],",
    "            \". Results can differ slightly between versions.\")",
    "}")
}

.script_object_source <- function(nm, env = globalenv()) {
  obj <- get(nm, envir = env, inherits = FALSE)
  if (is.function(obj)) {
    sr <- attr(obj, "srcref")
    body <- if (!is.null(sr)) paste(as.character(sr), collapse = "\n") else paste(deparse(obj), collapse = "\n")
    lhs  <- if (make.names(nm) == nm) nm else paste0("`", nm, "`")
    return(paste0(lhs, " <- ", body))
  }
  if (utils::object.size(obj) > 2e5)
    return(paste0("# ", nm, ": a data object of ", format(utils::object.size(obj), units = "auto"),
                  " used by OSMSS; load it from OSMSS's global.R"))
  paste0(nm, " <- ", .script_deparse(obj))
}

# Lines added after the run when the analysis continues outside R (by the
# function of the last step): function(result variable, step) -> text lines.
.SCRIPT_AFTER <- list(
  ks_score = function(v, s) c("#",
    "# ks_reference() reads the PhosR kinase motifs and substrates (the PhosR package must be installed); the",
    "# first time, it saves them as 6 .rds files in data/KSEA under the current working folder."),
  ks_full_activity = function(v, s) c("#",
    "# ks_reference() reads the PhosR kinase motifs and substrates (the PhosR package must be installed); the",
    "# first time, it saves them as 6 .rds files in data/KSEA under the current working folder."),
  protein_coverage_compute = function(v, s) c("#",
    "# The protein length and domains come from UniProt when the script runs (internet needed). A rerun can",
    "# differ from OSMSS if UniProt has changed the entry since; without UniProt the length is the last",
    "# covered residue and no domains are listed."),
  saint_prepare_input = function(v, s) c(
    "#",
    "# OSMSS then scores these with SAINTexpress 3.6.3 (the SAINTexpress-int program, installed separately:",
    "# https://sourceforge.net/projects/saint-apms/files/). To do the same, write the three input files",
    "# (saint_write_input is in Part 1) and run SAINTexpress in that folder:",
    paste0("#   saint_write_input(", v, ", \"saint_input\")   # writes bait.dat, prey.dat, interaction.dat"),
    paste0("#   SAINTexpress-int -L ", length(s$args$ctrl_cols), " interaction.dat prey.dat bait.dat   # gives list.txt"),
    "# OSMSS reads list.txt and adds fold changes and confidence tiers (compute_saint_de in global.R).")
)
# Functions a script needs besides its steps' own (used in the lines above).
.SCRIPT_EXTRA_FNS <- list(saint_prepare_input = "saint_write_input")

# What a page's Script tab says when the result shown has no step record.
OSMSS_SCRIPT_NO_RECORD <- paste0("OSMSS has no step record for this result, so it cannot write its script. ",
  "This happens for an experiment saved before OSMSS 4.0, when the uploaded file could not be read again at ",
  "Summarize, or when the data were summarized again after this result was made. Upload and summarize the ",
  "data again, or run the analysis again, to get it.")
# The same, for pages that start from their own upload (N=1, Kinase-Site, Cross-Experiment).
OSMSS_SCRIPT_NO_RECORD_UPLOAD <- paste0("OSMSS has no step record for this result, so it cannot write its script. ",
  "This happens when the uploaded file could not be read again as a recorded step, or when another file was ",
  "uploaded since on a page that shares this record (Rank Fold Change and Trends Analysis share one). Upload ",
  "the file again and run the analysis again to get it.")

# The script behind step `target` of `log`. Returns list(functions, run) as
# text, or list(error = "...") when the log cannot give a complete script.
osmss_script <- function(log, target, env = globalenv()) {
  if (is.null(log) || !length(log$steps))
    return(list(error = paste0("OSMSS has no record of the steps behind this analysis, so it cannot write ",
      "its script. This happens for an experiment saved before OSMSS 4.0, or when the uploaded file could ",
      "not be read again at Summarize (for example after a page reload). Upload the data again and ",
      "summarize to get the script.")))
  ids <- vapply(log$steps, `[[`, "", "id")
  if (!(target %in% ids)) return(list(error = paste0("The data were summarized again (or the analysis was ",
    "run again) after this result was made, so the step record no longer holds it. Run the analysis again ",
    "to see its script.")))
  steps <- osmss_log_chain(log, target)
  sids  <- vapply(steps, `[[`, "", "id")
  srcs  <- unlist(lapply(steps, function(s) vapply(s$from, function(r) r$step, "")))
  if (length(setdiff(srcs, sids)) || !any(vapply(steps, function(s)
        any(vapply(s$args, inherits, logical(1), "osmss_input")), logical(1))))
    return(list(error = paste0("Part of this analysis was reopened from a saved experiment made before ",
      "OSMSS 4.0, which has no record of how its summary was made: upload the data again to get the full script.")))
  vars <- stats::setNames(.script_var(sids), sids)
  fns  <- unique(vapply(steps, `[[`, "", "fn"))
  fns  <- unique(c(fns, .SCRIPT_EXTRA_FNS[[steps[[length(steps)]]$fn]]))
  dep  <- osmss_script_dependencies(fns, env)
  objs <- dep$objects
  # Constants first (functions may refer to them when called, not when defined)
  is_fun <- vapply(objs, function(o) is.function(get(o, envir = env, inherits = FALSE)), logical(1))
  objs <- c(objs[!is_fun], sort(objs[is_fun]))
  pk <- as.list(log$session$packages %||% character(0))

  functions <- paste(c(
    paste0("# ==== Part 1 of 2: the OSMSS functions this analysis uses ====================="),
    paste0("# Copied unchanged from OSMSS ", log$osmss_version %||% OSMSS_VERSION, " (", OSMSS_URL, ", file global.R),"),
    "# GPL-3.0-or-later. Run this part first: it loads the packages and defines the functions.",
    paste0("# The analysis ran with R ", log$session$R %||% "?", "."),
    .script_package_lines(dep$packages, pk),
    if (length(dep$packages)) c(
      "suppressPackageStartupMessages({",
      paste0("  library(", sort(dep$packages), ")"),
      "})"),
    "",
    unlist(lapply(objs, function(o) c(.script_object_source(o, env), ""))),
    "# ==== End of part 1 ============================================================"
  ), collapse = "\n")

  run <- character(0)
  run <- c(run,
    "# ==== Part 2 of 2: the analysis as it ran in OSMSS ============================",
    paste0("# Recorded by OSMSS ", log$osmss_version %||% OSMSS_VERSION, " on ", log$created %||% "?",
           ". Every call below is a step OSMSS ran, with the choices made in the app."),
    "# Steps that use random numbers set a fixed seed themselves, so a rerun gives the same numbers.",
    unlist(lapply(steps, function(s) if (length(s$link_mismatch)) paste0(
      "# CAUTION: at step '", s$id, "' the app's data (", paste(s$link_mismatch, collapse = ", "),
      ") differed from the recorded result of the earlier step, so this script may not give exactly the result shown."))),
    "",
    "# Where your input files are: replace each text in quotes with that file's location on this computer.",
    "# On Windows write the location with / (C:/Users/...), not \\, or use file.choose() to pick the file.")
  used_inputs <- unique(unlist(lapply(steps, function(s)
    lapply(Filter(function(a) inherits(a, "osmss_input"), s$args), function(a) a$input))))
  for (k in used_inputs) {
    fp <- log$files[[k]]
    run <- c(run,
      paste0(k, " <- \"INPUT FILE LOCATION\"   # ", fp$role, ", ",
             format(fp$bytes, big.mark = ","), " bytes, ", fp$n_columns, " columns"),
      paste0("if (!identical(unname(tools::md5sum(", k, ")), \"", fp$md5, "\"))"),
      paste0("  warning(\"", k, " is not the file that was analysed in OSMSS (its checksum differs).\")"))
  }
  for (i in seq_along(steps)) {
    s <- steps[[i]]
    args <- c(
      lapply(s$args, function(a) if (!inherits(a, "osmss_input")) .script_deparse(a)
                                 else if (length(a$input) == 1L) a$input
                                 else paste0("c(", paste(a$input, collapse = ", "), ")")),
      lapply(s$from, function(r) .script_ref(vars[[r$step]], r$path)))
    args <- args[c(intersect(names(formals(get(s$fn, envir = env))), names(args)),
                   setdiff(names(args), names(formals(get(s$fn, envir = env)))))]
    al <- vapply(names(args), function(n) {
      v <- gsub("\n", "\n    ", args[[n]], fixed = TRUE)
      paste0("  ", n, " = ", v)
    }, "")
    run <- c(run, "",
      paste0("# Step ", i, ": ", s$id),
      paste0(vars[[s$id]], " <- ", s$fn, "("),
      paste0(paste(al, collapse = ",\n"), ")"))
  }
  run <- c(run, "",
    paste0("# The result: ", vars[[target]], " (the same object OSMSS used to show this analysis)."),
    if (is.function(.SCRIPT_AFTER[[steps[[length(steps)]]$fn]])) .SCRIPT_AFTER[[steps[[length(steps)]]$fn]](vars[[target]], steps[[length(steps)]]),
    "# ==== End of part 2 ============================================================")
  list(functions = functions, run = paste(run, collapse = "\n"), target_var = vars[[target]],
       n_steps = length(steps), n_objects = length(objs))
}

# ---- UI and server ------------------------------------------------------------
scriptUI <- function(id) {
  ns <- NS(id)
  # Copies Part 1 + Part 2. The Clipboard API needs a secure page (https or
  # localhost); on a server reached over plain http, fall back to execCommand.
  copy_js <- paste0(
    "(function(){ var a = document.getElementById('", ns("part1"), "'), b = document.getElementById('", ns("part2"), "');",
    "if (!a || !b) return; var txt = a.textContent + '\\n\\n' + b.textContent;",
    "var btn = document.getElementById('", ns("copy_btn"), "'), lab = btn.innerHTML;",
    "var done = function() { btn.innerHTML = '<i class=\"fa fa-check\"></i> Copied!'; setTimeout(function() { btn.innerHTML = lab; }, 2000); };",
    "var old = function() { var t = document.createElement('textarea'); t.value = txt; t.style.position = 'fixed'; t.style.opacity = '0';",
    "  document.body.appendChild(t); t.select(); var ok = false; try { ok = document.execCommand('copy'); } catch (e) {}",
    "  document.body.removeChild(t); if (ok) done(); else alert('Copying is blocked in this browser. Please use Download .R instead.'); };",
    "if (navigator.clipboard && window.isSecureContext) navigator.clipboard.writeText(txt).then(done, old); else old(); })();")
  tags$div(class = "card mt-3",
    tags$div(class = "card-header d-flex justify-content-between align-items-center flex-wrap gap-2",
      tags$span(icon("code"), " R script of this analysis"),
      tags$div(class = "d-flex gap-2",
        tags$button(id = ns("copy_btn"), class = "btn btn-outline-secondary btn-sm", onclick = copy_js,
                    icon("copy"), " Copy full script and functions for manual audit/run"),
        downloadButton(ns("download"), "Download .R", class = "btn-outline-secondary btn-sm"))),
    tags$div(class = "card-body", uiOutput(ns("body"))))
}

# log_fn: reactive giving the step log; target_fn: reactive giving the id of
# the step whose result this tab's analysis shows.
# note_fn (optional): a reactive giving a message to show instead (e.g. a data
# type whose steps are not logged yet), or NULL.
scriptServer <- function(id, log_fn, target_fn, note_fn = function() NULL) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns
    # What this tab's script depends on: the target step, the steps it came from
    # and the input files. Other steps added to the same record (another page's
    # analysis) do not rebuild it (bindCache). It stays lazy: nothing is computed until the tab is shown
    # (a debounce() here would evaluate hidden tabs and their pages' steps).
    script_key <- reactive({
      nt <- note_fn(); tg <- target_fn()
      if (!is.null(nt) || is.null(tg) || !nzchar(tg)) return(list(note = nt, target = tg))
      lg <- log_fn()
      list(target = tg, chain = .osmss_hash(list(tryCatch(osmss_log_chain(lg, tg), error = function(e) NULL), lg$files)))
    })
    script <- reactive({
      k <- script_key()
      if (!is.null(k$note)) return(list(error = k$note))
      tg <- k$target
      if (is.null(tg) || !nzchar(tg)) return(list(error = "Run the analysis to see its script."))
      tryCatch(osmss_script(isolate(log_fn()), tg),
               error = function(e) list(error = paste0("The script could not be written: ", conditionMessage(e))))
    }) |> bindCache(script_key(), cache = "session")   # same steps -> the script already written
    pre_style <- "max-height: 420px; overflow: auto; font-size: 0.78em; background: #f8f9fa; border: 1px solid #dee2e6; border-radius: 6px; padding: 10px; white-space: pre;"
    output$body <- renderUI({
      s <- script()
      if (!is.null(s$error)) return(tags$p(class = "text-muted fst-italic", s$error))
      tagList(
        tags$p(class = "small text-muted mb-2",
          "R code that reruns this analysis outside OSMSS, from your input file to the result shown here, ",
          "with the choices you made. Part 1 holds the OSMSS functions it uses, copied from OSMSS; Part 2 is the ",
          "run. Copy both into R (or download them), set the input file location at the top of Part 2, and run. ",
          "Plots and display options are not included."),
        tags$h6(class = "mt-2", paste0("Part 1: OSMSS functions used (", s$n_objects, ")")),
        tags$pre(id = ns("part1"), style = pre_style, s$functions),
        tags$h6(class = "mt-3", paste0("Part 2: the run (", s$n_steps, " steps)")),
        tags$pre(id = ns("part2"), style = pre_style, s$run))
    })
    output$download <- downloadHandler(
      filename = function() paste0("OSMSS_script_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".R"),
      content = function(file) {
        s <- script()
        writeLines(if (!is.null(s$error)) paste0("# ", s$error) else c(s$functions, "", s$run), file)
      })
  })
}
