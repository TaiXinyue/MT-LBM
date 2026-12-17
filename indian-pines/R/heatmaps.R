shs_defaults <- function() {
  base <- "results_IndianPines_SHARP_L6"
  list(
    input_dir = base, input_files = NULL, selection_file = NULL,
    output_dir = file.path(base, "figures_sharp_GSC"),
    dataset = "IndianPines", families = "gaussian", init_group = "GSC-GSC",
    K = 16L, L = 6L, methods = c("DW-MF-VEM", "DW-S-VEM"),
    formats = c("pdf", "png"), dpi = 600L, width = 6.6, height = 5.2,
    show_scores = TRUE, digits = 1L, text_cex = .85,
    low_color = "#F7FBFF", high_color = "#08306B", na_color = "#DEDEDE",
    highlight_selected = TRUE, selected_color = "#D62728",
    selected_lwd = 2.4, legend_bar_width = .22, make_combined = TRUE
  )
}

shs_config <- function(overrides) {
  cfg <- shs_defaults()
  if (!is.list(overrides) || (length(overrides) &&
      (is.null(names(overrides)) || any(!nzchar(names(overrides))) ||
       anyDuplicated(names(overrides)))))
    stop("Heatmap options must form a named list.")
  bad <- setdiff(names(overrides), names(cfg))
  if (length(bad)) stop("Unknown plotting option: ", paste(bad, collapse=", "))
  cfg <- utils::modifyList(cfg, overrides)
  # Both methods share one output folder directly under the results root.
  if ("input_dir" %in% names(overrides) && !"output_dir" %in% names(overrides))
    cfg$output_dir <- file.path(cfg$input_dir, "figures_sharp_GSC")
  for (nm in c("families", "methods", "formats"))
    if (!is.character(cfg[[nm]]) || !length(cfg[[nm]]) || anyNA(cfg[[nm]]) ||
        anyDuplicated(cfg[[nm]])) stop("Invalid ", nm)
  if (!identical(cfg$families, "gaussian") || !identical(cfg$dataset, "IndianPines") ||
      !identical(cfg$init_group, "GSC-GSC") || !identical(as.numeric(cfg$K), 16) ||
      !identical(as.numeric(cfg$L), 6))
    stop("Indian Pines heatmaps use Gaussian emissions, GSC-GSC, K=16 and L=6.")
  if (any(!cfg$formats %in% c("pdf", "png")))
    stop("Supported heatmap formats are pdf and png.")
  if (!setequal(cfg$methods, c("DW-MF-VEM", "DW-S-VEM")))
    stop("This script plots BOTH DW-MF-VEM and DW-S-VEM in one run; keep both methods.")
  cfg$methods <- c("DW-MF-VEM", "DW-S-VEM")
  for (nm in c("width", "height", "dpi", "text_cex", "selected_lwd", "legend_bar_width"))
    if (!is.numeric(cfg[[nm]]) || length(cfg[[nm]]) != 1L ||
        !is.finite(cfg[[nm]]) || cfg[[nm]] <= 0) stop("Invalid ", nm)
  if (cfg$legend_bar_width > .7) stop("legend_bar_width must be in (0, 0.7].")
  for (nm in c("show_scores", "highlight_selected", "make_combined"))
    if (!is.logical(cfg[[nm]]) || length(cfg[[nm]]) != 1L || is.na(cfg[[nm]]))
      stop("Invalid ", nm)
  for (nm in c("K", "L"))
    if (!is.numeric(cfg[[nm]]) || length(cfg[[nm]]) != 1L ||
        !is.finite(cfg[[nm]]) || cfg[[nm]] < 1 || cfg[[nm]] != floor(cfg[[nm]]))
      stop("Invalid ", nm)
  if (!is.numeric(cfg$digits) || length(cfg$digits) != 1L || !is.finite(cfg$digits) ||
      cfg$digits != floor(cfg$digits) || cfg$digits < 0 || cfg$digits > 6)
    stop("Invalid digits.")
  for (nm in c("input_dir", "output_dir", "dataset", "init_group",
               "low_color", "high_color", "na_color", "selected_color"))
    if (!is.character(cfg[[nm]]) || length(cfg[[nm]]) != 1L ||
        is.na(cfg[[nm]]) || !nzchar(cfg[[nm]])) stop("Invalid ", nm)
  for (nm in c("input_files", "selection_file"))
    if (!is.null(cfg[[nm]]) && (!is.character(cfg[[nm]]) || !length(cfg[[nm]]) ||
        anyNA(cfg[[nm]]) || any(!nzchar(cfg[[nm]])))) stop("Invalid ", nm)
  grDevices::col2rgb(c(cfg$low_color, cfg$high_color, cfg$na_color, cfg$selected_color))
  cfg
}

shs_inputs <- function(root, cfg) {
  if (!is.null(cfg$input_files)) {
    paths <- shs_path(cfg$input_files, root)
    if (any(!file.exists(paths)))
      stop("Input CSV not found: ", paste(paths[!file.exists(paths)], collapse="; "))
  } else {
    base <- shs_path(cfg$input_dir, root)
    method_dirs <- c("DW-MF-VEM"="MF", "DW-S-VEM"="S")
    paths <- file.path(base, unname(method_dirs[cfg$methods]), "GSC",
                       "SHARP_all_configurations.csv")
    missing <- cfg$methods[!file.exists(paths)]
    if (length(missing))
      stop("Missing Indian Pines SHARP scores. Run ",
           paste(paste("Rscript run.R indian-pines grid", missing), collapse=" and "),
           " before plotting.", call.=FALSE)
  }
  paths <- unique(normalizePath(paths, winslash="/", mustWork=TRUE))
  selections <- if (is.null(cfg$selection_file)) character(0) else
    shs_path(cfg$selection_file, root)
  if (length(selections) && any(!file.exists(selections))) stop("Selection CSV not found.")
  list(grid=paths, selection=unique(normalizePath(selections, winslash="/", mustWork=TRUE)))
}

shs_read <- function(paths, cfg, require_methods=TRUE) {
  required <- c("dataset","family","method","init_group","K","L","kappa_X","kappa_Z",
                "SHARP_row","SHARP_col","eligible_sum","selected_sum")
  tables <- lapply(paths, function(p) {
    d <- utils::read.csv(p, stringsAsFactors=FALSE, check.names=FALSE)
    meta_required <- c("dataset","family","method","init_group","K","L")
    if (!all(meta_required %in% names(d)))
      stop("Missing configuration columns in ", p, ": ",
           paste(setdiff(meta_required,names(d)),collapse=", "))
    d$family <- tolower(d$family)
    keep <- d$dataset == cfg$dataset & d$family %in% cfg$families &
      d$method %in% cfg$methods & d$init_group == cfg$init_group &
      d$K == cfg$K & d$L == cfg$L
    d <- d[!is.na(keep) & keep,,drop=FALSE]
    if (!nrow(d)) return(NULL)
    # Adapt saved Indian Pines flags without introducing a selection rule.
    for (pair in list(c("eligible", "eligible_sum"), c("selected", "selected_sum"))) {
      old <- pair[1L]; new <- pair[2L]
      if (old %in% names(d) && new %in% names(d) &&
          !identical(shs_bool(d[[old]],old), shs_bool(d[[new]],new)))
        stop("Conflicting saved flags ", old, " and ", new, " in ", p)
      if (!new %in% names(d) && old %in% names(d)) d[[new]] <- d[[old]]
    }
    if (!all(required %in% names(d)))
      stop("Missing required SHARP columns in ", p, ": ",
           paste(setdiff(required,names(d)),collapse=", "))
    for (nm in c("K","L","kappa_X","kappa_Z","SHARP_row","SHARP_col",
                 intersect("SHARP_sum",names(d)))) {
      old <- d[[nm]]; d[[nm]] <- suppressWarnings(as.numeric(old))
      if (any(!is.na(old) & is.na(d[[nm]]))) stop("Nonnumeric ",nm," in ",p)
    }
    if (anyNA(d[,c("dataset","family","method","init_group","K","L","kappa_X","kappa_Z")]) ||
        any(!is.finite(as.matrix(d[,c("K","L","kappa_X","kappa_Z")]))) ||
        any(d$K<1 | d$L<1 | d$K!=floor(d$K) | d$L!=floor(d$L) |
            d$kappa_X<=0 | d$kappa_Z<=0)) stop("Invalid configuration in ",p)
    d$eligible_sum <- shs_bool(d$eligible_sum,"eligible_sum")
    d$selected_sum <- shs_bool(d$selected_sum,"selected_sum")
    raw_sum <- d$SHARP_row+d$SHARP_col
    raw_sum[!is.finite(d$SHARP_row) | !is.finite(d$SHARP_col)] <- NA_real_
    if ("SHARP_sum" %in% names(d)) {
      finite <- is.finite(raw_sum)
      if (any(is.finite(d$SHARP_sum)!=finite) ||
          any(abs(d$SHARP_sum[finite]-raw_sum[finite])>
              1e-10*pmax(1,abs(raw_sum[finite]))))
        stop("SHARP_sum is inconsistent with SHARP_row + SHARP_col in ",p)
      # Retain the saved sum exactly as read after checking its consistency.
    } else d$SHARP_sum <- raw_sum
    d$source_csv <- p
    d[,c(required,"SHARP_sum","source_csv"),drop=FALSE]
  })
  tables <- Filter(Negate(is.null),tables)
  if (!length(tables)) stop("No scores match the requested dataset/family/initialization/K/L.")
  d <- do.call(rbind,tables);keys <- shs_key(d)
  for (ix in split(seq_len(nrow(d)),keys)) if (length(ix)>1L) {
    for (nm in c("SHARP_row","SHARP_col","SHARP_sum","eligible_sum","selected_sum"))
      if (!all(vapply(d[[nm]][ix],function(v)
          isTRUE(all.equal(v,d[[nm]][ix[1]],tolerance=0)),FALSE)))
        stop("Conflicting scores or selection flags across input copies: ",keys[ix[1]])
  }
  d <- d[!duplicated(keys),,drop=FALSE];rownames(d)<-NULL
  if (require_methods) for (f in cfg$families) for (m in cfg$methods)
    if (!any(d$family==f & d$method==m))
      stop("Missing saved grid for ", f, " / ", m,
           ". BOTH methods are required. Check MF/GSC/SHARP_all_configurations.csv ",
           "and S/GSC/SHARP_all_configurations.csv under: ", cfg$input_dir,
           ". No plots have been written by this run.", call.=FALSE)
  for (ix in split(seq_len(nrow(d)),shs_key(d,FALSE))) {
    tab <- d[ix,,drop=FALSE]
    axis <- c(1, 3, 5, 7, 9)
    if (require_methods && (nrow(tab) != length(axis)^2 ||
        !setequal(tab$kappa_X, axis) || !setequal(tab$kappa_Z, axis)))
      stop("Supply all 25 SHARP configurations for ", shs_key(tab[1,,drop=FALSE],FALSE),
           ". Run the corresponding Indian Pines grid command.", call.=FALSE)
    chosen <- which(tab$selected_sum)
    if (length(chosen)!=1L || !tab$eligible_sum[chosen] || !is.finite(tab$SHARP_sum[chosen]))
      stop("Each heatmap requires exactly one saved, eligible, finite selected configuration.")
    valid <- which(tab$eligible_sum & is.finite(tab$SHARP_sum))
    best <- max(tab$SHARP_sum[valid])
    # Tied maxima retain the saved winner; never replace it using a tie-break rule.
    if (abs(tab$SHARP_sum[chosen]-best)>1e-10*max(1,abs(best)))
      stop("Saved selected flag is not an eligible row+column maximum.")
  }
  d
}

shs_check_selection <- function(d, paths, cfg) {
  if (!length(paths)) return(invisible(NULL))
  s <- shs_read(paths, cfg, require_methods=FALSE)
  chosen <- d[d$selected_sum,,drop=FALSE]
  if (!setequal(shs_key(s),shs_key(chosen))) stop("Selection CSV disagrees with grid selections.")
  s <- s[match(shs_key(chosen),shs_key(s)),,drop=FALSE]
  if (any(abs(s$SHARP_sum-chosen$SHARP_sum)>1e-10*pmax(1,abs(chosen$SHARP_sum))))
    stop("Selected score values disagree between CSVs.")
}

shs_main <- function(root,overrides=list()) {
  cfg<-shs_config(overrides);inputs<-shs_inputs(root,cfg)
  message("Reading saved additive SHARP scores: ",paste(inputs$grid,collapse="; "))
  d<-shs_read(inputs$grid,cfg);shs_check_selection(d,inputs$selection,cfg)
  source_name <- function(paths) {
    prefix <- paste0(normalizePath(root, winslash="/", mustWork=TRUE), "/")
    ifelse(startsWith(paths,prefix), substring(paths,nchar(prefix)+1L), basename(paths))
  }
  d$source_csv <- source_name(d$source_csv)
  out<-shs_path(cfg$output_dir,root);dir.create(out,recursive=TRUE,showWarnings=FALSE)
  if(!dir.exists(out))stop("Cannot create ",out)
  palette<-shs_palette(cfg);meta_cols<-c("dataset","family","method","init_group","K","L")
  safe<-function(x)gsub("[^A-Za-z0-9_.-]+","-",as.character(x))
  panels<-list();records<-list();values<-list();combined_files<-character(0)
  for(method in cfg$methods)for(family in cfg$families) {
    sub<-d[d$method==method & d$family==family,,drop=FALSE]
    if(!nrow(sub))next
    for(ix in split(seq_len(nrow(sub)),shs_key(sub,FALSE))) {
      tab<-sub[ix,,drop=FALSE];meta<-tab[1L,,drop=FALSE];g<-shs_cells(tab);limits<-shs_scale(g$cells$score)
      stem<-paste(safe(meta$dataset),family,method,paste0("K",meta$K),paste0("L",meta$L),safe(meta$init_group),"SHARP_row_plus_col_sum",sep="_")
      if(stem%in%names(panels))stop("Filename collision: ",stem)
      panels[[stem]]<-list(g=g,limits=limits,meta=meta)
      for(fmt in cfg$formats) {
        dest<-file.path(out,paste0(stem,".",fmt));shs_device(dest,fmt,cfg)
        tryCatch(shs_draw(g,cfg,palette,limits),finally=grDevices::dev.off())
        records[[length(records)+1L]]<-data.frame(meta[,meta_cols,drop=FALSE],file=basename(dest),
          score="SHARP_row + SHARP_col",color_min=limits[1],color_max=limits[2],
          selected_kappa_X=tab$kappa_X[tab$selected_sum],selected_kappa_Z=tab$kappa_Z[tab$selected_sum],
          finite_cells=sum(is.finite(tab$SHARP_sum)),ineligible_cells=sum(!tab$eligible_sum))
      }
      values[[length(values)+1L]]<-cbind(meta[rep(1L,nrow(g$cells)),meta_cols,drop=FALSE],g$cells,
        fill_color=shs_color(g$cells$score,limits,palette,cfg$na_color))
    }
  }
  # Horizontal pair: MF at left, S at right. Each panel keeps its own colorbar.
  if(cfg$make_combined && length(panels)==2L &&
     identical(vapply(panels,function(p)as.character(p$meta$method),"",USE.NAMES=FALSE),
               c("DW-MF-VEM","DW-S-VEM")) && length(cfg$families)==1L) {
    for(fmt in cfg$formats) {
      stem<-paste(safe(cfg$dataset),"DW-MF-VEM_DW-S-VEM",cfg$families,
                  paste0("K",cfg$K),paste0("L",cfg$L),safe(cfg$init_group),
                  "SHARP_row_plus_col_sum_1x2",sep="_")
      dest<-file.path(out,paste0(stem,".",fmt))
      wide_cfg<-cfg;wide_cfg$width<-2*cfg$width
      shs_device(dest,fmt,wide_cfg)
      tryCatch({
        graphics::layout(matrix(1:4,nrow=1L),widths=c(5,1.25,5,1.25))
        for(p in panels)shs_draw(p$g,cfg,palette,p$limits,set_layout=FALSE)
      },finally=grDevices::dev.off())
      combined_files<-c(combined_files,basename(dest))
    }
  }
  utils::write.csv(do.call(rbind,records),file.path(out,"heatmap_files.csv"),row.names=FALSE,na="NA")
  utils::write.csv(do.call(rbind,values),file.path(out,"heatmap_plotted_values.csv"),row.names=FALSE,na="NA")
  utils::write.csv(d[d$selected_sum,,drop=FALSE],file.path(out,"heatmap_selected_configurations.csv"),row.names=FALSE,na="NA")
  all_inputs<-unique(c(inputs$grid,inputs$selection))
  utils::write.csv(data.frame(source_csv=source_name(all_inputs),md5=unname(tools::md5sum(all_inputs))),
                   file.path(out,"heatmap_input_files.csv"),row.names=FALSE)
  writeLines(c(
    "Displayed score is the saved SHARP_sum, checked against SHARP_row + SHARP_col. No rescaling or normalization.",
    "If SHARP_sum is absent, only the two saved component scores are added; no SHARP statistic is re-estimated.",
    "Indian Pines eligible/selected flags are mapped to plotting fields eligible_sum/selected_sum.",
    "Selection markers retain saved selections and are checked against saved eligible candidates; tied maxima retain the saved winner.",
    "All finite scores are shown, including candidates ineligible for selection. No new eligibility rules are applied.",
    "Red outline: saved selected eligible configuration. Grey NA: unavailable score, not zero.",
    "x=kappa_Z; y=kappa_X; higher values use darker colors. No overall titles.",
    "Each panel has its own numeric colorbar; darkness is not directly comparable between panels.",
    "Both DW-MF-VEM and DW-S-VEM are required and plotted together in one run.",
    "Both methods share the same output folder: figures_sharp_GSC by default.",
    "Optional 1x2 order: left DW-MF-VEM; right DW-S-VEM.",
    paste0("Combined files: ",if(length(combined_files))paste(combined_files,collapse=", ") else "none"),
    "The heatmaps use the saved SHARP scores and selected dependency weights."
  ),file.path(out,"PLOT_NOTES.txt"))
  print(d[d$selected_sum,c("dataset","family","method","init_group","kappa_X","kappa_Z","SHARP_sum")],row.names=FALSE)
  message("Saved ",length(panels)," sum-score heatmap(s) to: ",basename(out))
  if(length(combined_files))message("Saved the MF/S 1x2 combined view.")
  invisible(d)
}
