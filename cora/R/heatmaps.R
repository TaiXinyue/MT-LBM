shs_defaults <- function() list(
  input_dir = "results_Cora_SHARP_sum5x5", input_files = NULL, selection_file = NULL,
  output_dir = "figures_SHARP_sum", families = c("bernoulli", "poisson"),
  methods = c("DW-MF-VEM", "DW-S-VEM"), formats = c("pdf", "png"),
  dpi = 600L, width = 6.6, height = 5.2, show_scores = TRUE,
  digits = 1L, text_cex = .85, low_color = "#F7FBFF", high_color = "#08306B",
  na_color = "#DEDEDE", highlight_selected = TRUE, selected_color = "#D62728",
  selected_lwd = 2.4, legend_bar_width = .22, make_combined = TRUE
)

shs_config <- function(overrides) {
  cfg <- shs_defaults()
  if (!is.list(overrides) || (length(overrides) &&
      (is.null(names(overrides)) || anyDuplicated(names(overrides)))))
    stop("SHARP_SUM_HEATMAP_OVERRIDES must be a named list.")
  bad <- setdiff(names(overrides), names(cfg))
  if (length(bad)) stop("Unknown plotting option: ", paste(bad, collapse=", "))
  cfg <- utils::modifyList(cfg, overrides)
  for (nm in c("families", "methods", "formats"))
    if (!is.character(cfg[[nm]]) || !length(cfg[[nm]]) || anyNA(cfg[[nm]]) || anyDuplicated(cfg[[nm]])) stop("Invalid ", nm)
  if (any(!cfg$families %in% c("bernoulli", "poisson")) ||
      any(!cfg$methods %in% c("DW-MF-VEM", "DW-S-VEM")) || any(!cfg$formats %in% c("pdf", "png")))
    stop("Unsupported family, method, or format.")
  for (nm in c("width", "height", "dpi", "text_cex", "selected_lwd", "legend_bar_width"))
    if (!is.numeric(cfg[[nm]]) || length(cfg[[nm]]) != 1L || !is.finite(cfg[[nm]]) || cfg[[nm]] <= 0) stop("Invalid ", nm)
  if (cfg$legend_bar_width > .7) stop("legend_bar_width must be in (0, 0.7].")
  for (nm in c("show_scores", "highlight_selected", "make_combined"))
    if (!is.logical(cfg[[nm]]) || length(cfg[[nm]]) != 1L || is.na(cfg[[nm]])) stop("Invalid ", nm)
  if (!is.numeric(cfg$digits) || length(cfg$digits) != 1L || !is.finite(cfg$digits) ||
      cfg$digits != floor(cfg$digits) || cfg$digits < 0 || cfg$digits > 6) stop("Invalid digits.")
  for (nm in c("input_dir", "output_dir", "low_color", "high_color", "na_color", "selected_color"))
    if (!is.character(cfg[[nm]]) || length(cfg[[nm]]) != 1L || is.na(cfg[[nm]]) || !nzchar(cfg[[nm]])) stop("Invalid ", nm)
  for (nm in c("input_files", "selection_file"))
    if (!is.null(cfg[[nm]]) && (!is.character(cfg[[nm]]) || !length(cfg[[nm]]) || anyNA(cfg[[nm]]) || any(!nzchar(cfg[[nm]])))) stop("Invalid ", nm)
  grDevices::col2rgb(c(cfg$low_color, cfg$high_color, cfg$na_color, cfg$selected_color))
  cfg
}

shs_inputs <- function(root, cfg) {
  if (!is.null(cfg$input_files)) paths <- shs_path(cfg$input_files, root) else {
    base <- shs_path(cfg$input_dir, root)
    aggregate <- file.path(base, "SHARP_sum_grid.csv")
    if (file.exists(aggregate)) paths <- aggregate else {
      paths <- file.path(base, cfg$families, "SHARP_sum_grid.csv")
      paths <- paths[file.exists(paths)]
      if (!length(paths)) paths <- file.path(root, "SHARP_sum_grid.csv")
    }
  }
  if (any(!file.exists(paths))) stop("No saved sum-score grid found. Run the Cora select command first.")
  paths <- unique(normalizePath(paths, winslash="/", mustWork=TRUE))
  selections <- if (is.null(cfg$selection_file)) {
    p <- file.path(dirname(paths), "SHARP_sum_selection.csv"); p[file.exists(p)]
  } else shs_path(cfg$selection_file, root)
  if (length(selections) && any(!file.exists(selections))) stop("Selection CSV not found.")
  list(grid=paths, selection=unique(normalizePath(selections, winslash="/", mustWork=TRUE)))
}

shs_read <- function(paths, cfg) {
  required <- c("dataset","family","method","init_group","K","L","kappa_X","kappa_Z",
                "SHARP_row","SHARP_col","eligible_sum","selected_sum")
  tables <- lapply(paths, function(p) {
    d <- utils::read.csv(p, stringsAsFactors=FALSE, check.names=FALSE)
    if (!all(required %in% names(d))) stop("Missing required sum-report columns in ", p, ": ", paste(setdiff(required,names(d)),collapse=", "))
    d$family <- tolower(d$family)
    d <- d[d$family %in% cfg$families & d$method %in% cfg$methods,,drop=FALSE]
    if (!nrow(d)) return(NULL)
    for (nm in c("K","L","kappa_X","kappa_Z","SHARP_row","SHARP_col",intersect("SHARP_sum",names(d)))) {
      old <- d[[nm]]; d[[nm]] <- suppressWarnings(as.numeric(old))
      if (any(!is.na(old) & is.na(d[[nm]]))) stop("Nonnumeric ",nm," in ",p)
    }
    if (anyNA(d[,c("dataset","family","method","init_group","K","L","kappa_X","kappa_Z")]) ||
        any(!is.finite(as.matrix(d[,c("K","L","kappa_X","kappa_Z")]))) ||
        any(d$K<1 | d$L<1 | d$K!=floor(d$K) | d$L!=floor(d$L) | d$kappa_X<=0 | d$kappa_Z<=0)) stop("Invalid configuration in ",p)
    d$eligible_sum <- shs_bool(d$eligible_sum,"eligible_sum")
    d$selected_sum <- shs_bool(d$selected_sum,"selected_sum")
    raw_sum <- d$SHARP_row+d$SHARP_col
    raw_sum[!is.finite(d$SHARP_row) | !is.finite(d$SHARP_col)] <- NA_real_
    if ("SHARP_sum" %in% names(d)) {
      finite <- is.finite(raw_sum)
      if (any(is.finite(d$SHARP_sum)!=finite) ||
          any(abs(d$SHARP_sum[finite]-raw_sum[finite])>1e-10*pmax(1,abs(raw_sum[finite]))))
        stop("SHARP_sum is inconsistent with SHARP_row + SHARP_col in ",p)
    }
    d$SHARP_sum <- raw_sum
    d$source_csv <- basename(p)
    d[,c(required,"SHARP_sum","source_csv"),drop=FALSE]
  })
  tables <- Filter(Negate(is.null),tables)
  if (!length(tables)) stop("No requested method/family scores found.")
  d <- do.call(rbind,tables);keys <- shs_key(d)
  for (ix in split(seq_len(nrow(d)),keys)) if (length(ix)>1L) {
    for (nm in c("SHARP_row","SHARP_col","eligible_sum","selected_sum"))
      if (!all(vapply(d[[nm]][ix],function(v)isTRUE(all.equal(v,d[[nm]][ix[1]],tolerance=0)),FALSE)))
        stop("Conflicting scores or selection flags across input copies: ",keys[ix[1]])
  }
  d <- d[!duplicated(keys),,drop=FALSE];rownames(d)<-NULL
  for (f in cfg$families) for (m in cfg$methods)
    if (!any(d$family==f & d$method==m)) stop("Missing score grid for ",f," / ",m)
  for (ix in split(seq_len(nrow(d)),shs_key(d,FALSE))) {
    tab <- d[ix,,drop=FALSE]
    if (nrow(tab)!=length(unique(tab$kappa_X))*length(unique(tab$kappa_Z)))
      stop("Incomplete saved grid; supply all configurations for ",shs_key(tab[1,,drop=FALSE],FALSE))
    chosen <- which(tab$selected_sum)
    if (length(chosen)!=1L || !tab$eligible_sum[chosen] || !is.finite(tab$SHARP_sum[chosen]))
      stop("Each heatmap requires exactly one saved, eligible, finite selected configuration.")
    valid <- which(tab$eligible_sum & is.finite(tab$SHARP_sum))
    winner <- valid[order(-tab$SHARP_sum[valid],tab$kappa_X[valid],tab$kappa_Z[valid])][1L]
    if (chosen!=winner) stop("Saved selected_sum does not match the eligible row+column maximum.")
  }
  d
}

shs_check_selection <- function(d, paths, cfg) {
  if (!length(paths)) return(invisible(NULL))
  s <- shs_read(paths, cfg) # A selection table has one row per group and also forms a 1x1 grid.
  chosen <- d[d$selected_sum,,drop=FALSE]
  if (!setequal(shs_key(s),shs_key(chosen))) stop("SHARP_sum_selection.csv disagrees with grid selections.")
  s <- s[match(shs_key(chosen),shs_key(s)),,drop=FALSE]
  if (any(abs(s$SHARP_sum-chosen$SHARP_sum)>1e-10*pmax(1,abs(chosen$SHARP_sum)))) stop("Selected score values disagree between CSVs.")
}

shs_main <- function(root,overrides=list()) {
  cfg<-shs_config(overrides);inputs<-shs_inputs(root,cfg)
  message("Reading saved additive SHARP scores: ",paste(basename(inputs$grid),collapse=", "))
  d<-shs_read(inputs$grid,cfg);shs_check_selection(d,inputs$selection,cfg)
  out<-shs_path(cfg$output_dir,root);dir.create(out,recursive=TRUE,showWarnings=FALSE)
  if(!dir.exists(out))stop("Cannot create ",out)
  palette<-shs_palette(cfg);meta_cols<-c("dataset","family","method","init_group","K","L")
  safe<-function(x)gsub("[^A-Za-z0-9_.-]+","-",as.character(x))
  panels<-list();records<-list();values<-list()
  for(method in cfg$methods)for(family in cfg$families) {
    sub<-d[d$method==method & d$family==family,,drop=FALSE]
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
  # Optional 2x2: top MF Bernoulli/Poisson, bottom S Bernoulli/Poisson.
  if(cfg$make_combined && length(panels)==4L && identical(cfg$methods,c("DW-MF-VEM","DW-S-VEM")) &&
     identical(cfg$families,c("bernoulli","poisson"))) for(fmt in cfg$formats) {
    dest<-file.path(out,paste0("Cora_DW-MF-VEM_DW-S-VEM_Bernoulli_Poisson_SHARP_row_plus_col_sum_2x2.",fmt))
    shs_device(dest,fmt,cfg,scale=2)
    tryCatch({
      graphics::layout(matrix(1:8,nrow=2,byrow=TRUE),widths=c(5,1.25,5,1.25))
      for(p in panels)shs_draw(p$g,cfg,palette,p$limits,set_layout=FALSE)
    },finally=grDevices::dev.off())
  }
  utils::write.csv(do.call(rbind,records),file.path(out,"heatmap_files.csv"),row.names=FALSE,na="NA")
  utils::write.csv(do.call(rbind,values),file.path(out,"heatmap_plotted_values.csv"),row.names=FALSE,na="NA")
  utils::write.csv(d[d$selected_sum,,drop=FALSE],file.path(out,"heatmap_selected_configurations.csv"),row.names=FALSE,na="NA")
  all_inputs<-unique(c(inputs$grid,inputs$selection))
  utils::write.csv(data.frame(source_csv=basename(all_inputs),md5=unname(tools::md5sum(all_inputs))),file.path(out,"heatmap_input_files.csv"),row.names=FALSE)
  writeLines(c("Displayed score is SHARP_row + SHARP_col, with no rescaling or normalization.",
    "Selection markers use saved selected_sum flags and are checked against saved eligible_sum candidates.",
    "All finite scores are shown, including candidates ineligible for selection. No new eligibility rules are applied.",
    "Red outline: selected eligible configuration. Grey NA: unavailable score, not zero.",
    "x=kappa_Z; y=kappa_X; higher values use darker colors. No overall titles.",
    "Each panel has its own numeric colorbar; darkness is not comparable between different panels.",
    "2x2 order: upper-left MF Bernoulli; upper-right MF Poisson; lower-left S Bernoulli; lower-right S Poisson.",
    "Only saved tables are read; no fitting, masks, or SHARP scores are rerun."),file.path(out,"PLOT_NOTES.txt"))
  print(d[d$selected_sum,c("family","method","kappa_X","kappa_Z","SHARP_sum")],row.names=FALSE)
  message("Saved ",length(panels)," sum-score heatmaps and requested combined view to: ",cfg$output_dir)
  invisible(d)
}
