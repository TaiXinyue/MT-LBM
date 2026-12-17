# External labels are used only in this reporting layer, after fitting/selection.
# Matching maximizes annotated-pixel agreement over a padded K x K table.
# AA and macro F1 average over reference classes present in the evaluated data.

.ip_label_match <- function(labels, truth, K=16L) {
  if (length(K)!=1L || !is.numeric(K) || !is.finite(K) || K<1L || K!=floor(K))
    stop("K must be a positive integer.")
  K <- as.integer(K)
  if (!is.numeric(truth) || length(labels)!=length(truth) ||
      any(!is.na(truth) & (!is.finite(truth) | truth<0 | truth>K | truth!=floor(truth))))
    stop("truth must contain reference labels 0:K (or NA), with one entry per prediction.")
  keep <- !is.na(truth) & truth>0L
  if ((any(keep) && !is.numeric(labels)) || any(!is.finite(labels[keep])) ||
      any(labels[keep]<1L | labels[keep]>K | labels[keep]!=floor(labels[keep])))
    stop("Predictions on annotated pixels must be integer cluster labels 1:K.")
  if (!requireNamespace("clue",quietly=TRUE))
    stop("Install clue to compute optimal one-to-one external label matching.")
  # Rows are prediction IDs and columns are reference IDs, including empty IDs.
  contingency <- table(factor(labels[keep],levels=seq_len(K)),
                       factor(truth[keep],levels=seq_len(K)))
  assignment <- as.integer(clue::solve_LSAP(contingency,maximum=TRUE))
  list(keep=keep, contingency=contingency, assignment=assignment, K=K)
}

ip_external_metrics <- function(labels, truth, K=16L) {
  matched <- .ip_label_match(labels,truth,K)
  ct <- unclass(matched$contingency); n <- sum(ct)
  metric_names <- c("ACC","NMI_arithmetic","ARI_row","AA","macro_F1","n_evaluated")
  if (!n) return(stats::setNames(c(rep(NA_real_,5L),0),metric_names))
  r <- rowSums(ct); c <- colSums(ct)
  nonzero <- which(ct>0,arr.ind=TRUE)
  mi <- sum((ct[nonzero]/n)*log(ct[nonzero]*n/(r[nonzero[,1L]]*c[nonzero[,2L]])))
  entropy <- function(z) { p <- z[z>0]/n; -sum(p*log(p)) }
  entropy_sum <- entropy(r)+entropy(c)
  nmi <- if (entropy_sum==0) 1 else 2*mi/entropy_sum
  choose2 <- function(z) z*(z-1)/2
  a <- sum(choose2(ct)); b <- sum(choose2(r)); cc <- sum(choose2(c))
  if (n<2) ari <- 1 else {
    expected <- b*cc/choose2(n); denom <- (b+cc)/2-expected
    # Zero denominator arises for two identical constant or singleton partitions.
    ari <- if (abs(denom)<.Machine$double.eps) 1 else (a-expected)/denom
  }
  assigned <- matrix(0,nrow=matched$K,ncol=matched$K)
  assigned[matched$assignment,] <- ct
  tp <- diag(assigned); predicted <- rowSums(assigned); present <- c>0
  recall <- tp[present]/c[present]
  f1 <- 2*tp[present]/(predicted[present]+c[present])
  stats::setNames(c(sum(tp)/n,min(1,max(0,nmi)),min(1,ari),
    mean(recall),mean(f1),n),metric_names)
}

.ip_safe_name <- function(x) {
  x <- gsub("[^A-Za-z0-9_-]+","_",as.character(x))
  x <- gsub("^_+|_+$","",x)
  ifelse(nzchar(x),x,"unnamed")
}

.ip_write_figure <- function(stem, draw, width=6, height=5) {
  dir.create(dirname(stem),recursive=TRUE,showWarnings=FALSE)
  paths <- paste0(stem,c(".pdf",".png"))
  for (i in seq_along(paths)) {
    if (i==1L) grDevices::pdf(paths[i],width=width,height=height,useDingbats=FALSE)
    else grDevices::png(paths[i],width=width,height=height,units="in",res=160,
      type=if(capabilities("cairo")) "cairo" else getOption("bitmapType"))
    tryCatch(draw(),finally=grDevices::dev.off())
  }
  paths
}

.ip_palette <- function(n=256L) grDevices::colorRampPalette(c("#F7FBFF","#6BAED6","#08306B"))(n)

.ip_color_scale <- function(z, palette=.ip_palette()) {
  finite <- z[is.finite(z)]
  limits <- if(length(finite)) range(finite) else c(0,1)
  display <- limits
  if (limits[1L]==limits[2L]) {
    delta <- max(1,abs(limits[1L]))*0.01
    display <- limits+c(-delta,delta)
  }
  index <- floor((z-display[1L])/diff(display)*(length(palette)-1L))+1L
  index <- pmin(length(palette),pmax(1L,index))
  colors <- rep("#CFCFCF",length(z)); colors[is.finite(z)] <- palette[index[is.finite(z)]]
  list(colors=colors,limits=limits,display=display,palette=palette,undefined=any(!is.finite(z)),
       all_undefined=!length(finite))
}

.ip_draw_colorbar <- function(scale) {
  graphics::par(mar=c(4.2,0.1,0.7,3.7))
  graphics::plot.new(); graphics::plot.window(xlim=c(0,1),ylim=c(-0.16,1.04),xaxs="i",yaxs="i")
  if (!scale$all_undefined) {
    y <- seq(0,1,length.out=length(scale$palette)+1L)
    graphics::rect(0,y[-length(y)],0.30,y[-1L],col=scale$palette,border=NA)
    graphics::rect(0,0,0.30,1,border="#666666",lwd=0.45)
    ticks <- if(diff(scale$limits)==0) scale$limits[1L] else pretty(scale$limits,n=4L)
    ticks <- ticks[ticks>=scale$display[1L] & ticks<=scale$display[2L]]
    graphics::axis(4,at=(ticks-scale$display[1L])/diff(scale$display),
      labels=format(ticks,digits=4,trim=TRUE),pos=0.30,las=1,cex.axis=0.72,lwd=0,lwd.ticks=0.5,tck=-0.14)
  }
  if (scale$undefined) {
    graphics::rect(0,-0.14,0.30,-0.07,col="#CFCFCF",border="#666666",lwd=0.45)
    graphics::text(0.43,-0.105,"NA",adj=0,cex=0.7,xpd=NA)
  }
}

# One file pair per method / initialization / K / L / SHARP component.
# All supplied cells are drawn, including finite cells with eligible=FALSE.
# The red outline appears only on SHARP_sum and denotes the caller's selection
# by eligible summed SHARP score, never a reference-label metric.
ip_plot_scores <- function(grid, out_dir) {
  required <- c("method","init_group","K","L","kappa_X","kappa_Z",
    "SHARP_row","SHARP_col","SHARP_sum","eligible","selected")
  if (!is.data.frame(grid) || !all(required %in% names(grid)) || !nrow(grid))
    stop("grid must be a nonempty data frame with columns: ",paste(required,collapse=", "))
  if (anyNA(grid[c("method","init_group","K","L","kappa_X","kappa_Z")]) ||
      any(!is.finite(grid$kappa_X)) || any(!is.finite(grid$kappa_Z)))
    stop("Plot group and kappa identifiers must be finite and nonmissing.")
  numeric_cols <- c("K","L","kappa_X","kappa_Z","SHARP_row","SHARP_col","SHARP_sum")
  if (!all(vapply(grid[numeric_cols],is.numeric,logical(1L)))) stop("Score and grid coordinates must be numeric.")
  selected <- as.logical(grid$selected); eligible <- as.logical(grid$eligible)
  if(anyNA(selected) || anyNA(eligible) || any(selected & (!eligible | !is.finite(grid$SHARP_sum))))
    stop("selected and eligible must be nonmissing; selected cells need finite eligible SHARP_sum.")
  grid$selected <- selected; grid$eligible <- eligible
  groups <- unique(grid[c("method","init_group","K","L")])
  paths <- character()
  for (i in seq_len(nrow(groups))) {
    g <- groups[i,,drop=FALSE]
    sub <- grid[grid$method==g$method & grid$init_group==g$init_group & grid$K==g$K & grid$L==g$L,,drop=FALSE]
    if(anyDuplicated(sub[c("kappa_X","kappa_Z")])) stop("Duplicate cells in a SHARP plot group.")
    if(sum(sub$selected)>1L) stop("At most one selected cell is allowed per plot group.")
    xs <- sort(unique(sub$kappa_Z)); ys <- sort(unique(sub$kappa_X))
    xx <- match(sub$kappa_Z,xs); yy <- match(sub$kappa_X,ys)
    stem <- paste("IndianPines","gaussian",.ip_safe_name(g$method),paste0("K",g$K),
      paste0("L",g$L),.ip_safe_name(g$init_group),sep="_")
    for (component in c("SHARP_row","SHARP_col","SHARP_sum")) {
      values <- rep(NA_real_,length(xs)*length(ys))
      location <- (yy-1L)*length(xs)+xx; values[location] <- sub[[component]]
      scale <- .ip_color_scale(values)
      draw <- function() {
        graphics::layout(matrix(c(1L,2L),1L),widths=c(1,0.23))
        graphics::par(mar=c(4.2,4.3,0.7,0.25),mgp=c(2.4,0.65,0))
        graphics::plot.new()
        graphics::plot.window(xlim=c(0.5,length(xs)+0.5),ylim=c(0.5,length(ys)+0.5),xaxs="i",yaxs="i",asp=1)
        xc <- rep(seq_along(xs),times=length(ys)); yc <- rep(seq_along(ys),each=length(xs))
        graphics::rect(xc-0.5,yc-0.5,xc+0.5,yc+0.5,col=scale$colors,border="white",lwd=0.6)
        graphics::axis(1,at=seq_along(xs),labels=format(xs,trim=TRUE),cex.axis=0.85,tck=-0.02)
        graphics::axis(2,at=seq_along(ys),labels=format(ys,trim=TRUE),las=1,cex.axis=0.85,tck=-0.02)
        graphics::mtext(expression(kappa[Z]),side=1,line=2.5)
        graphics::mtext(expression(kappa[X]),side=2,line=2.7)
        graphics::box(lwd=0.6)
        if(component=="SHARP_sum" && any(sub$selected)) {
          j <- which(sub$selected)
          graphics::rect(xx[j]-0.47,yy[j]-0.47,xx[j]+0.47,yy[j]+0.47,border="#D7191C",lwd=2.1)
        }
        .ip_draw_colorbar(scale)
      }
      paths <- c(paths,.ip_write_figure(file.path(out_dir,paste(stem,component,sep="_")),draw))
    }
  }
  invisible(paths)
}

# Pass only the best-objective retained final fit to this function. It does no
# run selection. Reference matching changes displayed colors only: every fitted
# pixel is plotted, including all pixels whose reference value is zero.
ip_plot_final <- function(fit, d, out_dir) {
  row_labels <- fit$row_labels; col_labels <- fit$col_labels
  K <- if(!is.null(fit$K)) as.integer(fit$K) else as.integer(d$K)
  L <- if(!is.null(fit$L)) as.integer(fit$L) else as.integer(d$L)
  if(is.null(row_labels) || length(row_labels)!=length(d$truth) || anyNA(row_labels) ||
     any(row_labels<1 | row_labels>K | row_labels!=floor(row_labels)))
    stop("The supplied final fit must have one valid row label for every scene pixel.")
  if(is.null(col_labels) || length(col_labels)!=ncol(d$Y) || anyNA(col_labels) ||
     any(col_labels<1 | col_labels>L | col_labels!=floor(col_labels)))
    stop("The supplied final fit must have one valid column label per retained band.")
  coords <- as.matrix(d$coords)
  if(nrow(coords)!=length(row_labels) || ncol(coords)!=2L || anyNA(coords) || any(coords<1) ||
     any(coords!=floor(coords)) || anyDuplicated(data.frame(coords))) stop("Invalid pixel coordinates.")
  H <- max(coords[,1L]); W <- max(coords[,2L])
  matched <- .ip_label_match(row_labels,d$truth,K)
  palette <- grDevices::hcl.colors(K,"Dynamic")
  column_palette <- grDevices::hcl.colors(L,"Dark 3")
  method <- if(!is.null(fit$method)) fit$method else "fit"
  initial <- if(!is.null(fit$init_group)) fit$init_group else "final"
  stem <- paste("IndianPines","gaussian",.ip_safe_name(method),paste0("K",K),paste0("L",L),
    .ip_safe_name(initial),"best_objective",sep="_")
  paths <- character()
  map_plot <- function(values, colors, breaks) function() {
    m <- matrix(NA_real_,H,W); m[coords] <- values
    graphics::par(mar=c(4.1,4.2,0.7,0.7),mgp=c(2.5,0.7,0))
    graphics::image(seq_len(W),seq_len(H),t(m[H:1L,,drop=FALSE]),col=colors,
      breaks=breaks,useRaster=TRUE,axes=FALSE,xlab="Image column",ylab="Image row",asp=1)
    graphics::axis(1); at <- pretty(c(1,H)); at <- at[at>=1 & at<=H]
    graphics::axis(2,at=H-at+1L,labels=at,las=1); graphics::box(lwd=0.6)
  }
  paths <- c(paths,.ip_write_figure(file.path(out_dir,paste0(stem,"_all_pixels_map")),
    map_plot(matched$assignment[row_labels],palette,seq(0.5,K+0.5))))
  paths <- c(paths,.ip_write_figure(file.path(out_dir,paste0(stem,"_reference_map")),
    map_plot(d$truth,c("#CFCFCF",palette),seq(-0.5,K+0.5))))
  class_names <- if(length(d$class_names)==K) d$class_names else paste("Class",seq_len(K))
  draw_key <- function() {
    graphics::par(mar=c(0.5,0.5,0.5,0.5)); graphics::plot.new()
    graphics::legend("center",legend=c("0: Unannotated reference",paste(seq_len(K),class_names,sep=": ")),
      fill=c("#CFCFCF",palette),border=NA,bty="n",cex=0.8)
  }
  paths <- c(paths,.ip_write_figure(file.path(out_dir,paste0(stem,"_reference_color_key")),draw_key,width=5,height=6))
  draw_bands <- function() {
    graphics::par(mar=c(4.2,4.2,0.7,0.7),mgp=c(2.5,0.7,0))
    band <- seq_along(col_labels)
    graphics::plot(band,col_labels,type="s",col="#909090",lwd=0.7,
      xlim=c(0.5,length(band)+0.5),ylim=c(0.5,L+0.5),xlab="Retained band",ylab="Column group",yaxt="n")
    graphics::points(band,col_labels,pch=15,col=column_palette[col_labels],cex=0.6)
    graphics::axis(2,at=seq_len(L),las=1)
  }
  paths <- c(paths,.ip_write_figure(file.path(out_dir,paste0(stem,"_band_sequence")),draw_bands,width=7,height=3.5))
  mu <- fit$theta$mu
  if(is.matrix(mu) && identical(dim(mu),c(K,L))) {
    pal <- grDevices::colorRampPalette(c("#2166AC","#F7F7F7","#B2182B"))(256L)
    scale <- .ip_color_scale(as.vector(t(mu)),pal)
    draw_blocks <- function() {
      graphics::layout(matrix(c(1L,2L),1L),widths=c(1,0.23))
      graphics::par(mar=c(4.2,4.2,0.7,0.25),mgp=c(2.5,0.7,0))
      graphics::plot.new(); graphics::plot.window(xlim=c(0.5,L+0.5),ylim=c(0.5,K+0.5),xaxs="i",yaxs="i")
      x <- rep(seq_len(L),times=K); y <- rep(seq_len(K),each=L)
      graphics::rect(x-0.5,y-0.5,x+0.5,y+0.5,col=scale$colors,border="white",lwd=0.4)
      graphics::axis(1,at=seq_len(L)); graphics::axis(2,at=seq_len(K),las=1,cex.axis=0.7)
      graphics::mtext("Column group",side=1,line=2.5); graphics::mtext("Row group",side=2,line=2.7)
      graphics::box(lwd=0.6); .ip_draw_colorbar(scale)
    }
    paths <- c(paths,.ip_write_figure(file.path(out_dir,paste0(stem,"_block_mean")),draw_blocks))
  }
  utils::write.csv(data.frame(row_group=seq_len(K),reference_color_label=matched$assignment,
    reference_class=class_names[matched$assignment]),file.path(out_dir,paste0(stem,"_color_mapping.csv")),row.names=FALSE)
  utils::write.csv(data.frame(retained_band=seq_along(col_labels),column_group=col_labels),
    file.path(out_dir,paste0(stem,"_band_groups.csv")),row.names=FALSE)
  invisible(paths)
}
