# Shared input keys, score colors, and rendering for the Cora and Indian Pines SHARP heatmaps.

shs_path <- function(x, root) {
  ifelse(grepl("^([A-Za-z]:|/|\\\\)", x), x, file.path(root, x))
}

shs_key <- function(d, grid=TRUE) {
  fields <- c("dataset", "family", "method", "init_group", "K", "L")
  if (grid) fields <- c(fields, "kappa_X", "kappa_Z")
  do.call(paste, c(d[,fields,drop=FALSE], sep="|"))
}

shs_bool <- function(x, name) {
  s <- toupper(as.character(x))
  if (anyNA(s) || any(!s %in% c("TRUE","FALSE","1","0"))) stop("Invalid saved flag: ", name)
  s %in% c("TRUE","1")
}

shs_palette <- function(cfg) grDevices::colorRampPalette(c(cfg$low_color,cfg$high_color),space="rgb")(256L)

shs_scale <- function(values) {
  z <- range(values[is.finite(values)])
  if (any(!is.finite(z))) return(c(0,1))
  if (z[1]==z[2]) z <- z+c(-1,1)*max(1,abs(z[1])*.025)
  z
}

shs_color <- function(v,limits,palette,na_color) {
  col <- rep(na_color,length(v));ok <- is.finite(v)
  j <- 1L+floor(pmax(0,pmin(1,(v[ok]-limits[1])/diff(limits)))*(length(palette)-1L))
  col[ok] <- palette[j];col
}

shs_cells <- function(tab) {
  xs <- sort(unique(tab$kappa_Z));ys<-sort(unique(tab$kappa_X))
  d <- expand.grid(kappa_Z=xs,kappa_X=ys)
  j <- match(paste(d$kappa_X,d$kappa_Z),paste(tab$kappa_X,tab$kappa_Z))
  d$score <- tab$SHARP_sum[j];d$eligible_sum <- tab$eligible_sum[j];d$selected_sum<-tab$selected_sum[j]
  d$x<-match(d$kappa_Z,xs);d$y<-match(d$kappa_X,ys)
  list(cells=d,xs=xs,ys=ys)
}

shs_draw <- function(g,cfg,palette,limits,set_layout=TRUE) {
  d <- g$cells;colors<-shs_color(d$score,limits,palette,cfg$na_color)
  if (set_layout) graphics::layout(matrix(1:2,nrow=1L),widths=c(5,1.25))
  graphics::par(mar=c(4.1,4.5,1.6,.4),family="sans",las=1,cex=1)
  graphics::plot.new();graphics::plot.window(xlim=c(.5,length(g$xs)+.5),ylim=c(.5,length(g$ys)+.5),xaxs="i",yaxs="i")
  graphics::rect(d$x-.5,d$y-.5,d$x+.5,d$y+.5,col=colors,border="white",lwd=1.1)
  graphics::axis(1,at=seq_along(g$xs),labels=g$xs,tck=-.015)
  graphics::axis(2,at=seq_along(g$ys),labels=g$ys,tck=-.015)
  graphics::mtext("kappa_Z",side=1,line=2.6,cex=1.03)
  graphics::mtext("kappa_X",side=2,line=3.1,las=0,cex=1.03)
  graphics::box(col="#666666")
  if (cfg$show_scores) {
    labels <- ifelse(is.finite(d$score),formatC(d$score,format="f",digits=cfg$digits),"NA")
    lightness <- as.numeric(c(.2126,.7152,.0722)%*%(grDevices::col2rgb(colors)/255))
    graphics::text(d$x,d$y,labels,col=ifelse(lightness<.48,"white","#17202A"),cex=cfg$text_cex)
  }
  if (cfg$highlight_selected) {
    hit<-which(d$selected_sum)
    graphics::rect(d$x[hit]-.47,d$y[hit]-.47,d$x[hit]+.47,d$y[hit]+.47,
                   border=cfg$selected_color,lwd=cfg$selected_lwd,col=NA)
  }
  # Thin, independent colorbar on EVERY panel. No overall plot title.
  graphics::par(mar=c(4.1,.7,1.6,2.5),family="sans",las=1,cex=1)
  graphics::plot.new();graphics::plot.window(xlim=c(0,1),ylim=limits,xaxs="i",yaxs="i")
  graphics::mtext("SHARP sum",side=3,line=.1,cex=.8,at=.42)
  left<-.05;right<-left+cfg$legend_bar_width
  graphics::rasterImage(as.raster(matrix(rev(palette),ncol=1L)),left,limits[1],right,limits[2],interpolate=TRUE)
  graphics::rect(left,limits[1],right,limits[2],col=NA,border="#777777",lwd=.6)
  ticks<-pretty(limits,n=5L);ticks<-ticks[ticks>=limits[1]&ticks<=limits[2]]
  if(length(ticks)<2L)ticks<-limits
  graphics::axis(4,pos=right,at=ticks,labels=format(ticks,trim=TRUE,scientific=FALSE),cex.axis=.8,tcl=-.25,mgp=c(0,.45,0))
  if(any(!is.finite(d$score))) {
    y<-limits[1]-.09*diff(limits)
    graphics::rect(left,y-.018*diff(limits),right,y+.018*diff(limits),col=cfg$na_color,border="#888888",xpd=NA)
    graphics::text(right+.08,y,"NA",adj=c(0,.5),cex=.75,xpd=NA)
  }
}

shs_device <- function(path,fmt,cfg,scale=1) {
  if(fmt=="pdf")grDevices::pdf(path,width=cfg$width*scale,height=cfg$height*scale,family="Helvetica",useDingbats=FALSE)
  else if(capabilities("cairo"))grDevices::png(path,width=cfg$width*scale,height=cfg$height*scale,units="in",res=cfg$dpi,type="cairo",bg="white")
  else grDevices::png(path,width=cfg$width*scale,height=cfg$height*scale,units="in",res=cfg$dpi,bg="white")
}
