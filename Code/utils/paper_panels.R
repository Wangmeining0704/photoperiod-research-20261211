# Export matching raster and vector multi-panel manuscript drafts.
save_manuscript <- function(plots, stem, ncol=2L, width=8.6, height=6.5) {
  save_panels(plots,paste0(stem,".png"),ncol=ncol,width=width,height=height)
  nr <- ceiling(length(plots)/ncol)
  if(capabilities("cairo")) {
    grDevices::cairo_pdf(paste0(stem,".pdf"),width=width,height=height)
  } else {
    grDevices::pdf(paste0(stem,".pdf"),width=width,height=height)
  }
  on.exit(grDevices::dev.off(),add=TRUE)
  grid::grid.newpage();grid::pushViewport(grid::viewport(layout=grid::grid.layout(nr,ncol)))
  for(i in seq_along(plots)){
    grid::pushViewport(grid::viewport(layout.pos.row=(i-1L)%/%ncol+1L,layout.pos.col=(i-1L)%%ncol+1L))
    grid::grid.draw(ggplotGrob(plots[[i]]));grid::popViewport()
  }
  grid::popViewport()
  invisible(stem)
}
