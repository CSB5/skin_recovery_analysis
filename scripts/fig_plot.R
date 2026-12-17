# fig_plot.R -------------------------------------------------------------------
# Helpers for saving figures and exporting editable PowerPoint slides.
# Requires figsfoldername and editablepptfname (defined in the Rmd setup chunk).
# ------------------------------------------------------------------------------

figfolder <- figsfoldername
pptfolder <- editablepptfname

# ---- Saving figures ----------------------------------------------------------

# Save one ggplot object to the figures folder (size in cm)
template_to_save <- function(ggobject, fname, width, height) {
  ggsave(
    here(figsfoldername, fname),
    plot = ggobject,
    width = width,
    height = height,
    units = "cm",
    limitsize = FALSE
  )
}

# Save a list of ggplot objects as numbered PNGs in figs/<site>/
template_to_save_sepggplot <- function(plot_names, width, height, site) {
  dir.create(here(figfolder, site), showWarnings = FALSE)

  for (i in seq_along(plot_names)) {
    cowplot::save_plot(
      here(figfolder, site, paste0(i, ".png")),
      plot_names[[i]],
      base_width = width,
      base_height = height,
      dpi = 600
    )
  }
}

# ---- Editable PowerPoint export ----------------------------------------------

# Save one ggplot as an editable (vector) object on a single slide
makeedtiableppt <- function(imgobj, fname, width, height) {
  p_dml <- rvg::dml(ggobj = imgobj)

  officer::read_pptx() %>%
    officer::add_slide() %>%
    officer::ph_with(p_dml, officer::ph_location(width = width, height = height)) %>%
    base::print(target = here(pptfolder, fname))
}

create_dml <- function(plot) {
  rvg::dml(ggobj = plot)
}

# Append one slide to an existing .pptx (or create it if it does not exist)
create_pptx <- function(plot, path, width = width, height = height) {
  if (!file.exists(path)) {
    out <- officer::read_pptx()
  } else {
    out <- officer::read_pptx(path)
  }

  out %>%
    officer::add_slide() %>%
    officer::ph_with(plot, location = officer::ph_location(width = width, height = height)) %>%
    base::print(target = path)
}

# Save a list of ggplots as editable objects, one slide each, in one .pptx
makeedtiableppt_manyobj <- function(imgobjlist, fname, width, height) {
  pics_dml <- purrr::map(imgobjlist, create_dml)

  purrr::map(
    pics_dml,
    create_pptx,
    width = width,
    height = height,
    path = here(pptfolder, fname)
  )
}
