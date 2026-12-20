# Run from the package root. The Nano Banana concept and field edit are
# described in bananarama.yaml. The print master combines the original
# monogram and grids with the gold points from the edit.
library(magick)
dir.create("dist/logo", recursive = TRUE, showWarnings = FALSE)
master <- "pkgdown/logo/sticker.png"
logo <- image_read(master)
stopifnot(file.copy(master, "dist/isobandf-hex.png", overwrite = TRUE))
image_write(image_resize(logo, "x320"), "dist/logo/preview.png", format = "png")
small <- image_quantize(image_resize(logo, "x960"), colorspace = "sRGB", dither = FALSE)
image_write(small, "man/figures/logo.png", density = "480x480", format = "png")

# Build the icons referenced by pkgdown locally from the same logo.
dir.create("pkgdown/favicon", showWarnings = FALSE)
icon <- function(size) {
  image_extent(image_resize(logo, paste0("x", size)), sprintf("%dx%d", size, size))
}
for (size in c(96, 192, 512)) {
  path <- sprintf("pkgdown/favicon/favicon-%dx%d.png", size, size)
  image_write(image_quantize(icon(size), colorspace = "sRGB", dither = FALSE),
              path, format = "png")
}
image_write(image_background(icon(180), "white", flatten = TRUE),
            "pkgdown/favicon/apple-touch-icon.png", format = "png")
image_write(image_join(lapply(c(16, 32, 48), icon)), "pkgdown/favicon/favicon.ico",
            format = "ico")
png <- openssl::base64_encode(readBin("pkgdown/favicon/favicon-192x192.png", "raw", 1e6))
writeLines(c('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 192 192">',
             sprintf('<image width="192" height="192" href="data:image/png;base64,%s"/>', png),
             '</svg>'), "pkgdown/favicon/favicon.svg")
