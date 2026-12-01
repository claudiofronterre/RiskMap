# Add the distance to the coast to liberia.
#
# coast_km is the distance in kilometres from each village to the nearest
# line of the Natural Earth 1:10 million coastline, which is in the public
# domain. The distance is computed in longitude and latitude on the sphere
# (s2), to the whole world coastline. Cropping the coastline to Liberia would
# change some distances by up to 6 km, because the nearest sea can be across
# a border.
#
# Run from the root of the package, as in
#   Rscript data-raw/liberia.R
# The coastline is downloaded with rnaturalearth, unless the environment
# variable NE_COASTLINE names an .rds file with a copy of it. The script also
# drops the attributes left on liberia by readr when it was first read.
# Running it again on its own output changes nothing.

library(sf)

load("data/liberia.rda")

coastline_file <- Sys.getenv("NE_COASTLINE")
if (nzchar(coastline_file)) {
  coastline <- readRDS(coastline_file)
} else {
  coastline <- rnaturalearth::ne_download(scale = 10, type = "coastline",
                                          category = "physical",
                                          returnclass = "sf")
}

villages <- st_as_sf(liberia, coords = c("long", "lat"), crs = 4326)
nearest <- st_nearest_feature(villages, coastline)
liberia$coast_km <- as.numeric(st_distance(villages, coastline[nearest, ],
                                           by_element = TRUE)) / 1000

attr(liberia, "spec") <- NULL
attr(liberia, "problems") <- NULL

save(liberia, file = "data/liberia.rda", compress = "bzip2")
