## Preparation of the demonstration datasets shipped with spatML.
## Run from the package root with: Rscript data-raw/prepare_data.R
library(sf)

## 1. North Carolina SIDS (areal data) -------------------------------------
nc <- st_read(system.file("shape/nc.shp", package = "sf"), quiet = TRUE)
nc <- st_transform(nc, 32119)  # NAD83 / North Carolina (metres)
nc_sids <- nc[, c("NAME", "FIPS", "BIR74", "SID74", "NWBIR74",
                  "BIR79", "SID79", "NWBIR79")]
names(nc_sids)[1:2] <- c("name", "fips")
nc_sids$nwprop74 <- nc_sids$NWBIR74 / nc_sids$BIR74
nc_sids$nwprop79 <- nc_sids$NWBIR79 / nc_sids$BIR79
nc_sids <- nc_sids[, c("name", "fips", "BIR74", "SID74", "NWBIR74", "nwprop74",
                       "BIR79", "SID79", "NWBIR79", "nwprop79", "geometry")]
row.names(nc_sids) <- NULL

## 2. Meuse river floodplain soil (geostatistical data) ---------------------
data("meuse", package = "sp", envir = environment())
data("meuse.grid", package = "sp", envir = environment())
meuse_soil <- st_as_sf(meuse, coords = c("x", "y"), crs = 28992, remove = FALSE)
meuse_soil <- meuse_soil[, c("x", "y", "cadmium", "copper", "lead", "zinc",
                             "elev", "dist", "om", "ffreq", "soil", "lime",
                             "landuse", "dist.m", "geometry")]
names(meuse_soil)[names(meuse_soil) == "dist.m"] <- "dist_m"
row.names(meuse_soil) <- NULL
meuse_grid <- st_as_sf(meuse.grid, coords = c("x", "y"), crs = 28992,
                       remove = FALSE)
meuse_grid <- meuse_grid[, c("x", "y", "dist", "ffreq", "soil", "geometry")]
row.names(meuse_grid) <- NULL

## 3. California redwood saplings (point pattern) ---------------------------
data("redwood", package = "spatstat.data", envir = environment())
redwood_saplings <- data.frame(x = redwood$x, y = redwood$y + 1)

save(nc_sids, file = "data/nc_sids.rda", compress = "xz")
save(meuse_soil, file = "data/meuse_soil.rda", compress = "xz")
save(meuse_grid, file = "data/meuse_grid.rda", compress = "xz")
save(redwood_saplings, file = "data/redwood_saplings.rda", compress = "xz")
