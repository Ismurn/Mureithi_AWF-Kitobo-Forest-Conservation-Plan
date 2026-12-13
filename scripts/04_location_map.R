# 04_location_map.R  —  Where is Kitobo Forest?
# A three-step locator map for readers who do not know the forest: Kenya and its 47 counties,
# Taita-Taveta County with its constituencies, and the forest's ward with Taveta town and the Tanzanian border.
# Boundaries: GADM 4.1 (free for non-commercial use; the data are not redistributed in this repository).
# Neighbouring countries: Natural Earth. Protected areas: the WDPA layer in dir_kenya.
# Prereq: 01_boundary.R (forest polygon).
source("scripts/00_setup.R")
pacman::p_load(geodata, rnaturalearth, rnaturalearthdata, ggspatial)

# 4a. Forest, national, county, constituency and ward boundaries
Kitobo.Forest <- st_read(file.path(dir_proc, "kitobo_forest.gpkg"), quiet = TRUE) %>% st_transform(crs_utm)
# geodata downloads GADM into dir_gadm the first time (about 25 MB) and reads it from there afterwards.
Kenya                <- st_as_sf(geodata::gadm("KEN", level = 0, path = dir_gadm))
Kenya.Counties       <- st_as_sf(geodata::gadm("KEN", level = 1, path = dir_gadm))
Kenya.Constituencies <- st_as_sf(geodata::gadm("KEN", level = 2, path = dir_gadm))
Kenya.Wards          <- st_as_sf(geodata::gadm("KEN", level = 3, path = dir_gadm))

# 4b. Which county, constituency and ward hold the forest?
centre_utm <- st_point_on_surface(st_geometry(Kitobo.Forest))
centre     <- st_as_sf(st_transform(centre_utm, crs_geo))
lon <- st_coordinates(centre)[1]
lat <- st_coordinates(centre)[2]
Kitobo.County <- Kenya.Counties[lengths(st_intersects(Kenya.Counties, centre)) > 0, ]
stopifnot(nrow(Kitobo.County) == 1)
county_label          <- sub("^Taita Taveta$", "Taita-Taveta", Kitobo.County$NAME_1)
County.Constituencies <- Kenya.Constituencies[Kenya.Constituencies$GID_1 == Kitobo.County$GID_1, ]
County.Wards          <- Kenya.Wards[Kenya.Wards$GID_1 == Kitobo.County$GID_1, ]
# The ward holding the largest share of the forest; its constituency comes with it.
wards_utm  <- st_make_valid(st_transform(County.Wards, crs_utm))
ward_share <- vapply(seq_len(nrow(wards_utm)), function(i)
  area_ha(suppressWarnings(st_intersection(st_geometry(Kitobo.Forest), st_geometry(wards_utm)[i]))), 0) / area_ha(Kitobo.Forest)
Kitobo.Ward        <- County.Wards[which.max(ward_share), ]
ward_label         <- Kitobo.Ward$NAME_3
constituency_label <- Kitobo.Ward$NAME_2

# 4c. Where it sits: distances and sizes
# Town centres are approximate and only for orientation.
towns <- tibble(name = c("Nairobi", "Mombasa", "Voi", "Wundanyi", "Taveta"),
                lon  = c(36.817, 39.668, 38.556, 38.366, 37.677),
                lat  = c(-1.286, -4.043, -3.396, -3.396, -3.398))
towns_utm <- st_transform(st_as_sf(towns, coords = c("lon", "lat"), crs = crs_geo), crs_utm)
town_xy   <- function(nm) st_coordinates(towns_utm[towns_utm$name == nm, ])
km_from   <- function(nm) sqrt(sum((st_coordinates(centre_utm) - town_xy(nm))^2)) / 1000
compass   <- function(nm) {                                   # direction of the forest as seen from a town
  d <- st_coordinates(centre_utm) - town_xy(nm)
  points16 <- c("north", "north-north-east", "north-east", "east-north-east", "east", "east-south-east",
                "south-east", "south-south-east", "south", "south-south-west", "south-west",
                "west-south-west", "west", "west-north-west", "north-west", "north-north-west")
  points16[round(((atan2(d[1], d[2]) * 180 / pi) %% 360) / 22.5) %% 16 + 1]
}
county_utm <- st_transform(Kitobo.County, crs_utm)
box        <- st_bbox(Kitobo.Forest)
location <- tibble(
  county = county_label, constituency = constituency_label, ward = ward_label, lon = lon, lat = lat,
  ward_share_pct   = 100 * max(ward_share),
  ward_km2         = area_ha(st_transform(Kitobo.Ward, crs_utm)) / 100,
  km_to_taveta     = km_from("Taveta"),
  km_from_nairobi  = km_from("Nairobi"), dir_from_nairobi = compass("Nairobi"),
  km_from_mombasa  = km_from("Mombasa"), dir_from_mombasa = compass("Mombasa"),
  km_to_tanzania   = as.numeric(min(st_distance(Kitobo.Forest, st_boundary(st_transform(Kenya, crs_utm))))) / 1000,
  county_km2       = area_ha(county_utm) / 100,
  forest_share_pct = 100 * area_ha(Kitobo.Forest) / area_ha(county_utm),
  forest_ew_km     = unname(box["xmax"] - box["xmin"]) / 1000,
  forest_ns_km     = unname(box["ymax"] - box["ymin"]) / 1000,
  protected_share_pct = NA_real_)     # share of the county that is protected, filled in by 4d

# 4d. Context layers: neighbouring countries and the county's protected areas
africa  <- rnaturalearth::ne_countries(scale = 50, continent = "Africa", returnclass = "sf")
pa_file <- file.path(dir_kenya, "kenya_terrestrial_protected_areas_wgs84.shp")
Kitobo.PAs <- NULL
if (file.exists(pa_file)) {
  Kitobo.PAs <- st_read(pa_file, quiet = TRUE) %>% st_transform(crs_utm) %>% st_make_valid() %>% select(NAME)
  Kitobo.PAs <- suppressWarnings(st_intersection(Kitobo.PAs, st_geometry(county_utm))) %>%
    group_by(NAME) %>% summarise(.groups = "drop")
  Kitobo.PAs$km2 <- as.numeric(st_area(Kitobo.PAs)) / 1e6
  pa_labels <- Kitobo.PAs %>% slice_max(km2, n = 2)
  pa_labels <- st_as_sf(tibble(name = sub(" ", "\n", pa_labels$NAME)),
                        geometry = st_point_on_surface(st_geometry(pa_labels))) %>% st_transform(crs_geo)
  pa_labels <- bind_cols(st_drop_geometry(pa_labels), as_tibble(st_coordinates(pa_labels)))
  # Union first, so that overlapping sanctuaries are not counted twice.
  location$protected_share_pct <- 100 * as.numeric(st_area(st_union(Kitobo.PAs))) / 1e6 / location$county_km2
} else message("NOTE: ", pa_file, " not found; the map is drawn without protected areas.")
readr::write_csv(location, file.path(dir_tab, "04_location_facts.csv"))
print(location, width = Inf)

# 4e. The static map: Kenya -> county and constituencies -> the forest's ward
ink <- "#191919"; ink2 <- "#666666"
col_forest <- "#257de0"; col_county <- "#f47230"; col_pa <- "#00b894"   # a colour-blind-safe set of three
county_tint <- "#fde3d3"; ward_tint <- "#fbcdb0"; land_kenya <- "#f7f7f7"; land_other <- "#e4e4e4"
line_admin <- "#bdbdbd"; line_unit <- "#6b6b6b"; sea <- "#e8f1fb"
panel <- function(background) theme_void(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 10.5, colour = ink, margin = margin(b = 2)),
        plot.subtitle = element_text(size = 8, colour = ink2, margin = margin(b = 4)),
        plot.margin = margin(3, 3, 6, 3),
        panel.background = element_rect(fill = background, colour = NA),
        panel.border = element_rect(fill = NA, colour = "#8c8c8c", linewidth = 0.4))
say <- function(x, y, label, size = 2.9, colour = ink2, face = "plain", ...)
  annotate("text", x = x, y = y, label = label, size = size, colour = colour, fontface = face, lineheight = 0.9, ...)
# Where to write a polygon's name: a point guaranteed to lie inside it, as lon/lat.
label_at <- function(x) as_tibble(st_coordinates(st_transform(st_point_on_surface(st_geometry(st_transform(x, crs_utm))), crs_geo)))

# Panel 3 shows the whole of the forest's ward and Taveta town, about 4 units wide for 3.2 tall.
taveta <- filter(towns, name == "Taveta")
ward_box <- st_bbox(st_transform(Kitobo.Ward, crs_geo))
xr <- range(ward_box[["xmin"]], ward_box[["xmax"]], taveta$lon) + c(-0.015, 0.015)
yr <- range(ward_box[["ymin"]], ward_box[["ymax"]], taveta$lat) + c(-0.015, 0.015)
if (diff(yr) / diff(xr) > 0.8) xr <- mean(xr) + c(-0.5, 0.5) * diff(yr) / 0.8 else yr <- mean(yr) + c(-0.4, 0.4) * diff(xr)
win <- c(xmin = xr[1], xmax = xr[2], ymin = yr[1], ymax = yr[2])

kenya_panel <- ggplot() +
  geom_sf(data = africa, fill = land_other, colour = "white", linewidth = 0.3) +
  geom_sf(data = Kenya.Counties, fill = land_kenya, colour = line_admin, linewidth = 0.2) +
  geom_sf(data = Kitobo.County, fill = county_tint, colour = col_county, linewidth = 0.8) +
  geom_sf(data = Kenya, fill = NA, colour = ink2, linewidth = 0.4) +
  annotate("segment", x = 36.75, y = -4.45, xend = lon - 0.08, yend = lat - 0.08, colour = ink, linewidth = 0.3) +
  geom_sf(data = centre, shape = 23, size = 3.2, fill = col_forest, colour = "white", stroke = 0.9) +
  geom_point(data = filter(towns, name %in% c("Nairobi", "Mombasa")), aes(lon, lat), size = 1.5, colour = ink) +
  say(36.98, -1.29, "Nairobi", colour = ink, hjust = 0) +
  say(39.85, -4.15, "Mombasa", colour = ink, hjust = 0) +
  say(36.2, -4.65, "Kitobo Forest", size = 3.2, colour = ink, face = "bold") +
  say(38.45, -3.5, paste0(county_label, "\nCounty"), colour = ink, face = "bold") +
  say(c(35.3, 33.9, 38.7, 41.65, 34.25), c(-3.1, 1.9, 5.15, 1.6, 5.15),
      c("TANZANIA", "UGANDA", "ETHIOPIA", "SOMALIA", "SOUTH\nSUDAN"), size = 2.6) +
  say(41.1, -3.6, "Indian\nOcean", face = "italic") +
  coord_sf(xlim = c(33.3, 42.4), ylim = c(-5.3, 5.6), expand = FALSE) +
  labs(title = "1. Kenya and its 47 counties") + panel(sea)

county_box <- st_bbox(Kitobo.County)
constituency_labels <- bind_cols(tibble(name = toupper(County.Constituencies$NAME_2)), label_at(County.Constituencies)) %>%
  mutate(X = case_when(name == "TAVETA" ~ 37.98, name == "WUNDANYI" ~ X + 0.02, TRUE ~ X),   # clear of the park
         Y = case_when(name == "TAVETA" ~ -3.72, name == "VOI" ~ Y - 0.08, TRUE ~ Y))        # names and borders
county_panel <- ggplot() +
  geom_sf(data = Kenya.Counties, fill = land_kenya, colour = line_admin, linewidth = 0.3) +
  geom_sf(data = Kitobo.County, fill = county_tint, colour = NA)
if (!is.null(Kitobo.PAs))
  county_panel <- county_panel +
    geom_sf(data = Kitobo.PAs, fill = col_pa, alpha = 0.28, colour = col_pa, linewidth = 0.3) +
    geom_text(data = pa_labels, aes(X, Y, label = name), size = 2.4, colour = ink2, fontface = "italic", lineheight = 0.9)
county_panel <- county_panel +
  geom_sf(data = County.Constituencies, fill = NA, colour = line_unit, linewidth = 0.4, linetype = "42") +
  geom_sf(data = Kitobo.County, fill = NA, colour = col_county, linewidth = 0.8) +
  geom_sf(data = Kenya, fill = NA, colour = ink2, linewidth = 0.5) +
  geom_text(data = constituency_labels, aes(X, Y, label = name), size = 2.7, colour = ink, fontface = "bold") +
  annotate("rect", xmin = win[["xmin"]], xmax = win[["xmax"]], ymin = win[["ymin"]], ymax = win[["ymax"]],
           fill = NA, colour = ink, linewidth = 0.35) +
  geom_sf(data = centre, shape = 23, size = 2.8, fill = col_forest, colour = "white", stroke = 0.8) +
  say(lon + 0.02, win[["ymin"]] - 0.11, "Kitobo\nForest", colour = ink, face = "bold") +
  say(37.95, -3.98, "TANZANIA", size = 2.6) +
  coord_sf(xlim = c(county_box[["xmin"]] - 0.2, county_box[["xmax"]] + 0.08),
           ylim = c(county_box[["ymin"]] - 0.08, county_box[["ymax"]] + 0.08), expand = FALSE) +
  labs(title = paste0("2. ", county_label, " County"),
       subtitle = "Constituencies (dashed) and protected areas (green)") + panel(land_other)

# Names for the wards that fill a visible part of panel 3, and for the land across the border.
view_utm <- st_transform(st_as_sfc(st_bbox(win, crs = st_crs(crs_geo))), crs_utm)
wards_in_view <- suppressWarnings(st_intersection(wards_utm, view_utm))
wards_in_view <- wards_in_view[as.numeric(st_area(wards_in_view)) > 0.04 * as.numeric(st_area(view_utm)), ]
ward_labels <- bind_cols(tibble(name = toupper(wards_in_view$NAME_3), own = wards_in_view$NAME_3 == ward_label),
                         label_at(wards_in_view))
ward_labels$name[ward_labels$own] <- paste(ward_labels$name[ward_labels$own], "WARD")
# The forest's own ward is named below the forest, where the label does not cover it.
ward_labels$X[ward_labels$own] <- lon + 0.22 * diff(xr)
ward_labels$Y[ward_labels$own] <- lat - 0.2 * diff(yr)
abroad <- suppressWarnings(st_difference(view_utm, st_union(st_geometry(st_transform(Kenya, crs_utm)))))
abroad <- st_cast(abroad, "POLYGON")
abroad_label <- label_at(abroad[which.max(st_area(abroad))])

forest_panel <- ggplot() +
  geom_sf(data = Kitobo.County, fill = county_tint, colour = NA) +
  geom_sf(data = Kitobo.Ward, fill = ward_tint, colour = NA) +
  geom_sf(data = County.Wards, fill = NA, colour = line_unit, linewidth = 0.4, linetype = "42") +
  geom_sf(data = Kenya, fill = NA, colour = ink, linewidth = 0.6) +
  geom_sf(data = st_transform(Kitobo.Forest, crs_geo), fill = col_forest, alpha = 0.45, colour = col_forest, linewidth = 0.6) +
  geom_text(data = ward_labels, aes(X, Y, label = name, colour = own, fontface = ifelse(own, "bold", "plain")),
            size = 2.7, show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = ink2, `TRUE` = ink)) +
  geom_point(data = taveta, aes(lon, lat), size = 2, colour = ink) +
  say(taveta$lon, taveta$lat - 0.05 * diff(yr), "Taveta town", colour = ink) +
  say(lon + 0.014, lat, "Kitobo Forest", size = 3.1, colour = ink, face = "bold", hjust = 0) +
  say(abroad_label$X, abroad_label$Y, "TANZANIA", size = 2.8) +
  ggspatial::annotation_scale(location = "bl", width_hint = 0.25, height = unit(0.15, "cm"), text_cex = 0.7) +
  ggspatial::annotation_north_arrow(location = "tl", height = unit(0.8, "cm"), width = unit(0.6, "cm"),
                                    style = ggspatial::north_arrow_minimal(text_size = 8)) +
  coord_sf(xlim = win[c("xmin", "xmax")], ylim = win[c("ymin", "ymax")], expand = FALSE) +
  labs(title = paste0("3. ", ward_label, " ward, ", constituency_label), subtitle = "Wards (dashed)") +
  panel(land_other)

location_map <- kenya_panel + (county_panel / forest_panel) + plot_layout(widths = c(1.28, 1)) +
  plot_annotation(
    title    = "Where is Kitobo Forest?",
    subtitle = paste0(ward_label, " ward, ", constituency_label, " constituency, ", county_label, " County, about ",
                      round(location$km_to_tanzania), " km from the Tanzanian border"),
    caption  = "Boundaries: GADM 4.1 (gadm.org). Neighbouring countries: Natural Earth. Protected areas: WDPA (UNEP-WCMC and IUCN). Town positions are approximate.",
    theme    = theme(plot.title = element_text(face = "bold", size = 15, colour = ink),
                     plot.subtitle = element_text(size = 11, colour = ink2),
                     plot.caption = element_text(size = 7.5, colour = ink2)))
ggsave(file.path(dir_fig, "04_location_map.png"), location_map, width = 10, height = 8, dpi = 300, bg = "white")

# 4f. Interactive version: zoom from the whole country down to the forest on satellite imagery
# Boundaries are simplified (to about 200 m) for this version only, to keep the HTML file small.
simple  <- function(x) st_simplify(st_transform(x, crs_utm), dTolerance = 200, preserveTopology = TRUE)
loc_map <- tm_shape(simple(Kenya.Counties)) + tm_polygons(fill_alpha = 0, col = "grey40", lwd = 0.8, id = "NAME_1") +
  tm_shape(simple(County.Wards)) + tm_polygons(fill_alpha = 0, col = "grey60", lwd = 0.7, id = "NAME_3") +
  tm_shape(simple(Kitobo.County)) + tm_borders(col = col_county, lwd = 2.5) +
  tm_shape(Kitobo.Forest) + tm_polygons(fill = col_forest, fill_alpha = 0.35, col = col_forest, lwd = 2) +
  tm_shape(centre) + tm_dots(size = 0.7, fill = col_forest) +
  tm_title(paste0("Kitobo Forest: ", ward_label, " ward, ", constituency_label, ", ", county_label, " County")) +
  tm_basemap(server = basemaps)
if (interactive()) print(loc_map)   # shows it in the RStudio Viewer; printing under Rscript would leave an Rplots.pdf
save_map(loc_map, file.path(dir_fig, "04_location_map.html"))

message("Location map saved | ", ward_label, " ward, ", constituency_label, " constituency, ", county_label,
        " County | forest ", round(location$km_to_taveta, 1), " km from Taveta town, ",
        round(location$km_to_tanzania, 1), " km from the Tanzanian border")
