# Winnipeg contours, every half metre

**Live map: https://getun.stuckin.to/winnipeg-contours/**

A free, static, zoomable **half-metre contour map of the City of Winnipeg**, built
entirely from open data. No accounts and no server: one `index.html` plus PMTiles files.
It's the Winnipeg sibling of [Toronto contours](https://getun.stuckin.to/contours/).

- **Contours:** 0.5 m lines (from zoom 14), 1 m lines (from zoom 12), bold labelled 5 m lines
- **Hillshade:** 2 m multidirectional shading, exaggerated 6×, because Winnipeg is flat
- **Red River flood:** a slider that shades what a rising Red could reach, with buttons
  for the 2009, 1997, 1950 and 1826 crests
- **Bike route steepness:** the City cycling network coloured by grade (spoiler: 91 % is flat)
- **3D terrain:** tilted view at 5×, 10× or 20× height
- **Place search:** addresses and neighbourhoods, with the height read out in words
- **Frontend:** MapLibre GL JS + the `pmtiles` protocol, OpenFreeMap Positron basemap (no API key)

## Why half a metre?

Half of the land in the test area (Garbage Hill to the Forks) lies within 1.6 m of the
same height. Inside the city, ground runs from about 221 m (the Red River) to about 236 m
(the highest streets in the west), plus Garbage Hill at 256 m. With a line every metre,
you get the riverbanks, Garbage Hill and the underpasses, and almost nothing else. Every
half metre, the street grid, back lanes and old drainage show up. Every quarter metre was
too noisy even with heavy smoothing.

## Data sources and licence

| Data | Source | Licence |
|---|---|---|
| 1 m bare-earth DTM | NRCan High Resolution Digital Elevation Model (HRDEM), CanElevation Series, `hrdem-mosaic-1m` (tile `5_3`), read from the public bucket `s3://canelevation-dem` (ca-central-1) | [Open Government Licence – Canada](https://open.canada.ca/en/open-government-licence-canada) |
| City limit | City of Winnipeg Open Data, *City Limit* (`2nyq-f444`) | [Open Government Licence – Winnipeg](https://data.winnipeg.ca/open-data-licence) |
| Cycling network | City of Winnipeg Open Data, *Cycling Network* (`kjd9-dvf5`) | Open Government Licence |
| Place search | City of Winnipeg Open Data, *Addresses* (`cam2-ii3u`) | Open Government Licence – Winnipeg |
| River levels (flood text) | City of Winnipeg Open Data, *James Avenue River Levels* (`q8w3-jhjb`), and the City's [historical flood information](https://www.winnipeg.ca/services-programs/water-wastewater/drainage-flooding/historical-flood-information) | Open Government Licence – Winnipeg |
| Basemap | OpenFreeMap (OpenMapTiles schema, © OpenStreetMap contributors) | ODbL |

### What the elevation data is (checked 2026-12-12)

- **Lidar vintage:** effectively all of the city (471 of 472 km²) is the Manitoba
  **Red River 2020** lidar project (STAC date 2020-11-05). About 1 km² in the far northwest
  comes from the 2024 SE Manitoba (FHIMP/PICAI) project. The mosaic uses the most recent
  survey where they overlap.
- **Horizontal CRS:** the source is EPSG:3979; the pipeline works in **EPSG:3158**
  (NAD83(CSRS) / UTM zone 14N), which runs through Winnipeg.
- **Vertical datum:** **CGVD2013** orthometric heights in metres. City river levels use
  the James Avenue datum (0 ft is about 221.77 m on the older CGVD28 datum),
  so expect a few decimetres of difference from older city plans.
- **Rivers:** lidar gets no ground return from open water, so river surfaces are filled
  in. The pipeline masks them (see `water` below); the river level on the lidar day was
  about 1.2 ft at James Avenue.

## Rebuild from scratch (macOS)

```sh
brew install micromamba        # or use conda/mamba
make env                       # conda-forge: GDAL, tippecanoe, go-pmtiles, rasterio, scipy, scikit-image…
make test                      # ~1 min: Garbage Hill -> the Forks
make city                      # whole city: ~2 GB download, ~15 min
make terrain flood bike search
make site && make serve        # preview at http://localhost:8080
```

### Pipeline

1. **boundary:** the City Limit from Winnipeg Open Data, buffered by 100 m.
2. **fetch:** only the HRDEM COG blocks that touch the city (about 2 GB), warped to
   EPSG:3158 at 1 m.
3. **water:** at 4 m, a river pixel sits within 0.35 m of the lowest ground within 150 m,
   inside a valley at least 3.5 m deep; blobs under 2 ha are dropped. This finds the Red,
   the Assiniboine and the larger ponds (10 km²).
4. **smooth:** NaN-aware Gaussian blur, **sigma = 3 m** (`SIGMA=`), with rivers masked.
5. **contour:** `gdal_contour -i 0.5`; `elev` (metres, one decimal), `is_1m`, `is_5m`;
   0.5 m Douglas-Peucker; pieces under 6 m dropped.
6. **tiles:** one `contours` layer: 5 m from z10, 1 m from z12, 0.5 m from z14, max z16.
   29 MB.
7. **hillshade:** 2 m, `gdaldem hillshade -multidirectional -z 6`, WebP tiles. 24 MB.

## Red River flood

`make flood` (`python contours.py flood`) writes `site/data/flood.pmtiles` (3 MB). For
every spot (4 m grid) it stores how far the Red would have to rise above its November
2020 level before water could reach that spot over the ground:

1. the river surface is the lidar height of the Red River pixels (plus the bottom of the
   Assiniboine, which sits at the Red's level), carried out to every spot from its
   nearest river pixel;
2. height above the river = ground − that surface;
3. water only gets somewhere without crossing higher ground, so dikes and ridges hold it
   back. This is a "priority flood" (morphological reconstruction by erosion) seeded from
   the river.

It's stored as terrain-RGB, so the page shades any rise with a MapLibre `color-relief`
layer, live, as the slider moves. Rises are shown in metres and converted to feet at
James Avenue (1 m ≈ 3.28 ft, plus 1.2 ft on the lidar day). Crests from the City:
2009 22.6 ft, 1997 24.5 ft, 1950 30.3 ft and about 37 ft in 1826 (the last two before
the Floodway).

Result: a 1997-sized rise reaches 12 km² of land, mostly riverside parks and low banks;
a 1950-sized rise (9 m) reaches about 50 km².

**This is a picture of the terrain, not a flood map.** It uses the same rise all along the
river, ignores the Floodway, the sewers, the pumps and the temporary dikes, and treats the
upper Assiniboine (5 m higher than the Red) as dry ground unless the Red backs up to it.

The page only fetches the file when the **Red River flood** switch is on. Its link
parameter is the rise: `?flood=7.1`.

## Bike routes by steepness

`make bike` grades the City **Cycling Network** (8,381 pieces, 660 km) on the smoothed
DTM, with the same method as the Toronto map: 2 m profiles smoothed over 10 m, ~50 m
pieces, the steepest 20 m in each, and bridge dips replaced by a straight deck.
91 % (603 km) is under 2 %; about 17 km is over 4 %, almost all of it bridge approaches,
underpasses and riverbank paths. 2.8 MB.

## 3D terrain

`make terrain` builds `site/data/terrain.pmtiles` (5.4 MB): terrain-RGB, 512 px tiles,
z8–13, read from the HRDEM 4 m overview. Heights are stored above 220 m (just under the
rivers) and fade to 0 outside the city. Exaggeration 5×, 10× (default) or 20×.

## Place search and screen readers

`make search` turns the City's 245k address records into `site/data/search/` (4.4 MB on
disk, ~26 KB gzipped for the name index, ~30 KB per shard). It finds addresses
(`510 Main St`) and neighbourhoods (`Wolseley`). Winnipeg publishes no street-corner file,
so there's no corner search. Choosing a result says the height in words, for example:
"510 Main St. Ground height about 232 metres above sea level. The rivers would have to
rise about 10 metres to reach here." Keyboard panning reads out the height at the centre,
as on the Toronto map.

## Sizes

| File | MB |
|---|---|
| contours.pmtiles | 29.1 |
| hillshade.pmtiles | 23.8 |
| terrain.pmtiles (only when 3D is on) | 5.4 |
| flood.pmtiles (only when the flood layer is on) | 3.1 |
| bike_grades.pmtiles | 2.8 |
| search/ | 4.4 |

About 68 MB in all, well under GitHub Pages limits. See [HOSTING.md](HOSTING.md).
