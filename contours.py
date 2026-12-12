#!/usr/bin/env python3
"""Winnipeg contour map pipeline (a line every half metre).

Builds contour vector tiles (PMTiles) and an optional hillshade from the
NRCan HRDEM 1 m DTM mosaic, clipped to the City of Winnipeg. Inside the city
the mosaic is the Manitoba Red River lidar flown in November 2020.

Every step reads the previous step's file and writes its own, so `make` (or
`python contours.py all`) rebuilds everything from scratch.

    python contours.py all --area test      # Garbage Hill to the Forks
    python contours.py all --area city      # whole city
    python contours.py flood                # Red River flood layer (after city)
"""
from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
import sys
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
BUILD = ROOT / "build"

# --- Data sources -----------------------------------------------------------
HRDEM_DTM = ("/vsicurl/https://canelevation-dem.s3.ca-central-1.amazonaws.com/"
             "hrdem-mosaic-1m/5_3-mosaic-1m-dtm.tif")  # EPSG:3979, CGVD2013
# City of Winnipeg Open Data (Open Government Licence - Winnipeg)
CITY_LIMIT_GEOJSON = "https://data.winnipeg.ca/resource/2nyq-f444.geojson"
CYCLING_NETWORK_GEOJSON = "https://data.winnipeg.ca/resource/kjd9-dvf5.geojson?$limit=100000"
ADDRESSES_CSV = ("https://data.winnipeg.ca/resource/cam2-ii3u.csv?$limit=1000000"
                 "&$select=street_number,street_number_suffix,street_name,street_type,"
                 "street_direction,neighbourhood,point&$where=point%20IS%20NOT%20NULL")
# Daily Red River level at James Avenue, in "James feet" (for the flood layer text)
JAMES_LEVELS = "https://data.winnipeg.ca/resource/q8w3-jhjb.json"

# --- Settings ---------------------------------------------------------------
WORK_CRS = "EPSG:3158"        # NAD83(CSRS) / UTM zone 14N
CLIP_BUFFER_M = 100           # buffer around the city boundary
SIGMA_M = float(os.environ.get("SIGMA", 3.0))   # Gaussian sigma in metres (0 = none)
INTERVAL_M = 0.5              # Winnipeg is flat: a line every half metre
SIMPLIFY_M = 0.5              # Douglas-Peucker tolerance before tiling
MINZOOM, MAXZOOM = 10, 16     # 5 m from z10, 1 m from z12, 0.5 m from z14
Z1, Z05 = 12, 14
HILLSHADE_RES_M = 2.0
HILLSHADE_MAXZOOM = 16
HILLSHADE_Z = 6               # vertical exaggeration for the shading (Toronto used 2)

AREAS = {
    # lon/lat bboxes, intersected with the city boundary
    "test": (-97.215, 49.870, -97.120, 49.905),   # Garbage Hill, Wolseley, downtown, the Forks
    "city": None,
}
CROPS = {
    # name: (lon, lat, half-size in m)
    "forks": (-97.131, 49.889, 500),
    "wolseley": (-97.170, 49.879, 500),
}

GDAL_ENV = {
    "GDAL_DISABLE_READDIR_ON_OPEN": "EMPTY_DIR",
    "CPL_VSIL_CURL_ALLOWED_EXTENSIONS": ".tif",
    "GDAL_HTTP_MERGE_CONSECUTIVE_RANGES": "YES",
    "GDAL_HTTP_MULTIPLEX": "YES",
    "GDAL_HTTP_VERSION": "2",
    "VSI_CACHE": "TRUE",
    "GDAL_CACHEMAX": "1024",
}
os.environ.update({k: v for k, v in GDAL_ENV.items() if k not in os.environ})


def run(cmd: list[str], **kw):
    print("+", " ".join(str(c) for c in cmd), flush=True)
    subprocess.run([str(c) for c in cmd], check=True, **kw)


def adir(area: str) -> Path:
    d = BUILD / area
    d.mkdir(parents=True, exist_ok=True)
    return d


# --- 0. Boundary ------------------------------------------------------------
def boundary(args):
    import geopandas as gpd
    from shapely.geometry import box

    d = BUILD / "boundary"
    d.mkdir(parents=True, exist_ok=True)
    src = d / "city-limit.geojson"
    if not src.exists():
        print("downloading Winnipeg city limit")
        urllib.request.urlretrieve(CITY_LIMIT_GEOJSON, src)
    city = gpd.read_file(src).to_crs(WORK_CRS).union_all()
    gpd.GeoDataFrame(geometry=[city], crs=WORK_CRS).to_crs(4326).to_file(
        d / "winnipeg.geojson", driver="GeoJSON")
    for area, bb in AREAS.items():
        clip = city.buffer(CLIP_BUFFER_M)
        if bb:
            b = gpd.GeoSeries([box(*bb)], crs=4326).to_crs(WORK_CRS)[0]
            clip = clip.intersection(b)
        gpd.GeoDataFrame(geometry=[clip], crs=WORK_CRS).to_file(
            adir(area) / "clip.gpkg", driver="GPKG")
        print(area, "clip area km2:", round(clip.area / 1e6, 1))


# --- 1. Fetch + mosaic ------------------------------------------------------
def copy_blocks(clip_3979, dst_path: Path, threads=16):
    """Download the 512x512 blocks of the HRDEM COG that intersect clip_3979.

    The mosaic is a 500 km x 500 km Float32 COG; Winnipeg needs about 2 GB of it.
    Reading block by block means no byte is fetched twice and nothing outside
    the city is fetched at all.
    """
    import threading
    from concurrent.futures import ThreadPoolExecutor

    import numpy as np
    import rasterio
    from rasterio.windows import Window
    from shapely.geometry import box

    local = threading.local()
    with rasterio.open(HRDEM_DTM) as src:
        gt, bs, nod = src.transform, 512, src.nodata
        x0, y0, x1, y1 = clip_3979.bounds
        c0, c1 = int((x0 - gt.c) // bs), int((x1 - gt.c) // bs)
        r0, r1 = int((gt.f - y1) // bs), int((gt.f - y0) // bs)
        prof = src.profile.copy()
    prof.update(driver="GTiff", width=(c1 - c0 + 1) * bs, height=(r1 - r0 + 1) * bs,
                transform=rasterio.Affine(1, 0, gt.c + c0 * bs, 0, -1, gt.f - r0 * bs),
                tiled=True, blockxsize=bs, blockysize=bs, compress="zstd", predictor=3,
                bigtiff="yes")
    prof.pop("overviews", None)
    jobs = [(r, c) for r in range(r0, r1 + 1) for c in range(c0, c1 + 1)
            if box(gt.c + c * bs, gt.f - (r + 1) * bs,
                   gt.c + (c + 1) * bs, gt.f - r * bs).intersects(clip_3979)]
    print(f"fetching {len(jobs)} blocks of {bs}x{bs}", flush=True)

    def get(rc):
        if not hasattr(local, "ds"):
            local.ds = rasterio.open(HRDEM_DTM)
        r, c = rc
        return rc, local.ds.read(1, window=Window(c * bs, r * bs, bs, bs))

    lock = threading.Lock()
    with rasterio.open(dst_path, "w", **prof) as dst:
        with ThreadPoolExecutor(threads) as ex:
            for i, ((r, c), a) in enumerate(ex.map(get, jobs)):
                with lock:
                    dst.write(a, 1, window=Window((c - c0) * bs, (r - r0) * bs, bs, bs))
                if i % 200 == 0:
                    print(f"  {i}/{len(jobs)}", flush=True)


def fetch(args):
    """Read only the needed part of the remote COG, warp to the work CRS at 1 m."""
    import geopandas as gpd

    d = adir(args.area)
    clip = d / "clip.gpkg"
    if not clip.exists():
        boundary(args)
    xmin, ymin, xmax, ymax = gpd.read_file(clip).total_bounds
    xmin, ymin = math.floor(xmin), math.floor(ymin)
    xmax, ymax = math.ceil(xmax), math.ceil(ymax)
    out = d / "dtm.tif"
    # Step 1: copy only the remote COG blocks that touch the clip polygon.
    src = d / "dtm_3979.tif"
    copy_blocks(gpd.read_file(clip).to_crs("EPSG:3979").union_all(), src)
    # Step 2: warp locally to the work CRS and clip to the buffered boundary.
    run(["gdalwarp", "-overwrite", "-t_srs", WORK_CRS, "-tr", 1, 1, "-tap",
         "-te", xmin, ymin, xmax, ymax, "-r", "bilinear",
         "-cutline", clip, "-dstnodata", -32767, "-wo", "NUM_THREADS=ALL_CPUS",
         "-multi", "-wm", "2048", "-of", "COG",
         "-co", "COMPRESS=ZSTD", "-co", "PREDICTOR=FLOATING_POINT",
         "-co", "BLOCKSIZE=512", "-co", "BIGTIFF=YES", "-co", "NUM_THREADS=ALL_CPUS",
         src, out])
    src.unlink()


# --- 1b. Rivers ---------------------------------------------------------
# The lidar has no ground returns on open water, so the rivers are filled in
# with a smooth, gently sloping surface. Contours drawn on that surface are
# meaningless, so the rivers are masked. A river pixel is one that sits within
# WATER_NEAR_MIN_M of the lowest ground within WATER_WINDOW_M, inside a valley
# at least WATER_VALLEY_M deep; small blobs are dropped.
WATER_RES_M = 4.0
WATER_WINDOW_M = 150.0
WATER_NEAR_MIN_M = 0.35
WATER_VALLEY_M = 3.5
WATER_MIN_AREA_M2 = 20000


def water(args):
    import numpy as np
    import rasterio
    from rasterio.enums import Resampling
    from scipy.ndimage import (binary_closing, binary_opening, label,
                               maximum_filter, minimum_filter)

    d = adir(args.area)
    with rasterio.open(d / "dtm.tif") as src:
        k = int(WATER_RES_M / src.res[0])
        h, w = src.height // k, src.width // k
        a = src.read(1, out_shape=(h, w), resampling=Resampling.average)
        prof = src.profile.copy()
        tr = src.transform * src.transform.scale(src.width / w, src.height / h)
        nod = src.nodata
    v = a > -1000
    r = int(WATER_WINDOW_M / WATER_RES_M)
    mn = minimum_filter(np.where(v, a, 1e4), 2 * r + 1)
    mx = maximum_filter(np.where(v, a, -1e4), 2 * r + 1)
    m = v & (a - mn < WATER_NEAR_MIN_M) & (mx - a > WATER_VALLEY_M)
    m = binary_closing(binary_opening(m, iterations=1), iterations=2)
    lab, n = label(m)
    sz = np.bincount(lab.ravel()) * WATER_RES_M ** 2
    keep = np.flatnonzero(sz >= WATER_MIN_AREA_M2)
    m = np.isin(lab, keep[keep > 0]) & v
    prof.update(driver="GTiff", dtype="uint8", nodata=None, width=w, height=h, transform=tr,
                compress="deflate", tiled=True, blockxsize=512, blockysize=512, predictor=1)
    for key in ("bigtiff",):
        prof.pop(key, None)
    with rasterio.open(d / "water.tif", "w", **prof) as dst:
        dst.write(m.astype("uint8"), 1)
    print(f"water: {m.sum() * WATER_RES_M ** 2 / 1e6:.1f} km2 masked as river")


def water_mask_1m(d: Path):
    """The 4 m river mask resampled onto the 1 m DTM grid (nearest)."""
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.warp import reproject

    import numpy as np
    with rasterio.open(d / "dtm.tif") as dem, rasterio.open(d / "water.tif") as w:
        out = np.zeros((dem.height, dem.width), "uint8")
        reproject(w.read(1), out, src_transform=w.transform, src_crs=w.crs,
                  dst_transform=dem.transform, dst_crs=dem.crs, resampling=Resampling.nearest)
    return out.astype(bool)


# --- 2. Smooth --------------------------------------------------------------
def smooth_array(a, nodata, sigma, water=None):
    """NaN-aware Gaussian blur; rivers and nodata stay masked."""
    import numpy as np
    from scipy.ndimage import gaussian_filter

    valid = a != nodata
    if water is not None:
        valid &= ~water
    if sigma <= 0:
        return np.where(valid, a, nodata).astype("float32")
    v = np.where(valid, a, 0).astype("float32")
    w = valid.astype("float32")
    num = gaussian_filter(v, sigma, mode="nearest", truncate=3.0)
    den = gaussian_filter(w, sigma, mode="nearest", truncate=3.0)
    out = np.where(valid & (den > 1e-3), num / np.maximum(den, 1e-3), nodata)
    return out.astype("float32")


def smooth_file(src_path: Path, dst_path: Path, sigma_m: float, block=2048, water=None):
    import numpy as np
    import rasterio
    from rasterio.windows import Window

    with rasterio.open(src_path) as src:
        sigma = sigma_m / src.res[0]
        pad = int(math.ceil(3 * sigma)) + 1
        prof = src.profile.copy()
        prof.update(driver="GTiff", tiled=True, blockxsize=512, blockysize=512,
                    compress="zstd", predictor=3, bigtiff="yes", dtype="float32")
        tmp = dst_path.with_suffix(".tmp.tif")
        if water is not None:
            water = np.pad(water, pad, constant_values=False)
        with rasterio.open(tmp, "w", **prof) as dst:
            for row in range(0, src.height, block):
                for col in range(0, src.width, block):
                    h = min(block, src.height - row)
                    wd = min(block, src.width - col)
                    win = Window(col - pad, row - pad, wd + 2 * pad, h + 2 * pad)
                    a = src.read(1, window=win, boundless=True, fill_value=src.nodata)
                    wm = None if water is None else water[row:row + h + 2 * pad, col:col + wd + 2 * pad]
                    s = smooth_array(a, src.nodata, sigma, wm)[pad:pad + h, pad:pad + wd]
                    dst.write(s, 1, window=Window(col, row, wd, h))
    run(["gdal_translate", "-q", "-of", "COG", "-co", "COMPRESS=ZSTD",
         "-co", "PREDICTOR=FLOATING_POINT", "-co", "BIGTIFF=YES",
         "-co", "NUM_THREADS=ALL_CPUS", tmp, dst_path])
    tmp.unlink()


def smooth(args):
    d = adir(args.area)
    if not (d / "water.tif").exists():
        water(args)
    smooth_file(d / "dtm.tif", d / "dtm_smooth.tif", SIGMA_M, water=water_mask_1m(d))


# --- 3. Contours ------------------------------------------------------------
def contour_file(dem: Path, out_fgb: Path, simplify=SIMPLIFY_M, t_srs="EPSG:4326",
                 interval=INTERVAL_M):
    raw = out_fgb.with_name(out_fgb.stem + "_raw.fgb")
    for p in (raw, out_fgb):
        if p.exists():
            p.unlink()
    run(["gdal_contour", "-q", "-i", interval, "-a", "elev", "-f", "FlatGeobuf", "-nln", "raw", dem, raw])
    layer = "raw"
    # elev in tenths of a metre is exact for half-metre lines (2325 = 232.5 m).
    dm = "CAST(ROUND(elev * 10) AS INTEGER)"
    sql = (f"SELECT {dm} / 10.0 AS elev, "
           f"CAST({dm} % 10 = 0 AS INTEGER) AS is_1m, "
           f"CAST({dm} % 50 = 0 AS INTEGER) AS is_5m, "
           f"ST_SimplifyPreserveTopology(geometry, {simplify}) AS geometry "
           f"FROM \"{layer}\" WHERE ST_Length(geometry) >= 6")
    cmd = ["ogr2ogr", "-f", "FlatGeobuf", "-dialect", "SQLite", "-sql", sql,
           "-nln", "contours", "-nlt", "LINESTRING"]
    if t_srs:
        cmd += ["-t_srs", t_srs]
    run(cmd + [out_fgb, raw])
    raw.unlink()


def contour(args):
    d = adir(args.area)
    contour_file(d / "dtm_smooth.tif", d / "contours.fgb")


# --- 4/5. Vector tiles ------------------------------------------------------
def tiles(args):
    d = adir(args.area)
    out = d / "contours.pmtiles"
    flt = {"contours": ["any",
                        ["==", "is_5m", 1],
                        ["all", [">=", "$zoom", Z1], ["==", "is_1m", 1]],
                        [">=", "$zoom", Z05]]}
    run(["tippecanoe", "-f", "-o", out, "-l", "contours",
         "-Z", MINZOOM, "-z", MAXZOOM, "-j", json.dumps(flt),
         "-T", "elev:float", "-T", "is_1m:int", "-T", "is_5m:int",
         "--no-feature-limit", "--no-tile-size-limit",
         "--simplification=2", "--buffer=8", "-P",
         "-n", "Winnipeg 0.5 m contours", "-N", "0.5 m contours from NRCan HRDEM 1 m DTM (OGL-Canada)",
         d / "contours.fgb"])
    report(args)


def dir_size(path: Path) -> tuple[int, int]:
    n = size = 0
    for p in path.rglob("*"):
        if p.is_file():
            n += 1
            size += p.stat().st_size
    return n, size


def report(args):
    d = adir(args.area)
    out = d / "contours.pmtiles"
    zxy = d / "zxy"
    if zxy.exists():
        shutil.rmtree(zxy)
    # GitHub Pages can't send Content-Encoding: gzip for .pbf, so export uncompressed.
    run(["tile-join", "-f", "-q", "--no-tile-compression", "--no-tile-size-limit",
         "-e", zxy, out])
    n, s = dir_size(zxy)
    big = max((p.stat().st_size for p in zxy.rglob("*.pbf")), default=0)
    info = {
        "area": args.area, "sigma_m": SIGMA_M,
        "contours_fgb_mb": round((d / "contours.fgb").stat().st_size / 1e6, 1),
        "pmtiles_mb": round(out.stat().st_size / 1e6, 1),
        "zxy_files": n, "zxy_mb": round(s / 1e6, 1),
        "zxy_largest_tile_kb": round(big / 1e3, 1),
    }
    for f in ("hillshade.pmtiles",):
        if (d / f).exists():
            info[f.replace(".", "_") + "_mb"] = round((d / f).stat().st_size / 1e6, 1)
    (d / "report.json").write_text(json.dumps(info, indent=2))
    print(json.dumps(info, indent=2))
    shutil.rmtree(zxy) if not args.keep_zxy else None


# --- 6. Hillshade -----------------------------------------------------------
def hillshade(args):
    d = adir(args.area)
    dem2 = d / "dtm_2m.tif"
    hs = d / "hillshade_2952.tif"
    run(["gdalwarp", "-q", "-overwrite", "-tr", HILLSHADE_RES_M, HILLSHADE_RES_M,
         "-r", "average", "-co", "COMPRESS=ZSTD", "-co", "BIGTIFF=YES", "-co", "TILED=YES",
         d / "dtm.tif", dem2])
    run(["gdaldem", "hillshade", "-q", "-multidirectional", "-z", HILLSHADE_Z,
         "-co", "COMPRESS=ZSTD", "-co", "BIGTIFF=YES", "-co", "TILED=YES", dem2, hs])
    # Alpha so outside-city is transparent; then web mercator tiles
    merc = d / "hillshade_3857.tif"
    run(["gdalwarp", "-q", "-overwrite", "-t_srs", "EPSG:3857", "-r", "bilinear",
         "-dstalpha", "-srcnodata", 0, "-co", "COMPRESS=ZSTD", "-co", "BIGTIFF=YES",
         "-co", "TILED=YES", hs, merc])
    mb = d / "hillshade.mbtiles"
    if mb.exists():
        mb.unlink()
    run(["gdal_translate", "-q", "-of", "MBTILES", "-co", "TILE_FORMAT=WEBP",
         "-co", "QUALITY=75", "-co", f"ZOOM_LEVEL_STRATEGY=UPPER",
         "-co", "RESAMPLING=BILINEAR", merc, mb])
    run(["gdaladdo", "-q", "-r", "average", mb, 2, 4, 8, 16, 32, 64])
    out = d / "hillshade.pmtiles"
    run(["pmtiles", "convert", mb, out])
    for p in (dem2, hs, merc, mb):
        p.unlink()
    print("hillshade.pmtiles MB:", round(out.stat().st_size / 1e6, 1))


# --- 6b. 3D terrain (raster-dem) --------------------------------------------
# Small terrain-RGB tiles for MapLibre's exaggerated 3D view. Built straight
# from the HRDEM mosaic's 4 m overview (no 1 m download needed). Elevations are
# stored relative to TERRAIN_BASE_M (just under the rivers, ~221 m) and ramp down
# to 0 a little outside the city, so the edge of the tiles (where MapLibre
# assumes 0) has no cliff.
TERRAIN_MAXZOOM = 13          # 512 px tiles: ~6 m/px at Winnipeg's latitude
TERRAIN_MINZOOM = 8
TERRAIN_TILE = 512
TERRAIN_BASE_M = 220.0        # subtracted so the rivers sit just above 0
TERRAIN_RAMP_M = 2500.0       # fade to 0 over this distance outside the city
LAT0 = 49.9                   # Winnipeg's latitude, for metres per pixel
TERRAIN_STEP_M = 0.1          # vertical precision (Mapbox terrain-RGB unit)


def terrain(args):
    import math, sqlite3, io
    import numpy as np, rasterio, geopandas as gpd
    from rasterio.features import rasterize
    from scipy.ndimage import distance_transform_edt, gaussian_filter
    from PIL import Image

    d = adir("city")
    if not (BUILD / "boundary" / "winnipeg.geojson").exists():
        boundary(args)
    city = gpd.read_file(BUILD / "boundary" / "winnipeg.geojson").to_crs(3857)
    R = 20037508.342789244
    z, T = TERRAIN_MAXZOOM, TERRAIN_TILE
    res = 2 * R / (2 ** z * T)
    x0, y0, x1, y1 = city.total_bounds
    pad = TERRAIN_RAMP_M / math.cos(math.radians(LAT0)) + 2 * res * T   # web-mercator metres
    tx0 = int((x0 - pad + R) // (res * T)); tx1 = int((x1 + pad + R) // (res * T))
    ty0 = int((R - (y1 + pad)) // (res * T)); ty1 = int((R - (y0 - pad)) // (res * T))
    nx, ny = tx1 - tx0 + 1, ty1 - ty0 + 1
    te = (-R + tx0 * T * res, R - (ty1 + 1) * T * res, -R + (tx1 + 1) * T * res, R - ty0 * T * res)
    raw = d / "terrain_3857.tif"
    if not raw.exists():
        run(["gdalwarp", "-q", "-overwrite", "-t_srs", "EPSG:3857", "-te", *te,
             "-ts", nx * T, ny * T, "-ovr", 1, "-r", "average", "-dstnodata", -32767,
             "-wo", "NUM_THREADS=ALL_CPUS", "-multi", "-co", "COMPRESS=ZSTD", "-co", "TILED=YES",
             HRDEM_DTM, raw])
    with rasterio.open(raw) as src:
        h = src.read(1).astype("float32")
        tr = src.transform
    h[(h < -1000) | ~np.isfinite(h)] = TERRAIN_BASE_M
    h = gaussian_filter(h, 0.7)
    # Distance (true metres) outside the city, for the edge ramp.
    inside = rasterize([(g, 1) for g in city.geometry], out_shape=h.shape, transform=tr, dtype="uint8")
    dist = (distance_transform_edt(inside == 0) * (res * math.cos(math.radians(LAT0)))).astype("float32")
    del inside
    t = np.clip(1 - dist / TERRAIN_RAMP_M, 0, 1)
    w = t * t * (3 - 2 * t)
    h = np.clip((h - TERRAIN_BASE_M) * w, 0, None)

    out = d / "terrain.pmtiles"
    n = write_dem_pmtiles(h, tx0, ty0, te, out, "terrain", TERRAIN_MINZOOM, z, empty=0.0)
    print(f"terrain.pmtiles: {n} tiles, {out.stat().st_size / 1e6:.1f} MB")


def write_dem_pmtiles(h, tx0, ty0, te, out: Path, name: str, minzoom: int, maxzoom: int,
                      empty: float = 0.0) -> int:
    """Write a web-mercator array (512 px tiles, top-left tile tx0/ty0 at maxzoom) as
    lossless WebP terrain-RGB (Mapbox encoding) PMTiles. Tiles that are all `empty`
    are left out. Lower zooms are 2x2 means."""
    import io, sqlite3
    import numpy as np
    from PIL import Image

    R = 20037508.342789244
    T = TERRAIN_TILE
    mb = out.with_suffix(".mbtiles")
    mb.unlink(missing_ok=True)
    db = sqlite3.connect(mb)
    db.executescript("CREATE TABLE metadata (name text, value text);"
                     "CREATE TABLE tiles (zoom_level integer, tile_column integer, tile_row integer, tile_data blob);")
    lon = lambda x: x / R * 180
    lat = lambda y: math.degrees(math.atan(math.sinh(y / R * math.pi)))
    meta = {"name": name, "format": "webp", "type": "baselayer", "encoding": "mapbox",
            "minzoom": minzoom, "maxzoom": maxzoom,
            "bounds": f"{lon(te[0]):.5f},{lat(te[1]):.5f},{lon(te[2]):.5f},{lat(te[3]):.5f}"}
    db.executemany("INSERT INTO metadata VALUES (?,?)", [(k_, str(v)) for k_, v in meta.items()])
    n = 0
    level, ox, oy = h, tx0, ty0     # array and the tile x/y of its top-left corner
    for zz in range(maxzoom, minzoom - 1, -1):
        v = np.round((level + 10000) / TERRAIN_STEP_M).astype("uint32")
        rgb = np.dstack([(v >> 16) & 255, (v >> 8) & 255, v & 255]).astype("uint8")
        for j in range(level.shape[0] // T):
            for i in range(level.shape[1] // T):
                if (level[j * T:(j + 1) * T, i * T:(i + 1) * T] == empty).all():
                    continue
                buf = io.BytesIO()
                Image.fromarray(rgb[j * T:(j + 1) * T, i * T:(i + 1) * T]).save(
                    buf, "WEBP", lossless=True, quality=100, method=6)
                X, Y = ox + i, oy + j
                db.execute("INSERT INTO tiles VALUES (?,?,?,?)", (zz, X, 2 ** zz - 1 - Y, buf.getvalue()))
                n += 1
        if zz > minzoom:
            # Pad so the array starts and ends on even tiles, then halve.
            l, tp = (ox % 2) * T, (oy % 2) * T
            r = ((level.shape[1] // T + ox % 2) % 2) * T
            b = ((level.shape[0] // T + oy % 2) % 2) * T
            level = np.pad(level, ((tp, b), (l, r)), constant_values=empty)
            level = level.reshape(level.shape[0] // 2, 2, level.shape[1] // 2, 2).mean(axis=(1, 3))
            ox, oy = ox // 2, oy // 2
    db.commit(); db.close()
    out.unlink(missing_ok=True)
    run(["pmtiles", "convert", mb, out])
    mb.unlink()
    return n


def tile_grid(bounds_3857, pad, z):
    """Tile-aligned web-mercator grid around bounds: (tx0, ty0, nx, ny, te, res)."""
    R = 20037508.342789244
    T = TERRAIN_TILE
    res = 2 * R / (2 ** z * T)
    x0, y0, x1, y1 = bounds_3857
    tx0 = int((x0 - pad + R) // (res * T)); tx1 = int((x1 + pad + R) // (res * T))
    ty0 = int((R - (y1 + pad)) // (res * T)); ty1 = int((R - (y0 - pad)) // (res * T))
    te = (-R + tx0 * T * res, R - (ty1 + 1) * T * res, -R + (tx1 + 1) * T * res, R - ty0 * T * res)
    return tx0, ty0, tx1 - tx0 + 1, ty1 - ty0 + 1, te, res


# --- 6c. Red River flood layer ------------------------------------------------
# For every spot, how far the rivers would have to rise above their level on the
# lidar day (early November 2020, about 1 ft at James Avenue) before water could
# reach it over the ground. Built in three steps at 4 m:
#   1. river surface: the lidar height of the river pixels (water.tif), carried
#      out to every spot from its nearest river pixel;
#   2. height above the river = ground - that surface;
#   3. a spot floods only when water can get there without crossing higher ground
#      (dikes, ridges): a "priority flood" (morphological reconstruction by
#      erosion) seeded from the big rivers.
# Stored as terrain-RGB like the 3D tiles, so the page can shade any rise with a
# MapLibre color-relief layer and a slider. It's a picture of the terrain, not a
# flood forecast: the same rise everywhere, no Floodway, sewers or pumps.
FLOOD_RES_M = 4.0
FLOOD_MAX_M = 12.0            # rises above this are stored as "never" (FLOOD_NEVER)
FLOOD_NEVER = 50.0
FLOOD_SEED_MIN_KM2 = 0.1      # river pieces this big seed the flood (not ponds)...
FLOOD_SEED_MAX_LEVEL_M = 223.5  # ...if they sit at Red River level (not the upper Assiniboine)
FLOOD_MINZOOM, FLOOD_MAXZOOM = 9, 13


def flood(args):
    import numpy as np
    import rasterio, geopandas as gpd
    from rasterio.enums import Resampling
    from rasterio.features import rasterize
    from scipy.ndimage import distance_transform_edt, label, minimum_filter
    from skimage.morphology import reconstruction

    d = adir("city")
    if not (d / "water.tif").exists():
        water(args)
    with rasterio.open(d / "water.tif") as w:
        wm = w.read(1).astype(bool)
        tr, crs = w.transform, w.crs
    with rasterio.open(d / "dtm.tif") as src:
        a = src.read(1, out_shape=wm.shape, resampling=Resampling.average)
    v = a > -1000
    lab, n = label(wm)
    sz = np.bincount(lab.ravel()) * FLOOD_RES_M ** 2 / 1e6
    # Only the Red (and the bottom of the Assiniboine, which sits at the Red's
    # level) seed the flood: the James Avenue rise is a Red River number, and
    # the upper Assiniboine runs 5 m higher, so "the same rise" there would
    # drown Charleswood, which no Red River flood has done. Water still backs
    # up the Assiniboine valley wherever the ground is below the Red's level.
    from scipy.ndimage import median as nd_median
    big = np.flatnonzero(sz >= FLOOD_SEED_MIN_KM2)
    big = big[big > 0]
    lvl = np.atleast_1d(nd_median(a, lab, big)) if len(big) else np.array([])
    red = big[lvl < FLOOD_SEED_MAX_LEVEL_M]
    seed = np.isin(lab, red)
    print(f"flood: {len(red)} Red River pieces seed the flood, {seed.sum() * 16 / 1e6:.1f} km2")
    # River surface: the lowest water height within ~60 m, so bank pixels caught
    # in the mask don't lift it.
    surf = minimum_filter(np.where(seed, a, 1e4), size=int(60 / FLOOD_RES_M) | 1)
    surf = np.where(seed, np.minimum(surf, a), 1e4)
    _, (iy, ix) = distance_transform_edt(~seed, return_indices=True)
    hand = a - surf[iy, ix]                       # height above the nearest river
    hand = np.where(v, np.clip(hand, 0, None), FLOOD_NEVER)
    hand[seed] = 0
    # Lowest rise that reaches each spot along some path (min over paths of the
    # max height on the path): reconstruction by erosion from the rivers.
    marker = np.where(seed, 0.0, FLOOD_NEVER).astype("float32")
    rise = reconstruction(marker, np.maximum(hand, 0).astype("float32"), method="erosion")
    rise = np.where(rise > FLOOD_MAX_M, FLOOD_NEVER, rise).astype("float32")
    city = gpd.read_file(BUILD / "boundary" / "winnipeg.geojson").to_crs(crs)
    inside = rasterize([(g, 1) for g in city.geometry], out_shape=rise.shape, transform=tr, dtype="uint8")
    rise[inside == 0] = FLOOD_NEVER
    prof = dict(driver="GTiff", dtype="float32", count=1, width=rise.shape[1], height=rise.shape[0],
                crs=crs, transform=tr, nodata=None, compress="zstd", tiled=True)
    tif = d / "flood_rise.tif"
    with rasterio.open(tif, "w", **prof) as dst:
        dst.write(rise, 1)
    for m in (2, 4, 6, 7.2, 9):
        print(f"  rise {m} m reaches {((rise <= m) & ~seed & (inside == 1)).sum() * 16 / 1e6:.1f} km2 of land")
    # Web-mercator tiles
    from rasterio.warp import reproject
    b = city.to_crs(3857).total_bounds
    tx0, ty0, nx, ny, te, res = tile_grid(b, 1000, FLOOD_MAXZOOM)
    T = TERRAIN_TILE
    merc = np.full((ny * T, nx * T), FLOOD_NEVER, "float32")
    reproject(rise, merc, src_transform=tr, src_crs=crs,
              dst_transform=rasterio.Affine(res, 0, te[0], 0, -res, te[3]), dst_crs="EPSG:3857",
              resampling=Resampling.nearest, src_nodata=None, dst_nodata=FLOOD_NEVER)
    out = d / "flood.pmtiles"
    k = write_dem_pmtiles(merc, tx0, ty0, te, out, "flood", FLOOD_MINZOOM, FLOOD_MAXZOOM, empty=FLOOD_NEVER)
    print(f"flood.pmtiles: {k} tiles, {out.stat().st_size / 1e6:.1f} MB")



# --- 7. Cycling network gradients ----------------------------------------
GRADE_STEP_M = 2.0        # profile sample spacing
GRADE_PROFILE_SMOOTH_M = 10.0   # moving average along the line
GRADE_PIECE_M = 50.0      # target length of coloured pieces
BRIDGE_WINDOW_M = 600.0   # longest bridge span we try to detect (Leaside, Bloor ~500 m)
BRIDGE_EXTEND_M = 250.0   # look this far past each end, along the line's heading
BRIDGE_MIN_DEPTH_M = 4.0  # dip under the deck that suggests a bridge
BRIDGE_WALL_GRADE = 0.25  # steepest 15 m of the dip; ravine walls are, streets are not


def _bridge_fill(z, step):
    """Replace bridge dips with a straight deck.

    The DTM is bare earth, so a bridge over a ravine looks like a plunge to the
    valley floor and back. A dip is treated as a bridge when it is more than
    BRIDGE_MIN_DEPTH_M below a chord no longer than BRIDGE_WINDOW_M AND its walls
    are steeper than BRIDGE_WALL_GRADE (real streets and trails never are).
    """
    import numpy as np

    n = len(z)
    w = int(0.7 * BRIDGE_WINDOW_M / step)   # search window on each side
    fill = z.copy()
    for i in range(n):
        lo, hi = max(0, i - w), min(n, i + w + 1)
        left, right = z[lo:i + 1], z[i:hi]
        a = lo + int(np.argmax(left)); b = i + int(np.argmax(right))
        if a == i or b == i:
            continue
        chord = z[a] + (z[b] - z[a]) * (i - a) / (b - a)
        if chord > fill[i]:
            fill[i] = chord
    depth = fill - z
    out = z.copy()
    bridged = np.zeros(n, bool)
    run = np.flatnonzero(depth > BRIDGE_MIN_DEPTH_M)
    if run.size:
        groups = np.split(run, np.flatnonzero(np.diff(run) > 1) + 1)
        for g in groups:
            # climb out of the dip on both sides to the abutments (local highs)
            a, b = g[0], g[-1]
            # stop where the climb flattens out (< 3 %): that's the deck level
            while a > 0 and z[a - 1] > z[a] + 0.03 * step: a -= 1
            while b < n - 1 and z[b + 1] > z[b] + 0.03 * step: b += 1
            if (b - a) * step > BRIDGE_WINDOW_M or b - a < 2:
                continue
            deck = z[a] + (z[b] - z[a]) * (np.arange(a, b + 1) - a) / (b - a)
            if (deck - z[a:b + 1]).max() < BRIDGE_MIN_DEPTH_M:
                continue
            k = max(2, int(15 / step))
            seg = z[a:b + 1]
            wall = (np.abs(seg[k:] - seg[:-k]).max() / (k * step)) if len(seg) > k else 0
            if wall > BRIDGE_WALL_GRADE:
                out[a:b + 1] = np.maximum(z[a:b + 1], deck)
                bridged[a:b + 1] = True
    return out, bridged


def bike_grades(args):
    """Colour each piece of the City's cycling network by its average grade."""
    import geopandas as gpd
    import numpy as np
    import rasterio
    from shapely.geometry import LineString
    from shapely.ops import substring

    d = adir("city")
    dem_path = d / "dtm_smooth.tif"
    src_json = BUILD / "cycling-network.geojson"
    if not src_json.exists():
        print("downloading Cycling Network")
        urllib.request.urlretrieve(CYCLING_NETWORK_GEOJSON, src_json)
    net = gpd.read_file(src_json).to_crs(WORK_CRS).explode(index_parts=False)
    # Spur routes are signed connections on ordinary streets; keep them, they're the network.
    net = net[net.length > 5]
    k = max(1, int(round(GRADE_PROFILE_SMOOTH_M / GRADE_STEP_M)))
    kernel = np.ones(k) / k
    rows = []
    with rasterio.open(dem_path) as dem:
        for _, r in net.iterrows():
            line = r.geometry
            L = line.length
            s = np.append(np.arange(0, L, GRADE_STEP_M), L)
            pts = [line.interpolate(v) for v in s]
            # Extend straight out past both ends, so a bridge that is its own
            # segment still has its abutments inside the profile.
            def heading(p, q):
                v = np.array([q.x - p.x, q.y - p.y]); n = np.linalg.norm(v)
                return v / n if n else np.zeros(2)
            h0 = heading(line.interpolate(min(10, L)), pts[0])
            h1 = heading(line.interpolate(max(L - 10, 0)), pts[-1])
            ext = np.arange(GRADE_STEP_M, BRIDGE_EXTEND_M + 1e-6, GRADE_STEP_M)
            pre = [(pts[0].x + h0[0] * e, pts[0].y + h0[1] * e) for e in ext[::-1]]
            post = [(pts[-1].x + h1[0] * e, pts[-1].y + h1[1] * e) for e in ext]
            xy = pre + [(p.x, p.y) for p in pts] + post
            z = np.array([v[0] for v in dem.sample(xy)], float)
            valid = z > -1000
            if valid[len(pre):len(pre) + len(pts)].sum() < 2:
                continue
            idx = np.arange(len(z))
            z = np.interp(idx, idx[valid], z[valid])
            z, bridged = _bridge_fill(z, GRADE_STEP_M)
            core = slice(len(pre), len(pre) + len(pts))
            z, bridged = z[core], bridged[core]
            if len(z) > k:
                zp = np.pad(z, (k // 2, k - 1 - k // 2), mode="edge")
                z = np.convolve(zp, kernel, mode="valid")
            npieces = max(1, int(round(L / GRADE_PIECE_M)))
            edges = np.linspace(0, L, npieces + 1)
            for a, b in zip(edges[:-1], edges[1:]):
                za, zb = np.interp([a, b], s, z)
                sel = (s >= a) & (s <= b)
                # steepest 20 m within the piece, so short ramps still show
                ss, zz = s[sel], z[sel]
                m = max(1, int(20 / GRADE_STEP_M))
                steep = (np.max(np.abs(zz[m:] - zz[:-m])) / (m * GRADE_STEP_M)
                         if len(zz) > m else abs(zb - za) / max(b - a, 1e-6))
                rows.append({
                    "grade": round(100 * abs(zb - za) / max(b - a, 1e-6), 1),
                    "max_grade": round(100 * steep, 1),
                    "up": 1 if zb > za else 0,      # 1 = uphill in line direction
                    "bridge": int(bridged[sel].any()),
                    "name": r.get("infrastructure_name") or r.get("road_location") or "",
                    "type": r.get("infrastructure_type") or "",
                    "geometry": substring(line, a, b),
                })
    out = gpd.GeoDataFrame(rows, crs=WORK_CRS).to_crs(4326)
    fgb = d / "bike_grades.fgb"
    if fgb.exists():
        fgb.unlink()
    out.to_file(fgb, driver="FlatGeobuf")
    pm = d / "bike_grades.pmtiles"
    run(["tippecanoe", "-q", "-f", "-o", pm, "-l", "bike", "-Z", 10, "-z", 16,
         "-T", "grade:float", "-T", "max_grade:float", "-T", "up:int", "-T", "bridge:int",
         "--no-feature-limit", "--no-tile-size-limit", "--buffer=8",
         "-n", "Winnipeg cycling network gradients", fgb])
    km = out.to_crs(WORK_CRS).length
    bins = [0, 2, 4, 6, 9, 999]
    hist = {f"{lo}-{hi}%": round(float(km[(out.grade >= lo) & (out.grade < hi)].sum() / 1000), 1)
            for lo, hi in zip(bins[:-1], bins[1:])}
    print(json.dumps({"pieces": len(out), "km": round(float(km.sum() / 1000), 1),
                      "km_by_grade": hist,
                      "bridged_pieces": int(out.bridge.sum()),
                      "pmtiles_mb": round(pm.stat().st_size / 1e6, 2)}, indent=2))


# --- Smoothing comparison crops -------------------------------------------
def smoothing_crops(args):
    import geopandas as gpd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    import rasterio
    from shapely.geometry import Point

    d = adir("crops")
    sigmas = [float(s) for s in args.sigmas.split(",")]
    for name, (lon, lat, half) in CROPS.items():
        p = gpd.GeoSeries([Point(lon, lat)], crs=4326).to_crs(WORK_CRS)[0]
        te = [round(p.x - half), round(p.y - half), round(p.x + half), round(p.y + half)]
        dem = d / f"{name}.tif"
        if not dem.exists():
            run(["gdalwarp", "-q", "-t_srs", WORK_CRS, "-tr", 1, 1, "-te", *te,
                 "-r", "bilinear", "-dstnodata", -32767, HRDEM_DTM, dem])
        with rasterio.open(dem) as r:
            a, nod = r.read(1), r.nodata
        hs = None
        fig, axes = plt.subplots(1, len(sigmas), figsize=(5 * len(sigmas), 5.4), dpi=110)
        for ax, s in zip(axes, sigmas):
            z = smooth_array(a, nod, s)
            z = np.where(z == nod, np.nan, z)
            if hs is None:
                gy, gx = np.gradient(np.where(np.isnan(z), np.nanmean(z), z))
                hs = np.clip(0.6 + (-gx + gy) * 0.35, 0, 1)
            ax.imshow(hs, cmap="gray", vmin=-0.8, vmax=1.2, extent=[0, 2 * half, 0, 2 * half])
            lv = np.arange(np.floor(np.nanmin(z)), np.ceil(np.nanmax(z)) + 1, INTERVAL_M)
            zz = np.flipud(z)
            for step, lw, col in ((0.5, 0.6, "#c2410c"), (1, 1.0, "#7c2d12"), (5, 2.0, "#431407")):
                ax.contour(zz, levels=lv[lv % step == 0], colors=col, linewidths=lw,
                           extent=[0, 2 * half, 0, 2 * half])
            ax.set_title("raw (no smoothing)" if s == 0 else f"Gaussian sigma {s:g} m", fontsize=13)
            ax.set_xticks([]), ax.set_yticks([])
        fig.suptitle(f"{name}: {INTERVAL_M:g} m contours, {2 * half} m square", fontsize=14)
        fig.tight_layout()
        out = d / f"smoothing-{name}.png"
        fig.savefig(out)
        plt.close(fig)
        print("wrote", out)


# --- 9. Place search index -------------------------------------------------
# A static, sharded index so the page can find an address or a neighbourhood
# without a geocoding service. index.json (street and neighbourhood names)
# loads when the search opens; one shard per search holds the house numbers for
# those streets. Winnipeg publishes no street-corner file, so there are no corners.
SEARCH_SHARDS = 48
Q_LON, Q_LAT = -97.45, 49.70          # coordinates stored as integer 1e-5 deg offsets
STREET_TYPES = {"AVE": "Ave", "ST": "St", "RD": "Rd", "DR": "Dr", "BLVD": "Blvd", "CRES": "Cres",
                "BAY": "Bay", "PL": "Pl", "CRT": "Crt", "WAY": "Way", "LANE": "Lane", "LN": "Lane"}


def _title(w: str) -> str:
    t = w.title().replace("'S ", "'s ").replace("’S ", "’s ")
    if t.endswith("'S"):
        t = t[:-2] + "'s"
    return t.replace("Mc", "Mc")


def search_index(args):
    import csv
    import statistics
    import geopandas as gpd

    d = BUILD / "search"
    d.mkdir(parents=True, exist_ok=True)
    src = d / "addresses.csv"
    if not src.exists():
        print("downloading Winnipeg addresses")
        urllib.request.urlretrieve(ADDRESSES_CSV, src)
    q = lambda lon, lat: [round((lon - Q_LON) * 1e5), round((lat - Q_LAT) * 1e5)]

    streets: dict[str, dict[str, list]] = {}      # street -> number -> [lon, lat]
    hoods: dict[str, list] = {}
    for r in csv.DictReader(open(src, encoding="utf-8")):
        name = (r["street_name"] or "").strip()
        if not name or not r["point"].startswith("POINT"):
            continue
        lon, lat = map(float, r["point"][r["point"].index("(") + 1:-1].split())
        typ = (r["street_type"] or "").strip()
        st = " ".join(x for x in (_title(name), STREET_TYPES.get(typ, _title(typ)),
                                  (r["street_direction"] or "").strip().upper()) if x)
        num = (r["street_number"] or "").strip() + (r["street_number_suffix"] or "").strip()
        if num:
            streets.setdefault(st, {}).setdefault(num, [lon, lat])
        hood = (r["neighbourhood"] or "").strip()
        if hood:
            hoods.setdefault(hood, []).append((lon, lat))
    names = sorted(streets)

    def natural(n):
        digits = "".join(ch for ch in n if ch.isdigit())
        return (int(digits) if digits else 0, n)

    shards = [{} for _ in range(SEARCH_SHARDS)]
    for i, s_ in enumerate(names):
        pts = streets[s_]
        lons = [p[0] for p in pts.values()]
        lats = [p[1] for p in pts.values()]
        a = []
        for n in sorted(pts, key=natural):
            a += [n, *q(*pts[n])]
        shards[i % SEARCH_SHARDS][i] = {"m": q(statistics.median(lons), statistics.median(lats)), "a": a, "c": []}

    out = ROOT / "site" / "data" / "search"
    out.mkdir(parents=True, exist_ok=True)
    plc = sorted([p, *q(statistics.median(x for x, _ in v), statistics.median(y for _, y in v))]
                 for p, v in hoods.items())
    if not (BUILD / "boundary" / "winnipeg.geojson").exists():
        boundary(args)
    city = gpd.read_file(BUILD / "boundary" / "winnipeg.geojson").to_crs(WORK_CRS).union_all()
    city = gpd.GeoSeries([city.simplify(25)], crs=WORK_CRS).to_crs(4326)[0]
    rings = [[q(x, y) for x, y in g.exterior.coords] for g in getattr(city, "geoms", [city])]
    idx = {"origin": [Q_LON, Q_LAT], "scale": 1e5, "shards": SEARCH_SHARDS,
           "streets": names,
           "places": [v for p in plc for v in p]}
    js = lambda o: json.dumps(o, separators=(",", ":"), ensure_ascii=False)
    (out / "index.json").write_text(js(idx), encoding="utf-8")
    (out / "city.json").write_text(js({"origin": [Q_LON, Q_LAT], "scale": 1e5, "rings": rings}), encoding="utf-8")
    for k, sh in enumerate(shards):
        (out / f"{k}.json").write_text(js(sh), encoding="utf-8")
    total = sum(f.stat().st_size for f in out.iterdir())
    print(f"{len(names)} streets, {sum(len(v) for v in streets.values())} addresses, "
          f"{len(plc)} neighbourhoods; index {(out / 'index.json').stat().st_size / 1e6:.2f} MB, "
          f"all {total / 1e6:.1f} MB -> {out}")


def all_steps(args):
    boundary(args)
    fetch(args)
    water(args)
    smooth(args)
    contour(args)
    if args.hillshade:
        hillshade(args)
    tiles(args)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["boundary", "fetch", "smooth", "contour", "tiles",
                                     "hillshade", "terrain", "report", "smoothing-crops", "bike-grades", "water", "flood", "search-index", "all"])
    ap.add_argument("--area", default="test", choices=list(AREAS))
    ap.add_argument("--hillshade", action="store_true", help="also build hillshade in `all`")
    ap.add_argument("--keep-zxy", action="store_true", help="keep the z/x/y directory export")
    ap.add_argument("--sigmas", default="0,1,2,3", help="for smoothing-crops")
    args = ap.parse_args()
    fn = {"boundary": boundary, "fetch": fetch, "smooth": smooth, "contour": contour,
          "tiles": tiles, "hillshade": hillshade, "terrain": terrain, "report": report,
          "smoothing-crops": smoothing_crops, "bike-grades": bike_grades, "water": water, "flood": flood, "search-index": search_index,
          "all": all_steps}[args.step]
    fn(args)


if __name__ == "__main__":
    sys.exit(main())
