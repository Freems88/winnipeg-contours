# Hosting

## Option A: everything on GitHub Pages (recommended if sizes allow)

GitHub Pages limits: published site ≤ 1 GB, any file ≤ 100 MB (a hard git limit), and
soft bandwidth of about 100 GB/month. GitHub Pages serves byte ranges, so PMTiles work
there directly.

1. The workflow `.github/workflows/pages.yml` publishes `site/` (including `site/data/*.pmtiles`)
   on every push to `main`. Live: https://freems88.github.io/winnipeg-contours/ (once the repo is public and Pages is on)
2. Settings → Pages → Source is set to *GitHub Actions*.
3. Set `og:url` and `og:image` in `index.html` to absolute URLs.

If a `.pmtiles` file ever exceeds 100 MB, use option B for that file, or split it by
zoom range into two files.

## Option B: big files on Cloudflare R2, site on GitHub Pages

Do these by hand in the Cloudflare dashboard (free tier: 10 GB storage, no egress fees).

1. **R2 → Create bucket**, named e.g. `winnipeg-contours`, location *Automatic*,
   storage class *Standard*.
2. **Public access.** Either:
   - **Custom domain (recommended):** Bucket → Settings → *Custom Domains* →
     *Connect Domain*, e.g. `tiles.example.ca`. This needs a domain on Cloudflare,
     and Cloudflare's CDN caching then applies.
   - **r2.dev URL (quick test only):** Settings → *Public Development URL* → Enable.
     It is rate-limited and not meant for production traffic.
3. **CORS:** Bucket → Settings → *CORS Policy* → Edit, and paste:

   ```json
   [
     {
       "AllowedOrigins": ["https://YOUR-GITHUB-USER.github.io", "http://localhost:8080"],
       "AllowedMethods": ["GET", "HEAD"],
       "AllowedHeaders": ["range", "if-match"],
       "ExposeHeaders": ["etag", "content-length", "content-range", "accept-ranges"],
       "MaxAgeSeconds": 86400
     }
   ]
   ```

   Range requests need no setting: R2 answers `Range:` with `206 Partial Content`.
4. **Upload** (wrangler handles files up to 300 MB; use `rclone` for larger):

   ```sh
   npx wrangler login
   npx wrangler r2 object put winnipeg-contours/contours.pmtiles \
       --file build/city/contours.pmtiles --remote \
       --content-type application/octet-stream --cache-control "public, max-age=86400"
   npx wrangler r2 object put winnipeg-contours/hillshade.pmtiles \
       --file build/city/hillshade.pmtiles --remote \
       --content-type application/octet-stream --cache-control "public, max-age=86400"
   ```

5. In `site/index.html` set `DATA_BASE = "https://tiles.example.ca/"`.
6. **Check:**
   `curl -sI -H "Origin: https://YOUR-GITHUB-USER.github.io" -H "Range: bytes=0-16383" https://tiles.example.ca/contours.pmtiles`
   should return `206` and `access-control-allow-origin`.

After you replace a file, bump a query string (`contours.pmtiles?v=2`) or purge the
cache. Otherwise clients may combine cached and new byte ranges.

## Option C: z/x/y directory on GitHub Pages

`python contours.py report --area city --keep-zxy` writes `build/city/zxy/` as
**uncompressed** `.pbf` tiles, because GitHub Pages won't send `Content-Encoding: gzip`
for them. Copy it to `site/data/contours/` and set `ZXY = true`. This avoids range
requests altogether, but it means thousands of files in git.
