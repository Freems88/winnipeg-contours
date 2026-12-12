# Winnipeg half-metre contour map. `make` builds the whole city from scratch.
#   make env          create the conda-forge environment (once)
#   make test         Garbage Hill -> the Forks test area
#   make city         whole City of Winnipeg (downloads ~2 GB)
#   make bike         cycling network coloured by grade (after make city)
#   make terrain      small terrain-RGB tiles for the 3D view (~0.2 GB read, no 1 m download)
#   make flood        Red River flood layer (after make city)
#   make search       place search index (addresses, neighbourhoods) into site/data/search
#   make crops        smoothing before/after PNGs
#   make site         copy tiles into site/data for local preview / GitHub Pages
#   make serve        preview at http://localhost:8080 (needs range requests)
#   SIGMA=2 make city   change smoothing (Gaussian sigma in metres; 0 = none)

ENV  ?= winnipeg-contours
RUN  ?= micromamba run -n $(ENV)
SIGMA ?= 3
export SIGMA

.PHONY: all env test city bike terrain flood search crops site serve clean
all: city bike terrain flood search site

env:
	micromamba create -y -f environment.yml

test:
	rm -rf build/test
	$(RUN) python contours.py all --area test --hillshade

city:
	rm -rf build/city
	$(RUN) python contours.py all --area city --hillshade

bike:
	$(RUN) python contours.py bike-grades

terrain:
	$(RUN) python contours.py terrain

flood:
	$(RUN) python contours.py flood

search:
	$(RUN) python contours.py search-index

crops:
	$(RUN) python contours.py smoothing-crops --sigmas 0,2,3,5

site:
	mkdir -p site/data
	cp build/city/contours.pmtiles build/city/hillshade.pmtiles build/city/bike_grades.pmtiles build/city/terrain.pmtiles build/city/flood.pmtiles site/data/

serve:
	cd site && npx --yes http-server -p 8080 -c-1 .

clean:
	rm -rf build site/data
