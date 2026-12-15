[README.md](https://github.com/user-attachments/files/36391259/README.md)
# New Orleans Hybrid U-Net — Figures 9 and 10

## Scope
This archive supports reproduction of the full-extent mapped built-up transition (Figure 9)
and Landscape Expansion Index (LEI) overview and examples (Figure 10) from the existing
Seed 42 Hybrid U-Net classification masks, 2015–2026. It is not a training or inference archive.
The geographic data represent the full common valid Sentinel-2 scene footprint surrounding
New Orleans, not the clipped city area or the municipal boundary.

## Contents
- `FIGURES/`: Original 600 DPI HEC TIFFs, confirmed pixel-for-pixel against the PNGs
  embedded as Figures 9 and 10 in the revised manuscript; lossless 600 DPI PNG conversions.
- `GEOSPATIAL_OUTPUTS/`: Original full-extent binary epoch masks, transition GeoTIFF,
  and LEI GeoTIFFs for 10, 30 and 50 m. Figure 10 uses the unfiltered 10 m raster.
- `METRICS/`: Original mapped area, transition and patch-level CSVs, and method note.
- `CODES/derivatives.py`: Change/LEI and manuscript figure functions extracted from the
  available New Orleans processing code. The original HEC script file itself was not
  retrieved for byte-level comparison; the supplied routines match the reported method
  and figure dimensions. A new portable command-line wrapper is included.
- `requirements.txt`: Required Python packages. Exact historical package versions
  have not been recovered.

## Run
From the archive root, install dependencies in a Python environment:
```sh
python -m pip install -r requirements.txt
python CODES/reproduce_figures_9_10.py
```
This renders the two figures from the existing transition and LEI rasters in a new
`REGENERATED/` directory. To repeat the change and LEI calculations from the two masks:
```sh
python CODES/reproduce_figures_9_10.py --recalculate --output RECALCULATED
```
Use a machine with adequate RAM (the full grid is 10,980 × 10,980 pixels).
The recalculation mode includes the three neighborhood distances. Figure examples are
selected deterministically from high-density morphology windows in the 10 m LEI raster.
Minor font or rendering differences can occur with package versions. Full regeneration
has not been exercised in the packaging environment because rasterio and pyproj are unavailable.

## Raster coding and units
The original binary epoch mask coding is 1 = non-built, 3 = built, 0 = no data.
Transition coding: 0 = no data, 1 = stable non-built, 2 = gain, 3 = loss,
4 = persistent built. LEI coding: 0 = no mapped LEI class, 1 = infill, 2 = edge
expansion, 3 = outlying. Use the transition raster to distinguish invalid coverage
from valid land without gain. Rasters are on the original 10 m UTM grid (EPSG:32615).

## Mapped results
Common valid area: 11,945.5808 km². Gross gain: 136.7009 km²;
gross loss: 84.5575 km²; net mapped increase: 52.1434 km².
At 10 m, mapped gain proportions are 24.72% infill, 61.70% edge expansion,
and 13.57% outlying. These are mapped estimates, not independent ground-truth
change accuracy. The original figures do not apply the supplementary 0.05 ha MMU.

## Public release
This package is prepared for author review. Confirm publication permissions and the
appropriate license before public GitHub/Zenodo deposit. No license is assumed or
assigned. No trained model weights, raw satellite imagery, independent GTDs, or
unrelated city outputs are included.
