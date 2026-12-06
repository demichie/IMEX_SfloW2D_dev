# Reykjanes DEM

The committed [`DEM.zip`](DEM.zip) contains the ESRI ASCII
raster used by this example, distributed in the original folder as
`rkns_20240124_20m_isn93_dem_cropped_V2.asc`. The grid has 493 × 415 cells at 20 m
resolution in ISN93, with a NoData value of `-9999`. The archived raster
is byte-for-byte identical to the `DEM.asc` used in the original input.

From `EXAMPLES/EXAMPLE_LAVA_IMO`:

```bash
unzip -n DEM/DEM.zip -d DEM
```

The extracted raster is ignored by Git.
