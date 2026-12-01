# Raster overlap regression

The production `regrid_scalar` kernel averages primitive initial thickness
and erodible-layer rasters over target cells. This regression checks aligned
cells including the last row and column, a conservative whole-raster average,
partial and zero overlap, single-cell axes and the 400-by-1 closed BW example.
It compiles the production geometry module in strict and optimized modes.

```sh
sh TESTS/TEST_RASTER_REGRID/run_test.sh
```

The previous x-axis exclusive upper limit clipped the final raster column.
The corrected limits count cells on both axes and include the final one.
No solver physics or integration tolerance is changed.
