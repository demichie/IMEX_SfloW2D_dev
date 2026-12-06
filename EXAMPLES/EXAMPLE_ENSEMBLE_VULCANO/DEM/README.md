# Vulcano DSM 2023

Use `vulcano_sea0.zip` containing `vulcano_sea0.asc`, the supplied crop
of the 2023 DSM. Its ESRI ASCII grid has 1804 × 3204 cells at 0.5 m
resolution (WGS 84 / UTM zone 33N). See the [example README](../README.md)
for the survey citations and treatment of marine NoData cells.

From the example directory:

```bash
unzip -n DEM/vulcano_sea0.zip -d DEM
```

If the archive is absent from the checkout, obtain the supplied archive
before running preprocessing. The extracted ASC is ignored by Git.
