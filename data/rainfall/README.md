# Rainfall archive

The data collector creates `daily.csv` and `metadata.json` in this directory. Until the workflow has run successfully, **no measured or estimated rainfall values are published**.

- `daily.csv`: `date,precipitation_mm` for a single pilot coordinate; missing rows are not zero.
- `metadata.json`: provider attribution, unit, point coordinates and coverage.

These are **ERA5-based reanalysis estimates from Open-Meteo**, not field rain-gauge observations or watershed-average measurements.
