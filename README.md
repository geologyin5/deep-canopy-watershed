# DeepCanopy Studio · Watershed Observatory

**Connecting landscape disturbance to watershed health.**

An open-source, research-first platform for exploring rainfall, hydrology, field-measured water quality, and landscape change. The initial pilot focuses on the **Clear Creek watershed, Texas**; the framework is designed for later comparison with tropical Amazonian watersheds.

## Status

**Foundation / pre-validation.** This repository includes a public observatory interface and a reproducible rainfall collector. It **does not yet contain a validated water-quality risk model**, monitoring-station archive or calibrated watershed CDR results. Empty charts and unavailable indicators are intentionally labeled as such.

## What is implemented

- Responsive static observatory with separate **Overview**, **Rainfall**, **Water Quality**, and **Methods** pages.
- Public NOAA-independent precipitation collection via the Open-Meteo historical archive API (ERA5-based reanalysis, not rain-gauge observations).
- Incremental historical backfill, atomic CSV updates, source metadata and coverage reporting.
- GitHub Actions manual and scheduled collection and a no-data-safe website.
- Python standard-library tests of collector transformations and missing-data safeguards.

## Reuse from the Amazon Observatory

The [Amazon Earth Observatory](https://github.com/geologyin5/deep-canopy-observatory) demonstrates archived daily environmental observations, automated data collection, public scientific methods and the original condition–disturbance resistance (CDR) framework. This project follows the same **automation + inspectable archive + openly stated limitations** approach; it does **not** transfer Amazon vegetation calibration or assume that forest CDR represents water quality.

## Quick start

```bash
python -m unittest discover -s tests -v
python scripts/collect_rainfall.py --start 2025-01-01 --end 2025-01-07
python -m http.server 8000
```

Open http://localhost:8000. The collector requires internet access. For a dry test with no requests, run `python scripts/collect_rainfall.py --help`.

To start collection without editing code: open **Actions → Watershed rainfall archive → Run workflow**. The scheduled workflow collects recent data and progressively backfills historical daily precipitation.

## Research guardrails

1. **Watershed boundary:** the current coordinate is a *pilot sampling point* near the Clear Creek/Clear Lake corridor, **not a watershed mean** or a delineated watershed polygon. Basin-wide claims await a verified boundary and appropriate spatial aggregation.
2. **Water quality:** bacteria, oxygen and nutrients require actual station data. Satellite reflectance cannot directly measure bacteria. No fabricated readings.
3. **CDR:** spectral condition and proportional reference retention must be evaluated with explicit vegetation masks, observation thresholds, baseline sensitivity and field-independent validation. It is not interchangeable with ecosystem health.
4. **Attribution:** precipitation is gridded reanalysis. Dates are UTC for this provisional daily archive; users should not directly compare with station local dates without adjustment.
5. **Uncertainty:** missing data remain missing; a missing series is not a zero or an alert.

## Planned phases

- Verify a Clear Creek watershed polygon and monitoring-station identifiers with authoritative source data.
- Import quality-assured H-GAC/TCEQ/USGS measurements with parameter codes, units, QA flags and collection dates.
- Build satellite-derived riparian vegetation trajectories and test CDR sensitivity against conventional indices.
- Evaluate time-lagged relationships with rainfall and station observations using held-out years or stations, uncertainty intervals and confounder controls.
- Add downloadable geospatial results, data provenance and a cross-watershed replication protocol for Amazon field sites.

## Provenance

Rainfall: [Open-Meteo Historical Weather API](https://open-meteo.com/en/docs/historical-weather-api) for ERA5-based historical estimates. Check provider terms and attribution when redistributing outputs. The project is not a government monitoring service, forecast or public safety alert.

Code: MIT licensed. © DeepCanopy Studio.
