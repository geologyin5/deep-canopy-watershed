# DeepCanopy Studio · Watershed Observatory

**Connecting landscape disturbance to watershed health.**

An open-source, research-first platform for exploring rainfall, hydrology, field-measured water quality, and landscape change. The initial pilot focuses on the **Clear Creek watershed, Texas**; the framework is designed for later comparison with tropical Amazonian watersheds.

## Status

**Pilot / pre-validation.** The regional boundary, surface-water station inventory and initial 2023 source results have been retrieved from USGS and EPA. No validated water-quality risk model or calibrated watershed CDR exists.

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

1. **Watershed boundary:** the rainfall coordinate remains a *pilot sampling point* near Clear Creek/Clear Lake, **not a watershed mean**. The water-quality explorer uses the broader USGS HUC10 1204020401, not the precise H-GAC plan boundary. Basin-wide claims await a verified boundary and appropriate spatial aggregation.
2. **Water quality:** bacteria, oxygen and nutrients require actual station data. Satellite reflectance cannot directly measure bacteria. No fabricated readings.
3. **CDR:** spectral condition and proportional reference retention must be evaluated with explicit vegetation masks, observation thresholds, baseline sensitivity and field-independent validation. It is not interchangeable with ecosystem health.
4. **Attribution:** precipitation is gridded reanalysis. Dates are UTC for this provisional daily archive; users should not directly compare with station local dates without adjustment.
5. **Uncertainty:** missing data remain missing; a missing series is not a zero or an alert.

## Planned phases

- Obtain the precise H-GAC plan polygon for a separate spatial mask; the broader USGS HUC10 boundary is already integrated.
- Expand EPA source-record archive and independently compare with H-GAC quality-assured datasets before research-grade analysis.
- Build satellite-derived riparian vegetation trajectories and test CDR sensitivity against conventional indices.
- Evaluate time-lagged relationships with rainfall and station observations using held-out years or stations, uncertainty intervals and confounder controls.
- Add downloadable geospatial results, data provenance and a cross-watershed replication protocol for Amazon field sites.

## Provenance

Rainfall: [Open-Meteo Historical Weather API](https://open-meteo.com/en/docs/historical-weather-api) for ERA5-based historical estimates. Check provider terms and attribution when redistributing outputs. The project is not a government monitoring service, forecast or public safety alert.

Code: MIT licensed. © DeepCanopy Studio.

## Regional geographic explorer and historical water-quality archive

- USGS Watershed Boundary Dataset HUC10 **1204020401**, Clear Creek–Frontal Galveston Bay (771.2 km² in the retrieved WBD record): [official layer](https://hydro-wfs.nationalmap.gov/arcgis/rest/services/wbd/MapServer/5). This is broader than the [H-GAC plan area](https://www.h-gac.com/watershed-based-plans/clear-creek).
- EPA [Water Quality Portal](https://waterqualitydata.epa.gov/webservices_documentation/): discover STORET stations in a WBD bounding box, retain surface-water locations inside the polygon, and independently match TCEQMAIN station identifiers listed in the [H-GAC modeling QAPP](https://www.h-gac.com/getmedia/01fd87da-ac5d-41fc-b12d-9f0c0b5b67bc/Clear-Creek-Modeling-QAPP).
- Initial live pilot: 263 regional locations, 15 matched priority stations, 1,001 source records from 2023. Counts can change as sources are revised.
- Original annual CSV columns, including activity IDs, media, methods, status, qualifiers, detection conditions and units, are retained without imputing missing values or deduplicating possible replicates. The explorer groups by characteristic/fraction/unit but makes no safety or compliance determinations.
- Geographic coordinates use provider values (datum metadata retained; no transformation applied). The regional inventory is not a verified complete plan station list.
- Annual archive begins at 2000; the weekly collector refreshes the current and prior year and backfills two missing historical years (configurable 0–5). A retrieved year is a successful query, not a guarantee of complete records. Older revisions require explicit reruns.
- `data/watersheds/clear-creek/manifest.json` records versioned query URLs, station scope, retrieval times, SHA-256 and record counts. The full annual CSV can be downloaded independently of the website.
- For quality-assured data and local management context consult [H-GAC surface water monitoring data](https://www.h-gac.com/clean-rivers-program/data/surface-water-monitoring-data). WQP data are source observations, not a substitute for project-specific QA. The pilot uses STORET only; USGS flow data and newer WQX profiles are future integrations.
- Run `python -m scripts.collect_watershed --year 2023` for a single-year refresh, or `python -m scripts.collect_watershed --backfill-years 2` for ongoing collection. Config lives in `config/clear-creek.json`; different watershed IDs use separate archive directories. The current frontend is explicitly Clear Creek.
- When Pages is enabled in repository Settings → Pages → GitHub Actions, the publication workflow rebuilds after successful collection. The archive workflows share a write concurrency group.

## Hydrology, regional precipitation and environmental analysis

The 2023 live pilot retrieved **1,198 USGS daily mean records** at three WBD-verified gauges and **1,460 rainfall cell-days** across four distinct ERA5 cells. The modern [USGS OGC API](https://api.waterdata.usgs.gov/docs/ogcapi/) supplies discharge (00060) and gage height (00065), statistic 00003; records preserve source IDs, time series identifiers, approval/qualifiers and original units. No observed data is imputed. Stations or parameters with no values remain unavailable.

Regional precipitation uses Open-Meteo ERA5 (local dates, America/Chicago), distinct returned grid points from regularly sampled WBD interior coordinates. Grid-cell centers can lie outside the boundary; the unweighted complete-cell mean is a spatial proxy rather than area-weighted watershed precipitation or a gauge record. ERA5-Land returned null precipitation in live pilot checks; no substitution of missing values. The original UTC point archive remains separate.

`analysis.html` provides annual rainfall, gauge and water-quality time series, source downloads and an exploratory pairing of preceding seven complete rainfall days with same-day means of qualifying numeric water-quality results. No regulatory or causal conclusions. See Methods for exclusion rules, residual QA requirements and limitations. Paired data include series identifiers and selected rainfall cell. Water-quality series are not mixed across station, characteristic, sample fraction, unit or media.

Run `python -m scripts.collect_environment --year 2023` for one year or use the **Watershed hydrology and regional rainfall** workflow. Weekly runs refresh current and previous years and backfill one older missing year (0–3 configurable). Data remain under `data/environment/clear-creek/`, with SHA-256, query URL and retrieval provenance. Configuration lives in `config/environment-clear-creek.json`. Archive start: 2000; provider availability varies. No API key is currently necessary for tested pilot requests. Open-Meteo attribution: ECMWF ERA5 via Open-Meteo, CC BY 4.0; use subject to upstream terms.

### Quarterly Landsat & riparian archive (experimental)
Run `pip install -r requirements-satellite.txt` and `python -m scripts.collect_satellite --period 2023-Q3`, or enable the **Watershed satellite archive** workflow on main. Scheduled runs occur four times daily (00:17, 06:17, 12:17 and 18:17 UTC). Each requests up to four missing historical quarters plus the latest complete quarter if not yet archived. The scheduler prioritizes 1990–2013, then post-baseline years with existing water-quality archives, then remaining quarters. Scheduled and manual runs use the shared archive write lock; failed runs do not count as completed. When all quarters are archived, no new satellite requests or full derived-map rebuilds are made unless a new completed quarter needs collecting or a derived map is missing. GitHub scheduling and provider constraints may delay collection; resolving a quarter does not guarantee eligible observations. Manual runs default to four historical quarters (adjustable 0–4). A single explicit quarter is useful for a smoke test. The fixed EPSG:32615 grid samples nearest native Landsat pixels at 120 m spacing; no upscaling or area-weighted inference is implied. Up to four Tier 1 scenes are selected by footprint overlap × clear fraction. Source item IDs, unsigned asset URLs, checksums, grid definitions, and the NHDPlus HR network are retained; signing tokens never persist. NPZ stores per-sample NDVI, NBR, QA water frequency, masks and valid scene counts. The map aggregates 10×10 sample blocks; dates with no eligible scenes are explicit.

The CDR implementation uses the Amazon research's spectral score structure, with a same-quarter 1990–2013 reference excluding the evaluated year. Minimum paired baseline observations: 12 years per sample, mean reference NDVI ≥ 0.3 and positive reference score. CDR = clipped target/reference score (0–1); alternate weights 0.5/0.5 and 0.7/0.3 quantify weight sensitivity only. No CDR is reported before baseline eligibility. This is an experimental spectral resistance proxy, not independently validated ecological resistance. Sensor transitions, sparse cloud-free coverage, tides, mixed pixels, scene selection, and historical Landsat 7 SLC-off gaps constrain inference. The QA water flag is not a validated inundation or flood extent product. Land-use change is not inferred from NDVI; a separate validated land-cover product and independent water-quality comparison are future work.

Sources: [USGS Landsat Collection 2](https://www.usgs.gov/landsat-missions/landsat-collection-2-level-2-science-products), [QA bands](https://www.usgs.gov/landsat-missions/landsat-collection-2-quality-assessment-bands), [Microsoft STAC](https://planetarycomputer.microsoft.com/dataset/landsat-c2-l2), [USGS NHDPlus HR](https://www.usgs.gov/national-hydrography/nhdplus-high-resolution). Configuration is separate from the Amazon Observatory; no Amazon files or data are modified.

### Research & validation explorer
The Pages build runs `python -m scripts.build_validation --output _site/data/validation/clear-creek` from the existing archives. No new source requests, secrets or raw-data mutations are necessary. The explorer exposes an all-row CSV and JSON with source SHA-256 values, screening counts, local coverage, field sampling dates/counts and fixed holdout metrics. Exact WQP characteristic/fraction/unit/media strata are retained; only unqualified numeric Final/Actual results are admitted. Duplicate activity/value/day observations are collapsed, daily medians are combined into one quarterly median per station/outcome/media. Unspecified bacterial units (including "None") are not treated as concentration. The selected priority station coordinates use their reported datum. Reporting "Other" as source media does not establish that sample medium has been independently verified.

The primary sample neighborhood is 1 km from the station, with a 500 m sensitivity option; both intersect the hydrologic unit and the 300 m NHDPlus HR stream buffer. Only paired valid NDVI/NBR samples with QA water frequency zero are retained; eligibility requires at least eight land centers and at least 50% of candidate centers observed. This is a conservative local proxy, not an upstream catchment or validated terrestrial habitat. CDR is recomputed at original sampled centers using the four Amazon-matched reference windows on common support; only post-2013 quarters are evaluated, and at least eight locally eligible CDR centers and 50% of local land centers with CDR are required. No spatial extrapolation or missing-value imputation.

Quarterly scatterplots and Spearman rho are descriptive (minimum five stations, no significance testing). Separate held-out experiments compare a seasonal linear baseline against NDVI/NBR, and on an identical CDR-eligible data subset compare the same models plus CDR. One experiment holds out the latest available calendar year; the other holds out fixed 5 km coordinate blocks assigned by SHA-256 modulo 3 and excludes training stations within twice the selected radius of any held-out station. Both require three training years, at least 30 training and 10 test station-quarter rows, five stations per split, and at least two sampling dates per field quarter. Report MAE and RMSE in source units; rank-deficient or unseen-season splits are withheld. Spatial holdout tests transfer across local stations, not independent watershed transfer; temporal holdout tests later archived years, not prospective forecasts. A repeated holdout result is not a fresh independent test if used for subsequent model development. No causal inference, inferential confidence intervals or control for rainfall, flow, tides, wastewater, site geology or sensor differences is claimed. The first pilot is insufficient to meet predictive-validation gates.

### Amazon-matched reference study
The Baselines page mirrors the four Amazon Observatory reference periods and minimum paired valid years exactly: 1990–1994 (4), 1990–1999 (6), 1990–2004 (10), 1990–2013 (15). See the pinned reference configuration in `config/reference-windows.json`. This is a **date-window transfer** only: Clear Creek uses quarterly observations, 120 m sampling, Texas QA and mean baseline NDVI ≥ 0.3 rather than the Amazon annual August and forest eligibility scheme. The original Texas 12-year minimum satellite diagnostic is retained and labeled separately, so archive signatures and raw data remain unchanged.

`python -m scripts.reference_study --output _site/data/reference/clear-creek` builds reference readiness, individual-window statistics and common-support comparisons over post-2013 target quarters. The complete years of a window must resolve (explicit no-data counts as resolved, not valid); each eligible center must meet its paired-year threshold and positive baseline score. All post-reference targets require paired spectral indices and zero QA water frequency. Once all four references have resolved, the common comparison restricts estimates to centers eligible for every window. Compare valid sample count, mean R, fraction R=1, mean signed and absolute difference from the long reference; none alone establish scientific optimality. The validation explorer uses common-support CDR for each of the four windows with the same station-quarter rows and same holdout split. Never choose a model by scores on a holdout then claim independent validation on those same data; use a subsequent independent test or nested design. The workflow recreates reports from existing checksum-verified NPZ files; no extra download is required and no historical data are deleted.

### CDR map explorer
The dedicated CDR map compares the four Amazon-matched reference windows on the existing Texas quarterly systematic sample grid. Individual-reference maps may appear once their window resolves; side-by-side maps and signed A − B differences use all-four common support. Post-2013 only. The normalized deficit is 1 − R, not the absolute disturbance score D. Same-season change compares the current target with the preceding archived **sampled** post-2013 quarter of that season (which may be several years earlier), using the exact intersection of valid centers at both dates. Positive change is not validated ecological recovery. A fixed signed color scale can be expanded; clipped presentation colors do not change numeric values.

Pages generates `python -m scripts.cdr_maps --output _site/data/cdr-map/clear-creek` from the existing checksum-verified archives. The display uses 5×5 sample blocks (~600 m footprint); counts and means are computed on eligible sample centers, not pixel-area or land-cover extent estimates. Block polygons may extend beyond the watershed boundary. The station overlay uses priority WQP locations, alongside optional stream network and watershed outline. GeoJSON exports include the selected view's numeric values and counts, while the raw block GeoJSON includes all available windows/supports. The downloadable multi-band GeoTIFF preserves the projected 120 m systematic sample grid, named bands, nodata and source manifest hash; it is not a native 30 m wall-to-wall product. Missing baseline support produces a readiness entry and no numeric map file. No source dataset or Amazon repository is altered.

### Comparative landscape research (Amazon CDR transfer pilot)

The Landscape explorer uses `config/landscape-research.json`, a reusable watershed, product, class-group and event configuration. It does not modify Amazon code or the existing CDR algorithm. It pins Annual NLCD Collection 1.0 (1985–2023), publicly accessible MRLC mosaic paths documented by the open-source FedData package; the newer 1.2 release reaches 2025 but requester-pays USGS storage is not used and the newer no-cost raster endpoint has not been verified. Do not silently mix releases. Source retrieval is not guaranteed; collection errors are surfaced, and no years are marked collected without a valid categorical raster. The initial local network delivered a truncated TIFF, so live sampling is still to be verified in Actions.

The collector reads original 30 m categorical pixels at the existing 120 m systematic sample centers via a bounded native raster window, not a continuous wall-to-wall estimate. It rejects unexpected class values and incompatible grids and stores source URLs, raster metadata and checksums. The landscape explorer displays dominant 600 m footprints, class counts and matched class transitions between consecutive *archived* years (not necessarily adjacent calendar years). Class change is not evidence of permanence. A pinned source release, grid signature and checksum verification prevent accidental mixing. Missing data are never rendered as zero.

The independently documented event catalogue includes Ike, the 2011 regional dry year, Harvey, the 2021 freeze and Beryl, with links to National Weather Service sources. The design uses event-year, previous-year and following-year **same-calendar-quarter** medians on identical valid, dry sample centers, not immediate before/after event imagery. Event-year medians can include dates both before and after the event. These are descriptive comparisons, not causal attribution, verified recovery, or local damage records. The satellite scheduler reserves baseline collection priority before event-period quarters, then other field-overlap years. Event study metrics include NDVI, NBR and weighted spectral score; CDR is reported only after the independent historical reference resolves and all three targets are outside the longest reference. Previous-year land class is used for stratification; the same masks are used across periods and class coverage can be incomplete. NLCD is derived from Landsat and is independent product context but not independent ground truth. Future work: alternative product and aerial/field validation, event-specific inundation beyond existing QA water exclusion, matched controls, and class stability during the reference period. The original CDR map remains unchanged.

`python -m scripts.landscape_research --collect --backfill 4` queues at most four missing years from the pinned release; `--year YYYY` selects a specific year. `python -m scripts.landscape_research --output /tmp/landscape` rebuilds static maps and the source-linked report without downloading data. GitHub Actions schedules collection twice daily in the same archive-write concurrency group as other collectors. Source errors fail the run after preserving any validated completed years; no paid credentials or fabricated classifications are used.
