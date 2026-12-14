/**
 * =========================================================================
 * Script: 1_stable_data_filtering_s2.js
 * Project: Temporal Segment GEE - Timor-Leste Land Cover Mapping (Sentinel-2)
 *
 * Description:
 * Dedicated CCDC temporal stability filtering for Sentinel-2 (20 m) across
 * target epochs (2025 reference year and 2020-2025 multi-temporal transfer),
 * aligned with 5_end-to-end_sentinel-2.js and src/ccdc/ccdc_sentinel2.js.
 *
 * Key Sentinel-2 Adaptations (vs. Landsat):
 *  1. Uses the 5-tile 20 m Sentinel-2 CCDC mosaic (2019-2025).
 *  2. Uses lowercase CCDC coefficient band names ('nir_coefs', 'swir1_coefs').
 *  3. Verifies continuous segment coverage across seasonal reconstruction dates
 *     (T.wet = year + 0.16 through T.dry = year + 0.65) so no sample is masked
 *     out by ccdc_sentinel2.getSyntheticStack()'s strict [tStart, tEnd] check.
 *  4. Evaluates gradual linear drift (|slope * deltaYears|) on 'nir_coefs' and
 *     'swir1_coefs' to filter out slow non-breakpoint transitions.
 * =========================================================================
 */

var cfg         = require('users/rg2icraf/Luma:config');
var ccdc_module = require('users/rg2icraf/Luma:ccdc_sentinel2');

// 1. Area of Interest & Input Reference / Testing Samples
var aoi = cfg.getAOI();

// Update this asset path to your 2025 ground-truth or testing FeatureCollection
var inputSamples = ee.FeatureCollection('projects/ee-rg2/assets/Ground_Reference_2025_combine');

// 2. Load 5-Tile Sentinel-2 CCDC Mosaic (20 m) — aligned with 5_end-to-end_sentinel-2.js
var s2_ccdc = cfg.loadCCDCTiles(cfg.S2_CCDC_TILES, aoi);

// 3. Stability Hyperparameters (aligned with 5_end-to-end_sentinel-2.js & src/ccdc/core.js)
var T = cfg.T;

// Strict segment inclusion (TOL = 0.0) ensures training/validation samples lie strictly inside
// [tStart, tEnd] without relying on boundary extrapolation. Increase (e.g. 0.25 or cfg.TOL_YEARS)
// if lenient boundary tolerance is desired.
var TOL                  = 0.0;
var CCDC_COEF_SCALE      = cfg.CCDC_COEF_SCALE.own; // Reflectance scaling factor in S2 CCDC run (10000)
var APPLY_SLOPE_FILTER   = true;                    // Filter out slow non-breakpoint succession/drift
var MAX_CUMULATIVE_DRIFT = 0.10;                    // Max allowable |slope * deltaYears| in surface reflectance (0..1)

function buildStabilityBand(startYear, endYear, bandName) {
  return ccdc_module.stableInPeriod(s2_ccdc, startYear, endYear, {
    tolYears:         TOL,
    coefScale:        CCDC_COEF_SCALE,
    applySlopeFilter: APPLY_SLOPE_FILTER,
    maxDrift:         MAX_CUMULATIVE_DRIFT,
    wetFraction:      T.wet,
    dryFraction:      T.dry,
    bandName:         bandName
  });
}

// 4. Build Sentinel-2 Multi-Epoch Stability Stack
// - stable_2025: Single-year stability in 2025 (for 2025 training/testing sample purity)
// - stable_2020: Multi-year stability from 2020 to 2025 (for 2020 accuracy assessment)
var stable2025 = buildStabilityBand(2025, 2025, 'stable_2025');
var stable2020 = buildStabilityBand(2020, 2025, 'stable_2020');

// Most recent confirmed breakpoint year (0 if no confirmed break ever occurred; zero-padded for empty arrays)
var lastBreakYear = ccdc_module.lastBreakDate(s2_ccdc);

var stabilityStack = ee.Image.cat([
  stable2025,
  stable2020,
  lastBreakYear
]);

// 5. Extract Stability Flags onto Sample Features (at 20 m EPSG:32751 native CCDC grid)
var combinedReducer = ee.Reducer.min().forEachBand(
  stabilityStack.select(['stable_2025', 'stable_2020'])
).combine({
  reducer2: ee.Reducer.max().setOutputs(['last_tBreak']),
  sharedInputs: false
});

var samplesWithStability = stabilityStack.reduceRegions({
  collection: inputSamples,
  reducer:    combinedReducer,
  scale:      20,
  crs:        'EPSG:32751',
  tileScale:  4
});

// Filtered subsets
var stableSamples2025 = samplesWithStability.filter(ee.Filter.eq('stable_2025', 1));
var stableSamples2020 = samplesWithStability.filter(ee.Filter.eq('stable_2020', 1));

// 6. Console Diagnostics
print('Total Input Samples (2025):', inputSamples.size());
print('Stable Samples in 2025 (stable_2025 == 1):', stableSamples2025.size());
print('Stable Samples 2020-2025 (stable_2020 == 1):', stableSamples2020.size());
print('Stable 2020-2025 Samples by Class:', stableSamples2020.aggregate_histogram('Class_id'));

// 7. Map Visualization
Map.centerObject(aoi, 9);
var stabVis = {min: 0, max: 1, palette: ['d73027', '1a9850']};
Map.addLayer(stable2025, stabVis, 'S2 CCDC Stability: 2025 Only', false);
Map.addLayer(stable2020, stabVis, 'S2 CCDC Stability: 2020-2025', true);

// 8. Export Annotated Samples (contains stable_2025, stable_2020, last_tBreak)
Export.table.toAsset({
  collection:  samplesWithStability,
  description: 'Samples_TL_S2_2025_with_CCDC_Stability_Flags',
  assetId:     'projects/ee-rg2/assets/Samples/Samples_TL_S2_2025_with_CCDC_Stability_Flags'
});

Export.table.toDrive({
  collection:     samplesWithStability,
  description:    'TL_Sentinel2_Samples_with_Stability_GeoJSON',
  fileNamePrefix: 'TL_Sentinel2_Samples_with_Stability',
  fileFormat:     'GeoJSON'
});
