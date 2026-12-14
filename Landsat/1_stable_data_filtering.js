/**
 * =========================================================================
 * Script: 1_stable_data_filtering.js

 *
 * Description:
 * Evaluates CCDC temporal stability across target historical epochs
 * (2020, 2015, 2005, and full 2000-2025) using the unified 5-tile Landsat
 * CCDC mosaic from 5_end-to-end_Landsat.js.
 *
 * Stability Criteria per Epoch [startYear -> 2025]:
 *  1. Zero CCDC breakpoints (tBreak) inside [startYear, endYear].
 *  2. Valid segment coverage within TOL (1 year) at both startYear and 2025,
 *     belonging to the same continuous CCDC segment.
 *  3. Optional gradual-drift filter: cumulative linear trend drift in NIR and
 *     SWIR1 (|slope * deltaYears|) remains below MAX_CUMULATIVE_DRIFT.
 * =========================================================================
 */

var cfg         = require('users/rg2icraf/Luma:config');
var ccdc_module = require('users/rg2icraf/Luma:ccdc_landsat');

// 1. Area of Interest & Input Reference / Testing Samples
var aoi = cfg.getAOI();

// Update this asset path to your uploaded testing / ground-truth FeatureCollection
var inputSamples = ee.FeatureCollection('projects/ee-rg2/assets/Ground_Reference_2025_combine');

// 2. Load 5-Tile Unified Landsat CCDC Mosaic (2000-2025) — aligned with 5_end-to-end_Landsat.js
var landsat_ccdc = cfg.loadCCDCTiles(cfg.LANDSAT_CCDC_TILES, aoi);

// 3. Stability Hyperparameters (aligned with 5_end-to-end_Landsat.js & src/ccdc/core.js)
var TOL                  = cfg.TOL_YEARS;          // Max segment gap tolerance in years (1.0)
var CCDC_COEF_SCALE      = cfg.CCDC_COEF_SCALE.own;// Reflectance scaling factor in custom CCDC run (10000)
var APPLY_SLOPE_FILTER   = true;                   // Filter out slow non-breakpoint succession/drift
var MAX_CUMULATIVE_DRIFT = 0.12;                   // Max allowable |slope * deltaYears| in surface reflectance (0..1)

function buildStabilityBand(startYear, endYear, bandName) {
  return ccdc_module.stableInPeriod(landsat_ccdc, startYear, endYear, {
    tolYears:         TOL,
    coefScale:        CCDC_COEF_SCALE,
    applySlopeFilter: APPLY_SLOPE_FILTER,
    maxDrift:         MAX_CUMULATIVE_DRIFT,
    wetFraction:      cfg.T.wet,
    dryFraction:      cfg.T.dry,
    bandName:         bandName
  });
}

// 4. Build Multi-Epoch Stability Stack (2020, 2015, 2005, 2000) + Latest Break Year
var stable2020 = buildStabilityBand(2020, 2025, 'stable_2020');
var stable2015 = buildStabilityBand(2015, 2025, 'stable_2015');
var stable2005 = buildStabilityBand(2005, 2025, 'stable_2005');
var stable2000 = buildStabilityBand(2000, 2025, 'stable_2000');

// Most recent confirmed breakpoint year (0 if no confirmed break ever occurred; zero-padded for empty arrays)
var lastBreakYear = ccdc_module.lastBreakDate(landsat_ccdc);

var stabilityStack = ee.Image.cat([
  stable2020,
  stable2015,
  stable2005,
  stable2000,
  lastBreakYear
]);

// 5. Extract Stability Flags onto Sample Features
// Uses ee.Reducer.min() for stability flags (so polygon geometries require all internal pixels to be stable)
// and ee.Reducer.max() for last_tBreak. For point geometries, min/max equals the exact pixel value.
var combinedReducer = ee.Reducer.min().forEachBand(
  stabilityStack.select(['stable_2020', 'stable_2015', 'stable_2005', 'stable_2000'])
).combine({
  reducer2: ee.Reducer.max().setOutputs(['last_tBreak']),
  sharedInputs: false
});

var samplesWithStability = stabilityStack.reduceRegions({
  collection: inputSamples,
  reducer: combinedReducer,
  scale: 30,
  crs: 'EPSG:32751',
  tileScale: 4
});

// Filtered subsets per target historical epoch
var stableSamples2020 = samplesWithStability.filter(ee.Filter.eq('stable_2020', 1));
var stableSamples2015 = samplesWithStability.filter(ee.Filter.eq('stable_2015', 1));
var stableSamples2005 = samplesWithStability.filter(ee.Filter.eq('stable_2005', 1));
var stableSamples2000 = samplesWithStability.filter(ee.Filter.eq('stable_2000', 1));

// 6. Console Diagnostics
print('Total Input Samples (2025):', inputSamples.size());
print('Stable Samples (2020-2025):', stableSamples2020.size());
print('Stable Samples (2015-2025):', stableSamples2015.size());
print('Stable Samples (2005-2025):', stableSamples2005.size());
print('Stable Samples (2000-2025):', stableSamples2000.size());
print('Stable 2005-2025 Samples by Class:', stableSamples2005.aggregate_histogram('Class_id'));

// 7. Map Visualization
Map.centerObject(aoi, 9);
var stabVis = {min: 0, max: 1, palette: ['d73027', '1a9850']};
Map.addLayer(stable2020, stabVis, 'CCDC Stability: 2020-2025', false);
Map.addLayer(stable2015, stabVis, 'CCDC Stability: 2015-2025', false);
Map.addLayer(stable2005, stabVis, 'CCDC Stability: 2005-2025', true);

// 8. Export Annotated Samples (contains stable_2020, stable_2015, stable_2005, stable_2000, last_tBreak)
// You can filter by `stable_2020 == 1`, `stable_2015 == 1`, or `stable_2005 == 1` downstream.
Export.table.toAsset({
  collection:  samplesWithStability,
  description: 'Samples_TL_2025_with_CCDC_Stability_Flags',
  assetId:     'projects/ee-rg2/assets/Samples/Samples_TL_2025_with_CCDC_Stability_Flags'
});

Export.table.toDrive({
  collection:     samplesWithStability,
  description:    'TL_Landsat_Samples_with_Stability_GeoJSON',
  fileNamePrefix: 'TL_Landsat_Samples_with_Stability',
  fileFormat:     'GeoJSON'
});

