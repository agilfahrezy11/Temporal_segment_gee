var cfg = require('users/rg2icraf/Luma:config');
var landsat_ccdc = require('users/rg2icraf/Luma:ccdc_landsat');

var aoi = cfg.getAOI();
Map.addLayer(aoi, {color: 'FF0000'}, 'AOI Boundary', false);

// Perform CCDC for 2020-2025 (not covered by Global CCDC)
var time_series_landsat = landsat_ccdc.getLandsatTimeSeries(aoi, '2020-01-01', '2026-01-01');

// Determine breakpoint bands ('green' and 'swir1' also enable TMask cloud/shadow outlier filtering)
var tl_ccdc = landsat_ccdc.runLandsatCCDC(
  time_series_landsat,
  {breakpointBands: ['green', 'nir', 'swir1']}
);

// Select essential CCDC temporal boundaries and harmonic coefficients
var selected_ccdc = tl_ccdc.select(['tStart', 'tEnd', 'tBreak', 'changeProb', '.*_coefs']);

// Export to asset (must use 'sample' pyramidingPolicy for array images)
cfg.toAsset(selected_ccdc, 'projects/ee-rg2v2/assets/Landsat_CCDC_TL/CCDC_TL_2020_2025_Landsat', {
  description:      'CCDC_TL_2020_2025_Landsat',
  region:           aoi,
  scale:            cfg.SCALE.Landsat,
  crs:              cfg.DEFAULT_CRS,
  pyramidingPolicy: { '.default': 'sample' }
});

// Load Pre-computed Google Global CCDC Asset for 2005 & 2015 (coefScale = 1 for 0..1 reflectance)
var globalCCDC = ee.ImageCollection('GOOGLE/GLOBAL_CCDC/V1').filterBounds(aoi).mosaic();
var stack2005 = landsat_ccdc.getSyntheticLandsatStack(globalCCDC, 2005.5, true, cfg.TOL_YEARS, cfg.CCDC_COEF_SCALE.global);
var stack2015 = landsat_ccdc.getSyntheticLandsatStack(globalCCDC, 2015.5, true, cfg.TOL_YEARS, cfg.CCDC_COEF_SCALE.global);

