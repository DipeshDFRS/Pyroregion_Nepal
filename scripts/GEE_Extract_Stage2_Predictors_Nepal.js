// ==============================================================================
// ALL-IN-ONE STAGE 2 PREDICTOR EXTRACTION FOR NEPAL PYROREGIONS (2001–2025)
// Exports ONE clean CSV (777 rows) -> collapse to 775 unique Unit_IDs in R
// ==============================================================================

// Uncomment if pasting into a brand-new script without the Imports header:
var municipalities = ee.FeatureCollection('projects/fire-nepal-2001-2025/assets/nepal_municipalities');

var nepalBounds = municipalities.geometry().bounds();
var years25     = ee.List.sequence(2001, 2025);

// Stage 1-aligned 3-season filters (no missing Jan–Feb!)
var preMonFilter  = ee.Filter.calendarRange(3, 5, 'month');   // Mar–May (Pre-Monsoon)
var monsoonFilter = ee.Filter.calendarRange(6, 9, 'month');   // Jun–Sep (Monsoon)
var postWinFilter = ee.Filter.or(                             // Oct–Feb (Post-Monsoon / Winter)
  ee.Filter.calendarRange(10, 12, 'month'),
  ee.Filter.calendarRange(1, 2, 'month')
);

// ==============================================================================
// PART 1: FINE-SCALE STATIC / SNAPSHOT LAYERS (Reduced at 100 m)
// ==============================================================================

// 1A. Copernicus GLO-30 DEM (30 m): Elevation, Slope, South-facing %, Ruggedness
var glo30 = ee.ImageCollection('COPERNICUS/DEM/GLO30')
  .filterBounds(nepalBounds)
  .select('DEM');
var demProj = glo30.first().projection();
var dem     = glo30.mosaic().setDefaultProjection(demProj).rename('Elevation_Mean');

var terrain     = ee.Terrain.products(dem);
var slopeMean   = terrain.select('slope').rename('Slope_Mean');
var southAspect = terrain.select('aspect').gte(135)
  .and(terrain.select('aspect').lte(225))
  .multiply(100)
  .rename('South_Aspect_Pct');
var tri30m = dem.reduceNeighborhood({
  reducer: ee.Reducer.stdDev(),
  kernel:  ee.Kernel.square(1, 'pixels')
}).rename('TRI_30m');

// 1B. Protected Areas (WDPA current polygons -> % municipal area covered)
var wdpaNepal = ee.FeatureCollection('WCMC/WDPA/current/polygons')
  .filterBounds(nepalBounds);
var protectedPct = ee.Image(0).byte()
  .paint(wdpaNepal, 100)
  .rename('Protected_Area_Pct');

// 1C. GHSL Population Density (2000 & 2020; native 100 m = 0.01 km^2 -> x100 = people/km^2)
// Compute % change cleanly at municipal level in R to avoid 0/0 pixel artifacts
var pop2000 = ee.ImageCollection('JRC/GHSL/P2023A/GHS_POP')
  .filterDate('2000-01-01', '2001-01-01')
  .first()
  .select('population_count')
  .multiply(100)
  .rename('Pop_Density_2000');

var pop2020 = ee.ImageCollection('JRC/GHSL/P2023A/GHS_POP')
  .filterDate('2020-01-01', '2021-01-01')
  .first()
  .select('population_count')
  .multiply(100)
  .rename('Pop_Density_2020');

var fineStack = ee.Image.cat([
  dem, slopeMean, southAspect, tri30m,
  protectedPct, pop2000, pop2020
]);

// ==============================================================================
// PART 2: 25-YEAR CLIMATOLOGY, MOISTURE, SNOW & ANTHROPOGENIC LAYERS (500 m)
// ==============================================================================

// 2A. CHIRPS Daily Precipitation (2001–2025): Annual, Pre-Monsoon, Post-Monsoon/Winter & CV
var chirps = ee.ImageCollection('UCSB-CHG/CHIRPS/DAILY')
  .filterDate('2001-01-01', '2026-01-01')
  .filterBounds(nepalBounds)
  .select('precipitation');

var chirpsAnnualIC = ee.ImageCollection.fromImages(years25.map(function(y) {
  var s = ee.Date.fromYMD(y, 1, 1);
  var e = ee.Date.fromYMD(ee.Number(y).add(1), 1, 1);
  var yr = chirps.filterDate(s, e);
  return ee.Image.cat([
    yr.sum().rename('Precip_Annual'),
    yr.filter(preMonFilter).sum().rename('Precip_PreMon'),
    yr.filter(postWinFilter).sum().rename('Precip_PostWin')
  ]);
}));

var precipMeans    = chirpsAnnualIC.mean();
var precipPreMonCV = chirpsAnnualIC.select('Precip_PreMon').reduce(ee.Reducer.stdDev())
  .divide(precipMeans.select('Precip_PreMon').max(1e-6))
  .rename('Precip_PreMon_CV');

// 2B. MODIS LST Temperature (MOD11A2, 2001–2025, °C)
var mod11 = ee.ImageCollection('MODIS/061/MOD11A2')
  .filterDate('2001-01-01', '2026-01-01')
  .filterBounds(nepalBounds)
  .map(function(img) {
    var raw = img.select('LST_Day_1km');
    var c = raw.updateMask(raw.gt(0)).multiply(0.02).subtract(273.15).rename('Temp_C');
    return c.copyProperties(img, ['system:time_start']);
  });

var tempAnnualAvg  = mod11.mean().rename('Temp_Annual_Avg');
var tempPreMonAvg  = mod11.filter(preMonFilter).mean().rename('Temp_PreMon_Avg');
var tempPostWinAvg = mod11.filter(postWinFilter).mean().rename('Temp_PostWin_Avg');

// Mean of annual Pre-Monsoon peak temperatures (2001–2025; robust to single-year spikes)
var tempPreMonMax = ee.ImageCollection.fromImages(years25.map(function(y) {
  var s = ee.Date.fromYMD(y, 1, 1);
  var e = ee.Date.fromYMD(ee.Number(y).add(1), 1, 1);
  return mod11.filterDate(s, e).filter(preMonFilter).max();
})).mean().rename('Temp_PreMon_Max');

// 2C. MODIS Evapotranspiration (MOD16A2GF, 2001–2025, mm / 8-day)
var mod16 = ee.ImageCollection('MODIS/061/MOD16A2GF')
  .filterDate('2001-01-01', '2026-01-01')
  .filterBounds(nepalBounds)
  .map(function(img) {
    return img.select('ET').multiply(0.1).rename('ET')
      .copyProperties(img, ['system:time_start']);
  });

var etAnnual  = mod16.mean().rename('ET_Annual');
var etPreMon  = mod16.filter(preMonFilter).mean().rename('ET_PreMon');
var etPostWin = mod16.filter(postWinFilter).mean().rename('ET_PostWin');

// 2D. MODIS NDVI (MOD13A1, 2001–2025, rescaled to 0–1)
var mod13 = ee.ImageCollection('MODIS/061/MOD13A1')
  .filterDate('2001-01-01', '2026-01-01')
  .filterBounds(nepalBounds)
  .map(function(img) {
    return img.select('NDVI').multiply(0.0001).rename('NDVI')
      .copyProperties(img, ['system:time_start']);
  });

var ndviAnnual  = mod13.mean().rename('NDVI_Annual');
var ndviPreMon  = mod13.filter(preMonFilter).mean().rename('NDVI_PreMon');
var ndviPostWin = mod13.filter(postWinFilter).mean().rename('NDVI_PostWin');

// 2E. True Gao (1996) Canopy Liquid Water NDWI (MOD09A1, NIR=B2 vs SWIR1=B6, cloud-masked)
var mod09 = ee.ImageCollection('MODIS/061/MOD09A1')
  .filterDate('2001-01-01', '2026-01-01')
  .filterBounds(nepalBounds)
  .map(function(img) {
    var qa    = img.select('StateQA');
    var clear = qa.bitwiseAnd(3).eq(0).and(qa.bitwiseAnd(4).eq(0));
    var gao   = img.normalizedDifference(['sur_refl_b02', 'sur_refl_b06']).rename('Gao_NDWI');
    return gao.updateMask(clear).copyProperties(img, ['system:time_start']);
  });

var gaoAnnual  = mod09.mean().rename('Gao_NDWI_Annual');
var gaoPreMon  = mod09.filter(preMonFilter).mean().rename('Gao_NDWI_PreMon');
var gaoPostWin = mod09.filter(postWinFilter).mean().rename('Gao_NDWI_PostWin');

// 2F. MODIS Snow Cover (MOD10A1, 2001–2025, Post-Monsoon/Winter NDSI Snow Cover %)
var snowPostWin = ee.ImageCollection('MODIS/061/MOD10A1')
  .filterDate('2001-01-01', '2026-01-01')
  .filterBounds(nepalBounds)
  .filter(postWinFilter)
  .select('NDSI_Snow_Cover')
  .mean()
  .unmask(0)
  .rename('Snow_PostWin_Pct');

// 2G. TerraClimate Fire Weather & Water Balance (2001–2024; Pre-Monsoon Mar–May)
var tcPreMon = ee.ImageCollection('IDAHO_EPSCOR/TERRACLIMATE')
  .filterDate('2001-01-01', '2025-01-01')
  .filterBounds(nepalBounds)
  .filter(preMonFilter);

var preMonVPD  = tcPreMon.select('vpd').mean().multiply(0.01).rename('PreMon_VPD_kPa');
var preMonCWD  = tcPreMon.select('def').mean().multiply(0.1 * 3).rename('PreMon_CWD_mm');   // 3-month seasonal total
var preMonWind = tcPreMon.select('vs').mean().multiply(0.01).rename('PreMon_Wind_ms');
var preMonSoil = tcPreMon.select('soil').mean().multiply(0.1).rename('PreMon_SoilMoist_mm');

// 2H. Anthropogenic / Economic Proxies: VIIRS Nighttime Lights (2013–2024) & Global Human Modification
var viirsNTL = ee.ImageCollection('NOAA/VIIRS/DNB/ANNUAL_V22')
  .filterDate('2013-01-01', '2025-01-01')
  .filterBounds(nepalBounds)
  .select('average_masked')
  .mean()
  .unmask(0)
  .rename('Nightlights_VIIRS');

var humanMod = ee.ImageCollection('CSP/HM/GlobalHumanModification')
  .first()
  .select('gHM')
  .rename('Human_Mod_gHM');

var coarseStack = ee.Image.cat([
  precipMeans, precipPreMonCV,
  tempAnnualAvg, tempPreMonAvg, tempPreMonMax, tempPostWinAvg,
  etAnnual, etPreMon, etPostWin,
  ndviAnnual, ndviPreMon, ndviPostWin,
  gaoAnnual, gaoPreMon, gaoPostWin,
  snowPostWin,
  preMonVPD, preMonCWD, preMonWind, preMonSoil,
  viirsNTL, humanMod
]);

// ==============================================================================
// PART 3: TWO-STAGE ZONAL REDUCTION & SINGLE CSV EXPORT (777 ROWS)
// ==============================================================================

// Step 1: Fine-scale layers at 100 m (retains geometries for Step 2)
var stage1FC = fineStack.reduceRegions({
  collection: municipalities,
  reducer:    ee.Reducer.mean(),
  scale:      100,
  crs:        'EPSG:4326',
  tileScale:  8
});

// Step 2: Append 500 m climatology & anthropogenic layers, save Poly_Area_km2, then strip geometry
var finalFC = coarseStack.reduceRegions({
  collection: stage1FC,
  reducer:    ee.Reducer.mean(),
  scale:      500,
  crs:        'EPSG:4326',
  tileScale:  16
}).map(function(f) {
  return f
    .set('Poly_Area_km2', f.geometry().area(1).divide(1e6))
    .setGeometry(null);
});

Export.table.toDrive({
  collection:  finalFC,
  description: 'Nepal_Stage2_All_GEE_Predictors_2001_2025',
  fileFormat:  'CSV'
});

