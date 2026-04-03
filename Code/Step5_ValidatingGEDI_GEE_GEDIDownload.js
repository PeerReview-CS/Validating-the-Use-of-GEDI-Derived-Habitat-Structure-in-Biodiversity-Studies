/*******************************************************************************
 * This Code is part of the research paper titled: Validating the Use of GEDI-Derived Habitat Structure in Biodiversity Studies

 * Step 5
 * 
 * This code uses Breeding Bird Survey Routes to first gather overlapping GEDI Level-2B footprint data and then summarizes it and downloads these data for further analysis in R.
 * Subsequent code and further information can be found on GitHub: https://github.com/ColinPSweeney/Validating-the-Use-of-GEDI-Derived-Habitat-Structure-in-Biodiversity-Studies.git 
 * 
 * Purpose:
 * 1) Derive structural metrics derived from GEDI Level-2B for BBS Routes 
 * 2) To download the derived raster layers for further analysis in R 
 * 
 * Imports
 * var imageCollection: ImageCollection LARSE/GEDI/GEDI02_B_002_MONTHLY
 * var BBS_Routes: Table users/.../BBS_routes_1kmBuffer_forest_LiDARMatch_4yrs
 * 
 ******************************************************************************/

// Create variables -----------------------------------------------------------
// Area of interest: Define by geometry of BBS Route(s)
// Select Single BBS Route to test 
var RTENOs = BBS_Routes.aggregate_array('RTENO')
// print(RTENOs)

// Study period.
var startYear_Num = 2016;
var endYear_Num = 2023;

// Output objects 
var HtSt_PAVD_output = ee.Image()

var Understory_PAVD_output = ee.Image()
var Midstory_PAVD_output = ee.Image()
var SubCanopy_PAVD_output = ee.Image()
var Canopy_PAVD_output = ee.Image()


// list of bands per height strata 
var PAVDbands_Canopy_List = [
    "pavd_z5","pavd_z6", "pavd_z7","pavd_z8", 
    "pavd_z9","pavd_z10", "pavd_z11","pavd_z12", 
    "pavd_z13","pavd_z14","pavd_z15","pavd_z16",
    "pavd_z17","pavd_z18","pavd_z19","pavd_z20",
    "pavd_z21","pavd_z22","pavd_z23","pavd_z24",
    "pavd_z25","pavd_z26","pavd_z27","pavd_z28","pavd_z29"
  ];

var PAVDbands_SubCanopy_List = [
    "pavd_z3","pavd_z4"
  ];

var PAVDbands_Midstory_List = [
    "pavd_z1","pavd_z2"
  ];

var PAVDbands_Understory_List = [
    "pavd_z0"
  ];
  
//var startMonth_Num = 4;
//var endMonth_Num = 10;
      var prj_25m = {
      crs: "EPSG:4326",
      scale: 25
    };

// Filter steps: --------------------------------
  // 1). Filter out poor quality beams (quality flag/degrade flag)
  // 2). Filter by time (nighttime)
  // 3). Filter by Power vs Coverage beams
  // 4). Filter by sensistivity
  // 5). Filter by nighttime 
  
// Mask GEDI Level-2B data. --------
  var Mask_L2B = function(L2B_Img) {
    
    // Filter out poor quality data ------
    // l2b_quality_flag: Flag simpilfying selection of most useful data for Level 2B
    var qualityMask_Img = L2B_Img.select("l2b_quality_flag")
      .eq(1);
    // degrade_flag: Greater than zero if the shot occurs during a degrade period, zero otherwise.
    var degradeMask_Img = L2B_Img.select("degrade_flag")
      .eq(0);
      
 //   // Filter out daytime data ------
 //   // Use GEDI data acquired at night.
     var solarMask_Img = L2B_Img.select("solar_elevation")
       .lt(0);
 //   
 //   // High penetration sensitivity.
     var sensitivity_Img = L2B_Img.select("sensitivity");
   
 // How much energy gets to the ground (impacts ground height estimation)
     var sensitivityMask_Img = sensitivity_Img
       .gt(0.90)
       .and(sensitivity_Img.lte(1));
 
 //   // Full-power beams.
 //   var beamID_Img = L2B_Img.select("beam");
 //   
 //   var fullPowerMask_Img = beamID_Img.eq(5)
 //     .or(beamID_Img.eq(6))
 //     .or(beamID_Img.eq(8))
 //     .or(beamID_Img.eq(11));
 //   
 //   // Whether the L2B algorithm is run.
      var l2bAlgorithmMask_Img = L2B_Img
        .select("algorithmrun_flag")
        .eq(1);
 //   
    // Create Output 
    return L2B_Img.updateMask(qualityMask_Img)
      .updateMask(degradeMask_Img)
      .updateMask(solarMask_Img)
      .updateMask(sensitivityMask_Img)
      //.updateMask(fullPowerMask_Img)
      .updateMask(l2bAlgorithmMask_Img);
  };


// GEDI Level-2B data located within the AOI and
//   collected during the study period.
var studyPeriod_AOI_Filter = ee.Filter.and(
  // Filter by geometry 
  // ee.Filter.bounds(AOI_Geom),
  ee.Filter.bounds(BBS_Routes),
  
  // filter by year
  ee.Filter.calendarRange({
    start: startYear_Num, 
    end: endYear_Num, 
    field: "year"
  })// ,
  // filter by month 
  // ee.Filter.calendarRange({
  //   start: startMonth_Num, 
  //   end: endMonth_Num, 
  //   field: "month"
  // })
);


/*******************************************************************************
 * Load in GEDI data, filtering by area and time *
 ******************************************************************************/
// Create a object of filtered GEDI L2B ----------------------------------------
// Load in GEDI data, filter by time period and area of interest (Cont USA roughly)
var L2B_IC = ee.ImageCollection(
  "LARSE/GEDI/GEDI02_B_002_MONTHLY")
  .filter(studyPeriod_AOI_Filter);
  
// GEDI data preprocessing. -----------------------------------------------------
// Filter data by quality, select only PAVD layers, select only midian values (if spatial overlap), multiply by 5 to go from PAVD to LAI
var preprocessedL2B_IC = L2B_IC
  .map(Mask_L2B).select('pavd.*').median().multiply(5);



// Create 4 strata layers ------------------------------------------------------
   // Understory (0-5m) ---
   var Understory_PAVD =  preprocessedL2B_IC //L2B_IC //
   .select(PAVDbands_Understory_List).reduce(ee.Reducer.sum()).setDefaultProjection(prj_25m);
   // .median().multiply(5).clip(AOI_Geom).toFloat();
   //.clip(AOI_Geom).toFloat();
  
    // Mistory (5-15m) ---
    var Midstory_PAVD = preprocessedL2B_IC // L2B_IC // 
    .select(PAVDbands_Midstory_List).reduce(ee.Reducer.sum()).setDefaultProjection(prj_25m);
    // .median().multiply(5).clip(AOI_Geom).toFloat();
    // .clip(AOI_Geom).toFloat();

    // SubCanopy (15-25m) ---
    var SubCanopy_PAVD = preprocessedL2B_IC // L2B_IC // 
    .select(PAVDbands_SubCanopy_List).reduce(ee.Reducer.sum()).setDefaultProjection(prj_25m);
    // .median().multiply(5).clip(AOI_Geom).toFloat();
    // .clip(AOI_Geom).toFloat();
      
    // Canopy (>25m) ---
    var Canopy_PAVD = preprocessedL2B_IC // L2B_IC // 
    .select(PAVDbands_Canopy_List).reduce(ee.Reducer.sum()).setDefaultProjection(prj_25m);
    //.median().multiply(5).clip(AOI_Geom).toFloat();
    // .clip(AOI_Geom).toFloat();

// Test Print ---
print(Understory_PAVD)
print(Midstory_PAVD)
print(SubCanopy_PAVD)
print(Canopy_PAVD)


//   Map.addLayer(Canopy_PAVD.select("sum"),
//   //Map.addLayer(L2B_IC.select("pavd_z0"), 
//      {
//        min: 0,
//        max: 3,
//        palette: ["0000FF", "FFFFFF", "FF0000"]
//      }, 
//      "Canopy_PAVD");
//   
//   Map.addLayer(SubCanopy_PAVD.select("sum"),
//   //Map.addLayer(L2B_IC.select("pavd_z0"), 
//      {
//        min: 0,
//        max: 3,
//        palette: ["0000FF", "FFFFFF", "FF0000"]
//      }, 
//      "SubCanopy_PAVD");
//  
//  Map.addLayer(Midstory_PAVD.select("sum"),
//   //Map.addLayer(L2B_IC.select("pavd_z0"), 
//      {
//        min: 0,
//        max: 3,
//        palette: ["0000FF", "FFFFFF", "FF0000"]
//      }, 
//      "Midstory_PAVD");
//  
//  Map.addLayer(Understory_PAVD.select("sum"),
//   //Map.addLayer(L2B_IC.select("pavd_z0"), 
//      {
//        min: 0,
//        max: 3,
//        palette: ["0000FF", "FFFFFF", "FF0000"]
//      }, 
//      "Understory_PAVD");


// -----------------------------------------------------------------------
// Loop through each RTENO
// -----------------------------------------------------------------------

for(var i=0; i<250; i++){
// for(var i=0; i<10; i++){ // Test with 10 first 
// for(var i=10; i<250; i++){ // Complete the rest
  // print(RTENOs.get(i))
  
  var AOI_Geom = BBS_Routes.filter(ee.Filter.eq('RTENO', RTENOs.get(i) ));
  // var AOI_Geom = BBS_Routes.first().geometry();
  // var AOI_Geom = BBS_Routes.filter(ee.Filter.eq('RTENO', 2012));
  // var AOI_Geom = BBS_Routes.filter(ee.Filter.eq('RTENO', RTENOs.get(i) ));
  // print(AOI_Geom)

var bandname_temp = ee.String('RTENO_').cat(ee.Number(RTENOs.get(i)).toInt());

/*******************************************************************************
 * 1) Calculate PAVD at each height bin for each BBS route *
 ******************************************************************************/

  // ------------------------------------------------------------------------
  // Calculate the PAVD for each height strata 
  // ------------------------------------------------------------------------
  // First, Create lists of bands to be included in each height strata:
  // Second, Filter out list of 
  
//  // PAVD bands for each height Strata ---------------------
    // Understory (0-5m) ---
    // Now that list of band(s)is defined, select only bands of interest
    var Understory_PAVD_clip =  Understory_PAVD // preprocessedL2B_IC //L2B_IC //
    //.select(PAVDbands_Understory_List)
    // .median().multiply(5).clip(AOI_Geom).toFloat();
    .clip(AOI_Geom).rename(bandname_temp);
    // .toFloat();
    
    // Mistory (5-15m) ---
    var Midstory_PAVD_clip = Midstory_PAVD // preprocessedL2B_IC // L2B_IC // 
    // .select(PAVDbands_Midstory_List).reduce(ee.Reducer.sum())
    // .median().multiply(5).clip(AOI_Geom).toFloat();
    .clip(AOI_Geom).rename(bandname_temp);
    // .toFloat();
//  
    // SubCanopy (15-25m) ---
    var SubCanopy_PAVD_clip = SubCanopy_PAVD // preprocessedL2B_IC // L2B_IC // 
    // .select(PAVDbands_SubCanopy_List)
    // .median().multiply(5).clip(AOI_Geom).toFloat();
    .clip(AOI_Geom).rename(bandname_temp);
    // .toFloat();
      
    // Canopy (>25m) ---
    var Canopy_PAVD_clip = Canopy_PAVD // preprocessedL2B_IC // L2B_IC // 
    // .select(PAVDbands_Canopy_List)
    //.median().multiply(5).clip(AOI_Geom).toFloat();
    .clip(AOI_Geom).rename(bandname_temp);
    // .toFloat();


// ------------------------------------------------------
// 250 objects export version
// Agregate height strata into ImageCollection
var PAVD_4Strata_RTE = ee.Image(Understory_PAVD_clip).addBands(Midstory_PAVD_clip)
                                                     .addBands(SubCanopy_PAVD_clip)
                                                     .addBands(Canopy_PAVD_clip)
                                                     .toFloat();

// var HtSt_PAVD = preprocessedL2B_IC // L2B_IC // 
//   // .median().multiply(5).clip(AOI_Geom).toFloat();
//   .clip(AOI_Geom).toFloat();
// print(HtSt_PAVD)

   // Export
        Export.image.toDrive({ image: PAVD_4Strata_RTE, 
        description: 'PAVD_4Strata_RTENO_' + RTENOs.get(i).getInfo(), 
        fileNamePrefix: 'PAVD_4Strata_RTENO_' + RTENOs.get(i).getInfo(),
        folder: 'GEDI_Export',
        region: AOI_Geom.bounds(),
        scale: prj_25m.scale,
        crs: prj_25m.crs,
        maxPixels: 1e13,
        skipEmptyTiles: true
        });
      
// ------------------------------------------------------  

// ------------------------------------------------------
// 4 objects export version: 4 Height Strata for all Cont USA
//   Understory_PAVD_output = Understory_PAVD_output.addBands(Understory_PAVD_clip);
//   Midstory_PAVD_output = Midstory_PAVD_output.addBands(Midstory_PAVD_clip);
//   SubCanopy_PAVD_output = SubCanopy_PAVD_output.addBands(SubCanopy_PAVD_clip);
//   Canopy_PAVD_output = Canopy_PAVD_output.addBands(Canopy_PAVD_clip);
// ------------------------------------------------------  

// ------------------------------------------------------
// 1 object export version (in progress)
//   HtSt_PAVD_output = HtSt_PAVD_output.addBands(HtSt_PAVD)
// ------------------------------------------------------

} // End of for loop: RTENOs[i]




// -----------------------------------------------------------------------------
// Code for exporting 4 layers -------------------------------------------------

//   // Remove dummy "constant" and convert to float 
//   Understory_PAVD_output = Understory_PAVD_output.select('RTENO.*').toFloat();
//   Midstory_PAVD_output = Midstory_PAVD_output.select('RTENO.*').toFloat();
//   SubCanopy_PAVD_output = SubCanopy_PAVD_output.select('RTENO.*').toFloat();
//   Canopy_PAVD_output = Canopy_PAVD_output.select('RTENO.*').toFloat();
//   
//   print(Understory_PAVD_output)
//   print(Midstory_PAVD_output)
//   print(SubCanopy_PAVD_output)
//   print(Canopy_PAVD_output)
//   
//   
//   // Export objects --------------------------------------
//   Export.image.toDrive({ image: Understory_PAVD_output , 
//        description: 'Understory_PAVD_output', 
//        fileNamePrefix: 'Understory_PAVD_output',
//        folder: 'GEDI_Export',
//        region: BBS_Routes.bounds(),
//        scale: prj_25m.scale,
//        crs: prj_25m.crs,
//        maxPixels: 1e13,
//        skipEmptyTiles: true
//        });
//        
//   Export.image.toDrive({ image: Midstory_PAVD_output , 
//        description: 'Midstory_PAVD_output', 
//        fileNamePrefix: 'Midstory_PAVD_output',
//        folder: 'GEDI_Export',
//        region: BBS_Routes.bounds(),
//        scale: prj_25m.scale,
//        crs: prj_25m.crs,
//        maxPixels: 1e13,
//        skipEmptyTiles: true
//        });
//        
//   Export.image.toDrive({ image: SubCanopy_PAVD_output , 
//        description: 'SubCanopy_PAVD_output', 
//        fileNamePrefix: 'SubCanopy_PAVD_output',
//        folder: 'GEDI_Export',
//        region: BBS_Routes.bounds(),
//        scale: prj_25m.scale,
//        crs: prj_25m.crs,
//        maxPixels: 1e13,
//        skipEmptyTiles: true
//        });
//        
//   Export.image.toDrive({ image: Canopy_PAVD_output , 
//        description: 'Canopy_PAVD_output', 
//        fileNamePrefix: 'Canopy_PAVD_output',
//        folder: 'GEDI_Export',
//        region: BBS_Routes.bounds(),
//        scale: prj_25m.scale,
//        crs: prj_25m.crs,
//        maxPixels: 1e13,
//        skipEmptyTiles: true
//        });
// -----------------------------------------------------------------------------

// HtSt_PAVD_output


// -----------------------------------------------------------------------------
// TEST: MAPING TO SEE IF IT WORKS
// Map.addLayer(AOI_Geom, 
//     {
//       color: "FF0000"
//     }, 
//     "AOI_Geom");

// Map.addLayer(L2B_MedianVariables_Img.select("pavd_z0"),
// //Map.addLayer(L2B_IC.select("pavd_z0"), 
//    {
//      min: 0,
//      max: 3,
//      palette: ["0000FF", "FFFFFF", "FF0000"]
//    }, 
//    "L2B_IC.first");
    
//  Map.addLayer(HtSt_PAVD.select("pavd_z0"),
//  //Map.addLayer(L2B_IC.select("pavd_z0"), 
//     {
//       min: 0,
//       max: 3,
//       palette: ["0000FF", "FFFFFF", "FF0000"]
//     }, 
//     "HtSt_PAVD_clipped");

// Map.addLayer(Understory_PAVD.select("pavd_z0"),
// //Map.addLayer(L2B_IC.select("pavd_z0"), 
//    {
//      min: 0,
//      max: 3,
//      palette: ["0000FF", "FFFFFF", "FF0000"]
//    }, 
//    "Understory_PAVD");
//    
// Map.addLayer(Midstory_PAVD.select("pavd_z2"),
// //Map.addLayer(L2B_IC.select("pavd_z0"), 
//    {
//      min: 0,
//      max: 3,
//      palette: ["0000FF", "FFFFFF", "FF0000"]
//    }, 
//    "Midstory_PAVD");
//

// Export to base Google Drive  ----------------------------------
//    var prj_25m = {
//      crs: "EPSG:4326",
//      scale: 25
//    };
    
//     Export.image.toDrive({ image: HtSt_PAVD , 
//     description: 'exportToDrive', 
//     fileNamePrefix: 'HtSt_PAVD',
//     folder: 'GEDI_Export',
//     region: AOI_Geom.bounds(),
//     scale: prj_25m.scale,
//     crs: prj_25m.crs,
//     maxPixels: 1e13,
//     skipEmptyTiles: true
//     });

