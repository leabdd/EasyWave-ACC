#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "utilits.h"
#include "easywave.h"


//========================================================================
int ewParams( int argc, char **argv )
{
  int argn;


  // Model name
  if( ( argn = utlCheckCommandLineOption( argc, argv, "label", 3 ) ) != 0 ) {
    if( Par.modelName ) free(Par.modelName);
    Par.modelName = strdup( argv[argn+1] );
  }

  // Bathymetry
  if( ( argn = utlCheckCommandLineOption( argc, argv, "grid", 4 ) ) != 0 ) {
    if( Par.fileBathymetry ) free(Par.fileBathymetry);
    Par.fileBathymetry = strdup( argv[argn+1] );
  }
  else return -1;

  // Source: Okada faults or Surfer grid
  if( ( argn = utlCheckCommandLineOption( argc, argv, "source", 6 ) ) != 0 ) {
    if( Par.fileSource ) free(Par.fileSource);
    Par.fileSource = strdup( argv[argn+1] );
  }
  else return -1;

  // POIs
  if( ( argn = utlCheckCommandLineOption( argc, argv, "poi", 3 ) ) != 0 ) {
    if( Par.filePoi ) free(Par.filePoi);
    Par.filePoi = strdup( argv[argn+1] );
  }

  // 2D output format
  if( ( argn = utlCheckCommandLineOption( argc, argv, "fmt", 3 ) ) != 0 ) {
    if( !OptGrdFormats.chkAvailability(argv[argn+1]) ) return Err.post("Unknown format keyword");
    if( Par.fmt2Dout ) free(Par.fmt2Dout);
    Par.fmt2Dout = strdup( argv[argn+1] );
  }

  // report of POI loading
  if( ( argn = utlCheckCommandLineOption( argc, argv, "poi_report", 7 ) ) != 0 )
    Par.poiReport = 1;

  // Reporting simulation progress, given in min -> sec :: model time
  if( ( argn = utlCheckCommandLineOption( argc, argv, "dt_progress", 7 ) ) != 0 )
    Par.dtOutScrn = atoi(argv[argn+1]) * 60;

  // 2D-wave propagation output, given in min -> sec : model time
  if( ( argn = utlCheckCommandLineOption( argc, argv, "dt_out_grid", 9 ) ) != 0 )
    Par.dtOutGrid = atoi(argv[argn+1]) * 60;

  // POI output interval, given in sec :: model time
  if( ( argn = utlCheckCommandLineOption( argc, argv, "dt_out_poi", 9 ) ) != 0 )
    Par.dtOutPoi = atoi(argv[argn+1]);

  // Periodic dumping of mariograms and cumulative 2D-plots (wavemax, arrival times), given in sec :: physical time
  if( ( argn = utlCheckCommandLineOption( argc, argv, "dt_dump", 5 ) ) != 0 )
    Par.dtDump = atoi( argv[argn+1] );

  // account for horizontal displacements
  if( ( argn = utlCheckCommandLineOption( argc, argv, "horizontal", 5 ) ) != 0 )
    Par.horiz = 1;

  // Time max
  if( ( argn = utlCheckCommandLineOption( argc, argv, "time", 4 ) ) != 0 )
    Par.timeMax = atof(argv[argn+1]) * 60.;
  else return -1;

  // timestep, [sec]
  if( ( argn = utlCheckCommandLineOption( argc, argv, "step", 4 ) ) != 0 )
    Par.timestep = atof(argv[argn+1]);

  // minimal calculation depth, [m]
  if( ( argn = utlCheckCommandLineOption( argc, argv, "min_depth", 9 ) ) != 0 )
    Par.depthMin = atof(argv[argn+1]);

  // POI fitting: max search distance, [km]
  if( ( argn = utlCheckCommandLineOption( argc, argv, "poi_search_dist", 15 ) ) != 0 )
    Par.poiSearchDist = atof(argv[argn+1]) * 1000.;

  // Initial uplift: threshold for initial displacement
  if( ( argn = utlCheckCommandLineOption( argc, argv, "ssh0", 4 ) ) != 0 )
    Par.ssh0Threshold = atof(argv[argn+1]);

  // Threshold for 2-D arrival time (0 - do not calculate), [m]
  if( ( argn = utlCheckCommandLineOption( argc, argv, "ssh_eta", 7 ) ) != 0 )
    Par.sshArrivalThreshold = atof(argv[argn+1]);

  // Threshold for clipping of expanding computational area, [m]
  if( ( argn = utlCheckCommandLineOption( argc, argv, "ssh_clip", 8 ) ) != 0 )
    Par.sshClipThreshold = atof(argv[argn+1]);


  return 0;
}


void ewLogParams(void)
{
  Log.print("\nModel parameters for this simulation:");
  Log.print("timestep: %g sec", Par.timestep);
  Log.print("max time: %g min", (float)Par.timeMax/60);
  Log.print("dt_out_poi: %d sec", Par.dtOutPoi);
  Log.print("poi_report: %s", (Par.poiReport ? "yes" : "no") );
  Log.print("poi_search_dist: %g km", Par.poiSearchDist/1000.);
  Log.print("min_depth: %g m", Par.depthMin);
  Log.print("ssh0: %g", Par.ssh0Threshold);
  Log.print("ssh_arrival: %g m", Par.sshArrivalThreshold);
  Log.print("ssh_clip: %g m", Par.sshClipThreshold);

  return;
}
