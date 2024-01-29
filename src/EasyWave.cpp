#define HEADER "\neasyWave ver.2023-11-10\n"

#include <stdio.h>
#include <time.h>
#include "utilits.h"
#include "easywave.h"
#include "cEwPoi.h"
#include <omp.h>
#include <sys/time.h>

#define POIEXIST ( Par.filePoi )

// function to return the elapsed wall clock time in seconds.
double get_wall_time(){
  struct timeval time;
  if (gettimeofday(&time,NULL)){
    //  Handle error
    return 0;
  }
  return (double)time.tv_sec + (double)time.tv_usec * .000001;
}

#ifndef _OPENMP
#define omp_get_wtime() get_wall_time()
#endif

struct EWPARAMS Par;   // Control parameters for the run

//========================================================================
int commandLineHelp( void )
{
  printf( "\nUsage: easyWave  -grid ...  -source ...  -time ... [optional parameters]\n" );
  printf( "-grid ...         bathymetry in supported format %s\n", OptGrdFormats.listAll() );
  printf( "-source ...       initial uplift either as file with Okada parameters, or as grid in supported format\n" );
  printf( "-time ...         simulation time in [min]\n" );
  printf( "\nOptional parameters:\n" );
  printf( "-poi ...          POIs file\n" );
  printf( "-poi_report       enable POIs loading report, default- disabled\n" );
  printf( "-dt_progress ...  show simulation progress each ... minutes, default- %d\n", Par.dtOutScrn/60 );
  printf( "-dt_out_grid ...  write wave propagation grid each ... minutes, default- %d\n", Par.dtOutGrid/60 );
  printf( "-dt_dump ...      make solution dump each ... physical seconds, default- %d\n", Par.dtDump );
  printf( "-label ...        model name, default- 'eWave'\n" );
  printf( "-fmt ...          output grid format, deafult- %s. Supported %s\n", Par.fmt2Dout, OptGrdFormats.listAll() );
  printf( "-dt_out_poi ...   output time step for mariograms in [sec], default- %d\n", Par.dtOutPoi );
  printf( "-poi_search_dist ...  in [km], default- %g\n", Par.poiSearchDist/1000 );
  printf( "-step ...         simulation time step, default- estimated from bathymetry\n" );
  printf( "-min_depth        set min water depth, default- %g\n", Par.depthMin );
  printf( "-ssh0 ...         non-zero threshold for initial wave. Positive: value in [m], negative: relative to Hmax. Default- %g\n", Par.ssh0Threshold );
  printf( "-horizontal       account for horizontal motion yb generation (\"bathymetry effect\"), default- no\n" );
  printf( "-ssh_eta ...      threshold to detect first arrival in [m], default- %g\n", Par.sshArrivalThreshold );
  printf( "-ssh_clip ...     non-zero threshold to clip propagation area in [m], default- %g\n", Par.sshClipThreshold );

  printf( "\nExample:\n" );
  printf( "\t easyWave -grid gebcoIndonesia.grd  -source fault.inp  -time 120\n\n" );

  return -1;
}


int main( int argc, char **argv )
{
  char *buf = new char [2048];
  int ierr,argn;
  cOgrd btm,src,ssh,eta,ewh;
  double *sshPoi(NULL);
  cEwPoi poi;

  double start = omp_get_wtime();
  double step, end;

  printf(HEADER);
  Err.setchannel(MSG_OUTFILE); Err.setfilename("easywave.err");
  Log.start( "easywave.log" ); Log.timestamp_disable();

  // Log command line
  sprintf(buf, "Command line: ");
  for (argn = 1; argn < argc; argn++)
  {
    strcat(buf, " ");
    strcat(buf, argv[argn]);
  }
  Log.print("%s", buf);

  // Read EW-params: default values may be overriden from the command line
  ierr = ewParams(argc, argv);
  if (ierr)
    return commandLineHelp();

  // Read and pre-process bathymetry
  Log.print("Loading bathymetry from %s", Par.fileBathymetry);
  ierr = ewBathymetry(btm);
  if (ierr)
    return ierr;

  // Load TS POIs -- e.g., buoys, tide gauges
  if (Par.filePoi)
  {
    Log.print("Loading POIs from %s", Par.filePoi);
    int nOut = Par.dtOutPoi > 0 ? (int)(1.5 * Par.timeMax / Par.dtOutPoi) : 0; // timesteps for POI ssh output, esimated with buffer
    ierr = poi.load(Par.filePoi, btm, nOut);
    if (ierr)
      return ierr;
    sshPoi = new double[poi.nPos]; // array to store ssh-snapshots on Pois
  }

  // Load kernel with bathymetry
  ewKernel_LoadGrid(btm);

  // Load instance source
  Log.print("Reading instant source from %s", Par.fileSource);
  ierr = ewSource(btm, src);
  if (ierr)
    return ierr;

  // Load kernel with initial conditions
  ewKernel_LoadSrc(src);

  // Log model parameters
  ewLogParams();

  // MAIN TIME LOOP
  Log.print("\nStarting main loop...");
  if (Par.dtOutScrn)
    printf("Step   Model time  Elapsed,sec\n");

  int loop;
  double simtime, lastPoi(-Par.dtOutPoi), lastScrn(-Par.dtOutScrn), lastGrid(-Par.dtOutGrid), lastDump(0);

  #ifdef _OPENACC
  update();
  #endif

  for (simtime = 0., loop = 1; simtime <= Par.timeMax; loop++, simtime += Par.timestep)
  {

    step = omp_get_wtime();
    double elapsed = step - start;


    // Report progress to standard output
    if( Par.dtOutScrn && ((simtime-lastScrn) >= Par.dtOutScrn) ) {
      printf( "%4d    %s    %6.1f\n", loop, utlFormatElapsedTime(simtime), elapsed );
      lastScrn = simtime;
    }

    ewKernel_Step( simtime );

    // 2D output
    if( Par.dtOutGrid && ((simtime-lastGrid) >= Par.dtOutGrid) ) {
      int nHour,nMin,nSec,nMsec;
      utlSplitElapsedTime( simtime, nHour, nMin, nSec, nMsec );
      ewKernel_Query_SSH( ssh ); sprintf( buf, "%s.%2.2dh%2.2d.ssh", Par.modelName, nHour, nMin ); ssh.write(buf, Par.fmt2Dout);
      lastGrid = simtime;
    }

    // Dump intermediate output for quick analysis (not waiting before the full simulation stops)
    if( Par.dtDump && ((elapsed-lastDump) >= Par.dtDump) ) {
      ewKernel_Query_EWH( ewh ); sprintf( buf, "%s.ewh", Par.modelName ); ewh.write(buf, Par.fmt2Dout);
      ewKernel_Query_ETA( eta ); sprintf( buf, "%s.eta", Par.modelName ); eta.write(buf, Par.fmt2Dout);
      if( POIEXIST ) poi.dump();
      lastDump = elapsed;
    }

    // Update time series
    if( Par.dtOutPoi && POIEXIST && ((simtime-lastPoi) >= Par.dtOutPoi) ) {
      ewKernel_Query_SSH( poi.idxW, sshPoi );
      poi.append( simtime, sshPoi );
      lastPoi = simtime;
    }

  } // main loop
  Log.print("Finishing main loop");

  if( POIEXIST && Par.dtOutPoi && lastPoi != Par.timeMax ) {
    ewKernel_Query_SSH( poi.idxW, sshPoi );
    poi.append( simtime, sshPoi );
  }

  // Final output
  Log.print("Final dump...");

  ewKernel_Query_EWH( ewh ); sprintf( buf, "%s.ewh", Par.modelName ); ewh.write(buf, Par.fmt2Dout);
  ewKernel_Query_ETA( eta ); eta *= 0.01667; sprintf( buf, "%s.eta", Par.modelName ); eta.write(buf, Par.fmt2Dout);
  if( POIEXIST ) poi.dump();

  end = omp_get_wtime();

  // Log.print("Success! Elapsed time %.1f sec\n", ((float)clock())/CLOCKS_PER_SEC );
  Log.print("Success! Elapsed time %.1f sec\n", ((float)(end-start) ));

  delete [] sshPoi;

  return 0;
}

