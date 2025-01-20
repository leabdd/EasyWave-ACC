#define HEADER "\neasyWave ver.2023-11-10\n"

#include "../../naaice/naaice_ap2.h"

#include "utilits.h"
#include "cEwPoi.h"
#include "easywave.h"
#include <omp.h>
#include <stdio.h>
#include <sys/time.h>
#include <time.h>

#define POIEXIST (Par.filePoi)

// function to return the elapsed wall clock time in seconds.
double get_wall_time() {
  struct timeval time;
  if (gettimeofday(&time, NULL)) {
    //  Handle error
    return 0;
  }
  return (double)time.tv_sec + (double)time.tv_usec * .000001;
}

#ifndef _OPENMP
#define omp_get_wtime() get_wall_time()
#endif

// currently unused by NAAICE
// if you want to use it, change definition in naaice_ap2.c
// #define LOCAL_IP 10.3.10.41
// #define REMOTE_IP 10.3.10.42

int Imin, Imax, Jmin, Jmax;
real *R6, *C1, *C2, *C3, *C4;
int NLon, NLat;
struct GRIDNODE *Node;

struct EWPARAMS Par; // Control parameters for the run

//========================================================================
int commandLineHelp(void) {
  printf("\nUsage: easyWave  -grid ...  -source ...  -time ... [optional "
         "parameters]\n");
  printf("-grid ...         bathymetry in supported format %s\n",
         OptGrdFormats.listAll());
  printf("-source ...       initial uplift either as file with Okada "
         "parameters, or as grid in supported format\n");
  printf("-time ...         simulation time in [min]\n");
  printf("\nOptional parameters:\n");
  printf("-poi ...          POIs file\n");
  printf("-poi_report       enable POIs loading report, default- disabled\n");
  printf("-dt_progress ...  show simulation progress each ... minutes, "
         "default- %d\n",
         Par.dtOutScrn / 60);
  printf("-dt_out_grid ...  write wave propagation grid each ... minutes, "
         "default- %d\n",
         Par.dtOutGrid / 60);
  printf("-dt_dump ...      make solution dump each ... physical seconds, "
         "default- %d\n",
         Par.dtDump);
  printf("-label ...        model name, default- 'eWave'\n");
  printf("-fmt ...          output grid format, deafult- %s. Supported %s\n",
         Par.fmt2Dout, OptGrdFormats.listAll());
  printf("-dt_out_poi ...   output time step for mariograms in [sec], default- "
         "%d\n",
         Par.dtOutPoi);
  printf("-poi_search_dist ...  in [km], default- %g\n",
         Par.poiSearchDist / 1000);
  printf("-step ...         simulation time step, default- estimated from "
         "bathymetry\n");
  printf("-min_depth        set min water depth, default- %g\n", Par.depthMin);
  printf("-ssh0 ...         non-zero threshold for initial wave. Positive: "
         "value in [m], negative: relative to Hmax. Default- %g\n",
         Par.ssh0Threshold);
  printf("-horizontal       account for horizontal motion yb generation "
         "(\"bathymetry effect\"), default- no\n");
  printf("-ssh_eta ...      threshold to detect first arrival in [m], default- "
         "%g\n",
         Par.sshArrivalThreshold);
  printf("-ssh_clip ...     non-zero threshold to clip propagation area in "
         "[m], default- %g\n",
         Par.sshClipThreshold);

  printf("\nExample:\n");
  printf(
      "\t easyWave -grid gebcoIndonesia.grd  -source fault.inp  -time 120\n\n");

  return -1;
}

int main(int argc, char **argv) {
  char *buf = new char[2048];
  int ierr, argn;
  cOgrd btm, src, ssh, eta, ewh;
  double *sshPoi(NULL);
  cEwPoi poi;

  double start = omp_get_wtime();
  double step, end;

  printf(HEADER);
  Err.setchannel(MSG_OUTFILE);
  Err.setfilename("easywave.err");
  Log.start("easywave.log");
  Log.timestamp_disable();

  // Log command line
  sprintf(buf, "Command line: ");
  for (argn = 1; argn < argc; argn++) {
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
  if (Par.filePoi) {
    Log.print("Loading POIs from %s", Par.filePoi);
    int nOut = Par.dtOutPoi > 0
                   ? (int)(1.5 * Par.timeMax / Par.dtOutPoi)
                   : 0; // timesteps for POI ssh output, esimated with buffer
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
  double simtime;

  struct naa_param_t input_param[] = {
    // All necessary input params for NAA
    {Node, sizeof(struct GRIDNODE) * NLon * NLat, true},
    {&Imin, sizeof(int), true},
    {&Imax, sizeof(int), true},
    {&Jmin, sizeof(int), true},
    {&Jmax, sizeof(int), true},
    {&NLon, sizeof(int), true},
    {&NLat, sizeof(int), true},
    {R6, sizeof(real) * (NLat + 1), true},
    {C1, sizeof(real) * (NLon + 1), true},
    {C2, sizeof(real) * (NLat + 1), true},
    {C3, sizeof(real) * (NLon + 1), true},
    {C4, sizeof(real) * (NLat + 1), true},
    {&Par, sizeof(EWPARAMS), true},
    {&simtime, sizeof(double), false}
  };
  struct naa_param_t output_param[] = {
    // All necessary output params for NAA
    {Node, sizeof(struct GRIDNODE) * NLon * NLat, false},
    {&Imin, sizeof(int), false},
    {&Imax, sizeof(int), false},
    {&Jmin, sizeof(int), false},
    {&Jmax, sizeof(int), false},
  };

  // Setting up NAA
  struct naa_handle *handle =
      (naa_handle *)calloc(1, sizeof(struct naa_handle));
  if (!handle) {
    fprintf(stderr, "Failed to create naa handle. Exiting.\n");
    return -1;
  }

  if (naa_create(1, input_param, 14, output_param, 5, handle)) {
    fprintf(stderr, "Error durning naa_create. Exiting.\n");
    return -1;
  };

  // MAIN TIME LOOP
  Log.print("\nStarting main loop...");
  if (Par.dtOutScrn)
    printf("Step   Model time  Elapsed,sec\n");

  int loop;
  double lastPoi(-Par.dtOutPoi), lastScrn(-Par.dtOutScrn),
      lastGrid(-Par.dtOutGrid), lastDump(0);

  for (simtime = 0., loop = 1; simtime <= Par.timeMax;
       loop++, simtime += Par.dtOutGrid) {

    step = omp_get_wtime();
    double elapsed = step - start;

    // Report progress to standard output
    if (Par.dtOutScrn && ((simtime - lastScrn) >= Par.dtOutScrn)) {
      printf("%4d    %s    %6.1f\n", loop, utlFormatElapsedTime(simtime),
             elapsed);
      lastScrn = simtime;
    }

    // Start Simulation on NAA
    if (naa_invoke(handle)) {
      fprintf(stderr, "Error during naa_invoke. Exiting.\n");
      return -1;
    }
    struct naa_status status;
    naa_wait(handle, &status);

    // 2D output
    if (Par.dtOutGrid && ((simtime - lastGrid) >= Par.dtOutGrid)) {
      int nHour, nMin, nSec, nMsec;
      utlSplitElapsedTime(simtime, nHour, nMin, nSec, nMsec);
      ewKernel_Query_SSH(ssh);
      sprintf(buf, "%s.%2.2dh%2.2d.ssh", Par.modelName, nHour, nMin);
      ssh.write(buf, Par.fmt2Dout);
      lastGrid = simtime;
    }

    // Dump intermediate output for quick analysis (not waiting before the full
    // simulation stops)
    if (Par.dtDump && ((elapsed - lastDump) >= Par.dtDump)) {
      ewKernel_Query_EWH(ewh);
      sprintf(buf, "%s.ewh", Par.modelName);
      ewh.write(buf, Par.fmt2Dout);
      ewKernel_Query_ETA(eta);
      sprintf(buf, "%s.eta", Par.modelName);
      eta.write(buf, Par.fmt2Dout);
      if (POIEXIST)
        poi.dump();
      lastDump = elapsed;
    }

    // Update time series
    if (Par.dtOutPoi && POIEXIST && ((simtime - lastPoi) >= Par.dtOutPoi)) {
      ewKernel_Query_SSH(poi.idxW, sshPoi);
      poi.append(simtime, sshPoi);
      lastPoi = simtime;
    }

  } // main loop
  Log.print("Finishing main loop");

  // Disconnect and clean up NAA
  printf("-- Cleaning Up NAA --\n");
  naa_finalize(handle);
  free(handle);

  if (POIEXIST && Par.dtOutPoi && lastPoi != Par.timeMax) {
    ewKernel_Query_SSH(poi.idxW, sshPoi);
    poi.append(simtime, sshPoi);
  }

  // Final output
  Log.print("Final dump...");

  ewKernel_Query_EWH(ewh);
  sprintf(buf, "%s.ewh", Par.modelName);
  ewh.write(buf, Par.fmt2Dout);
  ewKernel_Query_ETA(eta);
  eta *= 0.01667;
  sprintf(buf, "%s.eta", Par.modelName);
  eta.write(buf, Par.fmt2Dout);
  if (POIEXIST)
    poi.dump();

  end = omp_get_wtime();

  Log.print("Success! Elapsed time %.1f sec\n", ((float)(end - start)));

  delete[] sshPoi;

  return 0;
}
