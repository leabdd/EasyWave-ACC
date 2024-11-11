#include <string.h>
#include "cOgrd.h"

// Boundary conditions
#define BC_RADIATION -100000.
#define BC_REFLECTION -10000.

typedef double real;

struct GRIDNODE {
  real v[9];
  int Imin, Imax, Jmin, Jmax;
};

struct EWPARAMS
{
  char *modelName;
  char *fileBathymetry;
  char *fileSource;
  char *filePoi;
  char *fmt2Dout;
  int poiReport;
  int dtOutScrn;
  int dtOutGrid;
  int dtOutPoi;
  int dtDump;
  int horiz;
  double timeMax;
  double timestep;
  double depthMin;
  double poiSearchDist;
  double ssh0Threshold;
  double sshClipThreshold;
  double sshArrivalThreshold;

  EWPARAMS()
  {
    modelName = strdup("eWave");
    fileBathymetry = NULL;
    fileSource = NULL;
    filePoi = NULL;
    fmt2Dout = strdup("DSBB");
    poiReport = 1;
    dtOutPoi = 30;
    dtDump = 0;
    dtOutScrn = 600;
    dtOutGrid = 600;
    horiz = 0;
    timeMax = 300.;
    timestep = 0.;
    depthMin = 10.;
    poiSearchDist = 50000.;
    ssh0Threshold = -0.01;
    sshClipThreshold = 1.e-5;
    sshArrivalThreshold = 0.001;
  }
};

extern struct EWPARAMS Par;
// extern int Imin, Imax, Jmin, Jmax;
extern real *R6, *C1, *C2, *C3, *C4;
extern int NLon, NLat;
extern struct GRIDNODE *Node;

int ewParams(int argc, char **argv);
void ewLogParams(void);
int ewBathymetry(cOgrd &btm);
int ewSource(cOgrd &btm, cOgrd &src);

// Kernel interaction functions
void ewKernel_Reset();
int ewKernel_LoadGrid(cOgrd &btm);
int ewKernel_LoadSrc(cOgrd &src);
int ewKernel_Step(double mtime);
int ewKernel_Query_SSH(cOgrd &grd);
int ewKernel_Query_SSH(int *idx, double *val);
int ewKernel_Query_EWH(cOgrd &grd);
int ewKernel_Query_EWH(int *idx, double *val);
int ewKernel_Query_ETA(cOgrd &grd);
int ewKernel_Query_ETA(int *idx, double *val);
