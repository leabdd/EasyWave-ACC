#define CONNECTION_PORT 12345

#define Re 6384.e+3  // Earth radius
#define Gravity 9.81 // gravity acceleration

#define MAX_VARS_PER_NODE 9
#define iD 0
#define iH 1    // Height
#define iHmax 2 // Max height
#define iM 3    // Discharge flux in latitude (lambda)
#define iN 4    // Discharge flux in longitude (theta)
#define iR1 5
#define iR2 6
#define iR4 7
#define iTime 8

#define ind(j, i) ((i - 1) * NLat + j - 1)
#define getLon(i) (LonMin + (i - 1) * DLon)
#define getLat(j) (LatMin + (j - 1) * DLat)

#define nodL (nod - NLat)
#define nodR (nod + NLat)
#define nodD (nod - 1)
#define nodU (nod + 1)
#define nodRD (nod + NLat - 1)
#define nodLU (nod - NLat + 1)

#define vTime(i, j) Node[((i) - 1) * NLat + (j) - 1].v[iTime]

typedef double real;

struct GRIDNODE {
  real v[MAX_VARS_PER_NODE];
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
};