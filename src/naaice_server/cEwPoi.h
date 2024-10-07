#ifndef EWPOI_H
#define EWPOI_H

#include "cOgrd.h"

#define MODE_FP 1   // as forecast points (ETA, EWH)
#define MODE_TS 2   // as time series (mareogram)
#define POIIDLEN 16
#define BADIDX -999
#define BADSSH -99.

typedef double real;

class cEwPoi
{
public:

  int mode;
  int nPos;     // number of POIs
  int nt;       // current length of ssh-output

  cOgrd *btm;   // related bathymetry

  char **id;    // POI names

  int *idxW;    // indices of the offshore positions
  int *idxC;    // indices of the coastal positions

  double *lon0, *lat0;  // coordinates of initial position guess

  double *tvect;   // time vector
  double **ssh;    // 2D storage of time series nTime*nPoi

  cEwPoi();
  ~cEwPoi();

  int load( const char *fname, cOgrd& btm, int nTime );
  void append( double now_time, double *now_ssh );
  void dump();
  void report();
};

#endif  // EWPOI_H
