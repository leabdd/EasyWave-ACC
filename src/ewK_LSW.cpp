// Time stepping
#include <stdio.h>
#include <stdlib.h>

#include "utilits.h"
#include "cOgrd.h"
#include "easywave.h"

#define Re 6384.e+3   // Earth radius
#define Gravity 9.81  // gravity acceleration

#define MAX_VARS_PER_NODE 9
#define iD 0
#define iH 1     // Height
#define iHmax 2  // Max height
#define iM 3     // Discharge flux in latitude (lambda)
#define iN 4     // Discharge flux in longitude (theta)
#define iR1 5
#define iR2 6
#define iR4 7
#define iTime 8

typedef double real;

struct GRIDNODE {
  real v[MAX_VARS_PER_NODE];
};

static int NLon, NLat;
static double LonMin, LonMax, LatMin, LatMax;
static double DLon, DLat;  // steps in grad
static double Dx, Dy;      // steps in m, dx must be multiplied by cos(y) before use
static struct GRIDNODE *Node;
static real *R6;  // cos(theta)
static real *C1;
static real *C2;
static real *C3;
static real *C4;
static int Imin;
static int Imax;
static int Jmin;
static int Jmax;

#define ind(j, i) ((i - 1) * NLat + j - 1)
#define getLon(i) (LonMin + (i - 1) * DLon)
#define getLat(j) (LatMin + (j - 1) * DLat)

#define nodL (nod - NLat)
#define nodR (nod + NLat)
#define nodD (nod - 1)
#define nodU (nod + 1)
#define nodRD (nod + NLat - 1)
#define nodLU (nod - NLat + 1)

#define vTime(i, j) Node[((i)-1) * NLat + (j)-1].v[iTime]

//===================================
// Reset computational kernel to zero values but keep grid parameters
void ewKernel_Reset() {
  for (int j = 1; j <= NLat; j++) {
    for (int i = 1; i <= NLon; i++) {
      int m = ind(j, i);

      Node[m].v[iTime] = -1.;
      Node[m].v[iH] = Node[m].v[iHmax] = Node[m].v[iM] = Node[m].v[iN] = 0.;
      vTime(i, j) = -1.;
    }
  }
  Imin = NLon;
  Imax = 1;
  Jmin = NLat;
  Jmax = 1;

  return;
}

//================= Load kernel with bathymetry ==================
int ewKernel_LoadGrid(cOgrd &btm) {
  int i, j, m;
  struct GRIDNODE *nod;

  NLon = btm.nx;
  NLat = btm.ny;

  // allocate memory for GRIDNODE structure and for caching arrays
  Node = (struct GRIDNODE *)malloc(sizeof(struct GRIDNODE) * NLon * NLat);
  if (!Node) return Err.post(Err.msgAllocateMem());
  memset(Node, 0, sizeof(struct GRIDNODE) * NLon * NLat);
  R6 = (real *)malloc(sizeof(real) * (NLat + 1));
  C1 = (real *)malloc(sizeof(real) * (NLon + 1));
  C3 = (real *)malloc(sizeof(real) * (NLon + 1));
  C2 = (real *)malloc(sizeof(real) * (NLat + 1));
  C4 = (real *)malloc(sizeof(real) * (NLat + 1));
  if (!C1 || !C2 || !C3 || !C4) return Err.post(Err.msgAllocateMem());

  LonMin = btm.xmin;
  LonMax = btm.xmax;
  LatMin = btm.ymin;
  LatMax = btm.ymax;

  DLon = (LonMax - LonMin) / (NLon - 1);  // in degrees
  DLat = (LatMax - LatMin) / (NLat - 1);

  Dx = Re * g2r(DLon);  // in m along the equator
  Dy = Re * g2r(DLat);

  // Transfer bathymetry into the working structure
  for (j = 1; j <= NLat; j++) {
    for (i = 1; i <= NLon; i++) {
      m = ind(j, i);
      Node[m].v[iD] = btm(i - 1, j - 1);
      Node[m].v[iH] = Node[m].v[iHmax] = Node[m].v[iM] = Node[m].v[iN] = 0.;
      Node[m].v[iTime] = -1.;
    }
  }

  // Calculate caching grid parameters for speedup
  for (j = 1; j <= NLat; j++) {
    R6[j] = cosdeg(LatMin + (j - 0.5) * DLat);
  }

  for (i = 1; i <= NLon; i++) {
    for (j = 1; j <= NLat; j++) {
      nod = &Node[ind(j, i)];

      if (nod->v[iD] < 0) continue;

      nod->v[iR1] = Par.timestep / Dx / R6[j];

      if (i != NLon) {
        if (nodR->v[iD] > 0)
          nod->v[iR2] = 0.5 * Gravity * Par.timestep / Dx / R6[j] *
                        (nod->v[iD] + nodR->v[iD]);
      } else
        nod->v[iR2] =
            0.5 * Gravity * Par.timestep / Dx / R6[j] * nod->v[iD] * 2;

      if (j != NLat) {
        if (nodU->v[iD] > 0)
          nod->v[iR4] =
              0.5 * Gravity * Par.timestep / Dy * (nod->v[iD] + nodU->v[iD]);
      } else
        nod->v[iR4] = 0.5 * Gravity * Par.timestep / Dy * nod->v[iD] * 2;
    }
  }

  for (i = 1; i <= NLon; i++) {
    C1[i] = 0;
    if (Node[ind(1, i)].v[iD] > 0)
      C1[i] = 1. / sqrt(Gravity * Node[ind(1, i)].v[iD]);
    C3[i] = 0;
    if (Node[ind(NLat, i)].v[iD] > 0)
      C3[i] = 1. / sqrt(Gravity * Node[ind(NLat, i)].v[iD]);
  }

  for (j = 1; j <= NLat; j++) {
    C2[j] = 0;
    if (Node[ind(j, 1)].v[iD] > 0)
      C2[j] = 1. / sqrt(Gravity * Node[ind(j, 1)].v[iD]);
    C4[j] = 0;
    if (Node[ind(j, NLon)].v[iD] > 0)
      C4[j] = 1. / sqrt(Gravity * Node[ind(j, NLon)].v[iD]);
  }
  //copies R6, C1-4 into the GPU for further usage
  #pragma acc enter data copyin(R6[:NLat + 1], C1[:NLon + 1], C2[:NLat + 1], C3[:NLon + 1], C4[:NLat + 1])

  return 0;
}

//================= Reload kernel with new initial conditions ==================
int ewKernel_LoadSrc(cOgrd &src) {\

  int i, j, m;

  Imin = NLon;
  Imax = 1;
  Jmin = NLat;
  Jmax = 1;
  for (j = 1; j <= NLat; j++) {
    for (i = 1; i <= NLon; i++) {
      m = ind(j, i);

      if (Node[m].v[iD] > 0)
        Node[m].v[iH] = src(i - 1, j - 1);
      else
        Node[m].v[iH] = 0;
      Node[m].v[iTime] = -1.;
      Node[m].v[iHmax] = Node[m].v[iM] = Node[m].v[iN] = 0.;

      if (fabs(Node[m].v[iH]) > Par.sshClipThreshold) {
        Imin = My_min(Imin, i);
        Imax = My_max(Imax, i);
        Jmin = My_min(Jmin, j);
        Jmax = My_max(Jmax, j);
      }
    }
  }
  if (Imin == NLon) {
    Imax = 1;
    Jmin = NLat;
    Jmax = 1;
    return 0;
  }
  Imin = My_max(Imin - 2, 2);
  Imax = My_min(Imax + 2, NLon - 1);
  Jmin = My_max(Jmin - 2, 2);
  Jmax = My_min(Jmax + 2, NLat - 1);

  // copies Node and I/J/min/max into the GPU for further usage
  // outside of the actual loop to only be copied once and be updated on CPU when needed
  #pragma acc enter data copyin(Node[:NLon * NLat], Imin, Imax, Jmin, Jmax)

  return 0;
}

//================= Make one time step ==================
int ewKernel_Step(double mtime) {

  int i, j;
  real absH;
  struct GRIDNODE *nod;

/* #ifdef _OPENACC
  bool Imin_enlarge = false;
  bool Imax_enlarge = false;
  bool Jmin_enlarge = false;
  bool Jmax_enlarge = false;
#else */
  int enlarge = 0;
//#endif

  double local_clipThreshold = Par.sshClipThreshold;
  double local_arrivalThreshold = Par.sshArrivalThreshold;

  // sea floor topography (mass conservation)
  #pragma omp parallel for default(shared) private(i,j,nod,absH)
  // parallizes 2 Loops into 1 with collapse to gain performance
  #pragma acc parallel loop collapse(2) present(Node, R6, Imin, Imax, Jmin, Jmax)
  for (i = Imin; i <= Imax; i++) {
    for (j = Jmin; j <= Jmax; j++) {
      nod = &Node[ind(j, i)];

      if (nod->v[iD] < 0) continue;

      nod->v[iH] = nod->v[iH] - nod->v[iR1] * (nod->v[iM] - nodL->v[iM] +
                                                nod->v[iN] * R6[j] -
                                                nodD->v[iN] * R6[j - 1]);

      absH = fabs(nod->v[iH]);

      if (absH < local_clipThreshold) nod->v[iH] = 0.;

      if (nod->v[iH] > nod->v[iHmax]) nod->v[iHmax] = nod->v[iH];

      if (local_arrivalThreshold && nod->v[iTime] < 0 &&
          absH > local_arrivalThreshold)
        nod->v[iTime] = (real)mtime;
    }
  } 

  // open bondary conditions

  // async to gain speed because they dont affect each other
  #pragma acc parallel present(Node, C1, Jmin) async
  if (Jmin <= 2) {
    #pragma acc loop
    for (i = 2; i <= (NLon - 1); i++) {
      nod = &Node[ind(1, i)];
      nod->v[iH] = sqrt(pow(nod->v[iN], 2.) +
                        0.25 * pow((nod->v[iM] + nodL->v[iM]), 2.)) *
                  C1[i];
      if (nod->v[iN] > 0) nod->v[iH] = -nod->v[iH];
    }
  }
  #pragma acc parallel present(Node, C2, Imin) async
  if (Imin <= 2) {
    #pragma acc loop
    for (j = 2; j <= (NLat - 1); j++) {
      nod = &Node[ind(j, 1)];
      nod->v[iH] = sqrt(pow(nod->v[iM], 2.) +
                        0.25 * pow((nod->v[iN] + nodD->v[iN]), 2.)) *
                  C2[j];
      if (nod->v[iM] > 0) nod->v[iH] = -nod->v[iH];
    }
  }
  #pragma acc parallel present(Node, C3, Jmax) async
  if (Jmax >= (NLat - 1)) {
    #pragma acc loop
    for (i = 2; i <= (NLon - 1); i++) {
      nod = &Node[ind(NLat, i)];
      nod->v[iH] = sqrt(pow(nodD->v[iN], 2.) +
                        0.25 * pow((nod->v[iM] + nodD->v[iM]), 2.)) *
                  C3[i];
      if (nodD->v[iN] < 0) nod->v[iH] = -nod->v[iH];
    }
  }
  #pragma acc parallel present(Node, C4, Imax) async
  if (Imax >= (NLon - 1)) {
    #pragma acc loop
    for (j = 2; j <= (NLat - 1); j++) {
      nod = &Node[ind(j, NLon)];
      nod->v[iH] = sqrt(pow(nodL->v[iM], 2.) +
                        0.25 * pow((nod->v[iN] + nodD->v[iN]), 2.)) *
                  C4[j];
      if (nodL->v[iM] < 0) nod->v[iH] = -nod->v[iH];
    }
  }
  #pragma acc parallel present(Node, C1, Jmin) async
  if (Jmin <= 2) {
    {
      nod = &Node[ind(1, 1)];
      nod->v[iH] = sqrt(pow(nod->v[iM], 2.) + pow(nod->v[iN], 2.)) * C1[1];
      if (nod->v[iN] > 0) nod->v[iH] = -nod->v[iH];
      nod = &Node[ind(1, NLon)];
      nod->v[iH] = sqrt(pow(nodL->v[iM], 2.) + pow(nod->v[iN], 2.)) * C1[NLon];
      if (nod->v[iN] > 0) nod->v[iH] = -nod->v[iH];
    }
  }
  #pragma acc parallel present(Node, C3, Jmin) async
  if (Jmin >= (NLat - 1)) {
    {
      nod = &Node[ind(NLat, 1)];
      nod->v[iH] = sqrt(pow(nod->v[iM], 2.) + pow(nodD->v[iN], 2.)) * C3[1];
      if (nodD->v[iN] < 0) nod->v[iH] = -nod->v[iH];
      nod = &Node[ind(NLat, NLon)];
      nod->v[iH] = sqrt(pow(nodL->v[iM], 2.) + pow(nodD->v[iN], 2.)) * C3[NLon];
      if (nodD->v[iN] < 0) nod->v[iH] = -nod->v[iH];
    }
  }
  // wait to sync the async blocks for moment conservation
  #pragma acc wait

  // moment conservation
  #pragma omp parallel for default(shared) private(i,j,nod)
  // parallizes 2 Loops into 1 with collapse to gain performance
  #pragma acc parallel loop collapse(2) present(Node, Imin, Imax, Jmin, Jmax)
  for (i = Imin; i <= Imax; i++) {
    for (j = Jmin; j <= Jmax; j++) {
      nod = &Node[ind(j, i)];

      if (nod->v[iD] > 0 && nodR->v[iD] > 0) {
        nod->v[iM] = nod->v[iM] - nod->v[iR2] * (nodR->v[iH] - nod->v[iH]);
      }

      if (nod->v[iD] > 0 && nodU->v[iD] > 0)
        nod->v[iN] = nod->v[iN] - nod->v[iR4] * (nodU->v[iH] - nod->v[iH]);
    }
  } 

  // open boundaries

  // async to gain speed because they dont affect each other
  #pragma acc parallel present(Node, Jmin) async
  if (Jmin <= 2) { 
    #pragma acc loop
    for (i = 1; i <= (NLon - 1); i++) {
      nod = &Node[ind(1, i)];
      nod->v[iM] = nod->v[iM] - nod->v[iR2] * (nodR->v[iH] - nod->v[iH]);
    }
  }
  #pragma acc parallel present(Node, Imin) async
  if (Imin <= 2) {
    #pragma acc loop
    for (j = 1; j <= NLat; j++) {
      nod = &Node[ind(j, 1)];
      nod->v[iM] = nod->v[iM] - nod->v[iR2] * (nodR->v[iH] - nod->v[iH]);
    }
  }
  #pragma acc parallel present(Node, Jmax) async
  if (Jmax >= (NLat - 1)) {
    #pragma acc loop
    for (i = 1; i <= (NLon - 1); i++) {
      nod = &Node[ind(NLat, i)];
      nod->v[iM] = nod->v[iM] - nod->v[iR2] * (nodR->v[iH] - nod->v[iH]);
    }
  }
  #pragma acc parallel present(Node, Imin) async
  if (Imin <= 2) {
    #pragma acc loop
    for (j = 1; j <= (NLat - 1); j++) {
      nod = &Node[ind(j, 1)];
      nod->v[iN] = nod->v[iN] - nod->v[iR4] * (nodU->v[iH] - nod->v[iH]);
    }
  }
  #pragma acc parallel present(Node, Jmin) async
  if (Jmin <= 2) {
    #pragma acc loop
    for (i = 1; i <= NLon; i++) {
      nod = &Node[ind(1, i)];
      nod->v[iN] = nod->v[iN] - nod->v[iR4] * (nodU->v[iH] - nod->v[iH]);
    }
  }
  #pragma acc parallel present(Node, Imax) async
  if (Imax >= (NLon - 1)) {
    #pragma acc loop
    for (j = 1; j <= (NLat - 1); j++) {
      nod = &Node[ind(j, NLon)];
      nod->v[iN] = nod->v[iN] - nod->v[iR4] * (nodU->v[iH] - nod->v[iH]);
    }
  }
  // wait to sync the async blocks for calculating area
  #pragma acc wait

  // calculation area for the next step

// a different version because OpenACC cant break out of parallel regions
// async to gain speed because they dont affect each other
/* #ifdef _OPENACC
  if (Imin > 2) {
    #pragma acc parallel loop present(Node) reduction(max : Imin_enlarge) async 
    for (j = Jmin; j <= Jmax; j++) {
      if (fabs(Node[ind(j, Imin + 2)].v[iH]) > local_clipThreshold) {
        Imin_enlarge = true;
      }
    }
  }

  if (Imax < (NLon - 1)) {
    #pragma acc parallel loop present(Node) reduction(max : Imax_enlarge) async 
    for (j = Jmin; j <= Jmax; j++) {
      if (fabs(Node[ind(j, Imax - 2)].v[iH]) > local_clipThreshold) {
        Imax_enlarge = true;
      }
    }
  }

  if (Jmin > 2) {
    #pragma acc parallel loop present(Node) reduction(max : Jmin_enlarge) async 
    for (i = Imin; i <= Imax; i++) {
      if (fabs(Node[ind(Jmin + 2, i)].v[iH]) > local_clipThreshold) {
          Jmin_enlarge = true;
      }
    }
  }

  if (Jmax < (NLat - 1)) {
    #pragma acc parallel loop present(Node) reduction(max : Jmax_enlarge) async 
    for (i = Imin; i <= Imax; i++) {
      if (fabs(Node[ind(Jmax - 2, i)].v[iH]) > local_clipThreshold) {
        Jmax_enlarge = true;
      }
      
    }
  }
  // wait to sync before enlarge
  #pragma acc wait

  if (Imin_enlarge) {
    Imin--;
    if (Imin < 2) Imin = 2;
    #pragma acc update device(Imin)
  }

  if (Imax_enlarge) {
    Imax++;
    if (Imax > (NLon - 1)) Imax = NLon - 1;
    #pragma acc update device(Imax)
  }

  if (Jmin_enlarge) {
    Jmin--;
    if (Jmin < 2) Jmin = 2;
    #pragma acc update device(Jmin)
  }

  if (Jmax_enlarge) {
    Jmax++;
    if (Jmax > (NLat - 1)) Jmax = NLat - 1;
    #pragma acc update device(Jmax)
  }

#else */
  #pragma acc parallel present(Node, Imin, Imax, Jmin, Jmax)
  {
    if( Imin > 2 ) {
      //#pragma acc loop seq
      for( enlarge=0, j=Jmin; j<=Jmax; j++ ) {
        if( fabs(Node[ind(j,Imin+2)].v[iH]) > local_clipThreshold ) { enlarge = 1; break; }
      }
      if( enlarge ) { Imin--; if( Imin < 2 ) Imin = 2; }
    }
    if( Imax < (NLon-1) ) {
      //#pragma acc loop seq
      for( enlarge=0, j=Jmin; j<=Jmax; j++ ) {
        if( fabs(Node[ind(j,Imax-2)].v[iH]) > local_clipThreshold ) { enlarge = 1; break; }
      }
      if( enlarge ) { Imax++; if( Imax > (NLon-1) ) Imax = NLon-1; }
    }
    if( Jmin > 2 ) {
      //#pragma acc loop seq
      for( enlarge=0, i=Imin; i<=Imax; i++ ) {
        if( fabs(Node[ind(Jmin+2,i)].v[iH]) > local_clipThreshold ) { enlarge = 1; break; }
      }
      if( enlarge ) { Jmin--; if( Jmin < 2 ) Jmin = 2; }
    }
    if( Jmax < (NLat-1) ) {
      //#pragma acc loop seq
      for( enlarge=0, i=Imin; i<=Imax; i++ ) {
        if( fabs(Node[ind(Jmax-2,i)].v[iH]) > local_clipThreshold ) { enlarge = 1; break; }
      }
      if( enlarge ) { Jmax++; if( Jmax > (NLat-1) ) Jmax = NLat-1; }
    }
  }

  /* #pragma acc parallel present(Node, Imin, Jmin, Jmax) async
  if( Imin > 2 ) {
    //#pragma acc loop seq
    for( enlarge=0, j=Jmin; j<=Jmax; j++ ) {
      if( fabs(Node[ind(j,Imin+2)].v[iH]) > local_clipThreshold ) { enlarge = 1; break; }
    }
    if( enlarge ) { Imin--; if( Imin < 2 ) Imin = 2; }
  }
  #pragma acc parallel present(Node, Imax, Jmin, Jmax) async
  if( Imax < (NLon-1) ) {
    //#pragma acc loop seq
    for( enlarge=0, j=Jmin; j<=Jmax; j++ ) {
      if( fabs(Node[ind(j,Imax-2)].v[iH]) > local_clipThreshold ) { enlarge = 1; break; }
    }
    if( enlarge ) { Imax++; if( Imax > (NLon-1) ) Imax = NLon-1; }
  }
  #pragma acc parallel present(Node, Jmin, Imin, Imax) async
  if( Jmin > 2 ) {
    //#pragma acc loop seq
    for( enlarge=0, i=Imin; i<=Imax; i++ ) {
      if( fabs(Node[ind(Jmin+2,i)].v[iH]) > local_clipThreshold ) { enlarge = 1; break; }
    }
    if( enlarge ) { Jmin--; if( Jmin < 2 ) Jmin = 2; }
  }
  #pragma acc parallel present(Node, Jmax, Imin, Imax) async
  if( Jmax < (NLat-1) ) {
    //#pragma acc loop seq
    for( enlarge=0, i=Imin; i<=Imax; i++ ) {
      if( fabs(Node[ind(Jmax-2,i)].v[iH]) > local_clipThreshold ) { enlarge = 1; break; }
    }
    if( enlarge ) { Jmax++; if( Jmax > (NLat-1) ) Jmax = NLat-1; }
  } */

// #endif
  return 0;
}
//================= Giving back SSH ==================
int ewKernel_Query_SSH(cOgrd &grd) {
  // updates data on CPU for further usage
  #pragma acc update self(Node[:NLon * NLat], Imin, Imax, Jmin, Jmax)
  grd.initialize(getLon(Imin), getLon(Imax), Imax - Imin + 1, getLat(Jmin),
                 getLat(Jmax), Jmax - Jmin + 1);

  for (int j = Jmin; j <= Jmax; j++)
    for (int i = Imin; i <= Imax; i++)
      grd(i - Imin, j - Jmin) = Node[ind(j, i)].v[iH];

  return 0;
}

int ewKernel_Query_SSH(int *idx, double *val) {
// Grid index list will be advanced until value of -1
// Calling function should ensure that (1) the list is ended by this value, (2)
// val has allocated enough space
  for (int k = 0; idx[k] != -1; k++) {
    if (idx[k] < 0) {
      val[k] = 0.;
      continue;
    }  // skip invalid positions

    int j = idx[k] / NLon + 1;
    int i = idx[k] - (j - 1) * NLon + 1;
    val[k] = (double)Node[ind(j, i)].v[iH];
  }

  return 0;
}

//================= Giving back EWH ==================
int ewKernel_Query_EWH(cOgrd &grd) {
  // updates data on CPU for further usage
  #pragma acc update self(Node[:NLon * NLat], Imin, Imax, Jmin, Jmax)
  grd.initialize(getLon(Imin), getLon(Imax), Imax - Imin + 1, getLat(Jmin),
                 getLat(Jmax), Jmax - Jmin + 1);

  for (int j = Jmin; j <= Jmax; j++)
    for (int i = Imin; i <= Imax; i++)
      grd(i - Imin, j - Jmin) = Node[ind(j, i)].v[iHmax];

  return 0;
}

int ewKernel_Query_EWH(int *idx, double *val) {
  // updates data on CPU for further usage
  #pragma acc update self(Node[:NLon * NLat])
  for (int k = 0; idx[k] != -1; k++) {
    if (idx[k] < 0) {
      val[k] = 0.;
      continue;
    }

    int j = idx[k] / NLon + 1;
    int i = idx[k] - (j - 1) * NLon + 1;
    val[k] = (double)Node[ind(j, i)].v[iHmax];
  }

  return 0;
}

//================= Giving back ETA ==================
int ewKernel_Query_ETA(cOgrd &grd) {
  grd.initialize(getLon(Imin), getLon(Imax), Imax - Imin + 1, getLat(Jmin),
                 getLat(Jmax), Jmax - Jmin + 1);

  for (int j = Jmin; j <= Jmax; j++)
    for (int i = Imin; i <= Imax; i++)
      grd(i - Imin, j - Jmin) = Node[ind(j, i)].v[iTime];

  return 0;
}

int ewKernel_Query_ETA(int *idx, double *val) {
  for (int k = 0; idx[k] != -1; k++) {
    if (idx[k] < 0) {
      val[k] = 0.;
      continue;
    }

    int j = idx[k] / NLon + 1;
    int i = idx[k] - (j - 1) * NLon + 1;
    val[k] = (double)Node[ind(j, i)].v[iTime];
  }

  return 0;
}
