// Time stepping
#include <stdio.h>
#include <stdlib.h>
#include "utilits.h"
#include "cOgrd.h"
#include "easywave.h"

#define Re 6384.e+3          // Earth radius
#define Gravity 9.81         // gravity acceleration

#define MAX_VARS_PER_NODE 9
#define iD    0
#define iH    1
#define iHmax 2
#define iM    3
#define iN    4
#define iR1   5
#define iR2   6
#define iR4   7
#define iTime 8

typedef double real;

struct GRIDNODE {
  real v[MAX_VARS_PER_NODE];
  };

static int NLon,NLat;
static double LonMin,LonMax,LatMin,LatMax;
static double DLon,DLat;                 // steps in grad
static double Dx,Dy;                     // steps in m, dx must be multiplied by cos(y) before use
static struct GRIDNODE *Node;
static real *R6;
static real *C1;
static real *C2;
static real *C3;
static real *C4;
static int Imin;
static int Imax;
static int Jmin;
static int Jmax;

#define ind(j,i) ((i-1)*NLat+j-1)
#define getLon(i) (LonMin+(i-1)*DLon)
#define getLat(j) (LatMin+(j-1)*DLat)

#define nodL (nod-NLat)
#define nodR (nod+NLat)
#define nodD (nod-1)
#define nodU (nod+1)
#define nodRD (nod+NLat-1)
#define nodLU (nod-NLat+1)

#define vTime(i,j) Node[((i)-1)*NLat+(j)-1].v[iTime]

//===================================
// Reset computational kernel to zero values but keep grid parameters
void ewKernel_Reset()
{

  for( int j=1; j<=NLat; j++ ) {
    for( int i=1; i<=NLon; i++ ) {
      int m = ind(j,i);

      Node[m].v[iTime] = -1.;
      Node[m].v[iH] = Node[m].v[iHmax] = Node[m].v[iM] = Node[m].v[iN] = 0.;
      vTime(i,j) = -1.;

    }
  }
  Imin = NLon; Imax = 1; Jmin = NLat; Jmax = 1;

  return;
}


//================= Load kernel with bathymetry ==================
int ewKernel_LoadGrid( cOgrd& btm )
{
  int i,j,m;
  struct GRIDNODE *nod;


  NLon = btm.nx;
  NLat = btm.ny;

  // allocate memory for GRIDNODE structure and for caching arrays
  Node = (struct GRIDNODE *)malloc(sizeof(struct GRIDNODE)*NLon*NLat);  if( !Node ) return Err.post( Err.msgAllocateMem() );
  memset( Node, 0, sizeof(struct GRIDNODE)*NLon*NLat);
  R6 = (real *)malloc(sizeof(real)*(NLat+1));
  C1 = (real *)malloc(sizeof(real)*(NLon+1));
  C3 = (real *)malloc(sizeof(real)*(NLon+1));
  C2 = (real *)malloc(sizeof(real)*(NLat+1));
  C4 = (real *)malloc(sizeof(real)*(NLat+1));
  if( !C1 || !C2 || !C3 || !C4 ) return Err.post( Err.msgAllocateMem() );

  LonMin = btm.xmin; LonMax = btm.xmax;
  LatMin = btm.ymin; LatMax = btm.ymax;

  DLon = (LonMax - LonMin)/(NLon - 1);   // in degrees
  DLat = (LatMax - LatMin)/(NLat - 1);

  Dx = Re * g2r( DLon );     // in m along the equator
  Dy = Re * g2r( DLat );


  // Transfer bathymetry into the working structure
  for( j=1; j<=NLat; j++ ) {
    for( i=1; i<=NLon; i++ ) {
      m = ind(j,i);
      Node[m].v[iD] = btm(i-1,j-1);
      Node[m].v[iH] = Node[m].v[iHmax] = Node[m].v[iM] = Node[m].v[iN] = 0.;
      Node[m].v[iTime] = -1.;
    }
  }

  // Calculate caching grid parameters for speedup
  for( j=1; j<=NLat; j++ ) {
    R6[j] = cosdeg( LatMin + (j-0.5)*DLat ); 
  }

  for( i=1; i<=NLon; i++ ) {
    for( j=1; j<=NLat; j++ ) {

      nod = &Node[ind(j,i)];

      if( nod->v[iD] < 0 ) continue;

      nod->v[iR1] = Par.timestep/Dx/R6[j];

      if( i != NLon ) {
        if( nodR->v[iD] > 0 )
          nod->v[iR2] = 0.5*Gravity*Par.timestep/Dx/R6[j]*(nod->v[iD]+nodR->v[iD]);
      }
      else
        nod->v[iR2] = 0.5*Gravity*Par.timestep/Dx/R6[j]*nod->v[iD]*2;

      if( j != NLat ) {
        if( nodU->v[iD] > 0 )
          nod->v[iR4] = 0.5*Gravity*Par.timestep/Dy*(nod->v[iD]+nodU->v[iD]);
      }
      else
        nod->v[iR4] = 0.5*Gravity*Par.timestep/Dy*nod->v[iD]*2;

    }
  }

  for( i=1; i<=NLon; i++ ) {
    C1[i] = 0;
    if( Node[ind(1,i)].v[iD] > 0 ) C1[i] = 1./sqrt(Gravity*Node[ind(1,i)].v[iD]);
    C3[i] = 0;
    if( Node[ind(NLat,i)].v[iD] > 0 ) C3[i] = 1./sqrt(Gravity*Node[ind(NLat,i)].v[iD]);
  }

  for( j=1; j<=NLat; j++ ) {
    C2[j] = 0;
    if( Node[ind(j,1)].v[iD] > 0 ) C2[j] = 1./sqrt(Gravity*Node[ind(j,1)].v[iD]);
    C4[j] = 0;
    if( Node[ind(j,NLon)].v[iD] > 0 ) C4[j] = 1./sqrt(Gravity*Node[ind(j,NLon)].v[iD]);
  }

  return 0;
}


//================= Reload kernel with new initial conditions ==================
int ewKernel_LoadSrc( cOgrd& src )
{
  int i,j,m;

  Imin = NLon; Imax = 1; Jmin = NLat; Jmax = 1;
  for( j=1; j<=NLat; j++ ) {
    for( i=1; i<=NLon; i++ ) {
      m = ind(j,i);

      if( Node[m].v[iD] > 0 )
        Node[m].v[iH] = src(i-1,j-1);
      else
        Node[m].v[iH] = 0;
      Node[m].v[iTime] = -1.;
      Node[m].v[iHmax] = Node[m].v[iM] = Node[m].v[iN] = 0.;

      if( fabs(Node[m].v[iH]) > Par.sshClipThreshold ) {
        Imin = My_min( Imin, i );
        Imax = My_max( Imax, i );
        Jmin = My_min( Jmin, j );
        Jmax = My_max( Jmax, j );
      }
    }
  }
  if( Imin == NLon ) { Imax = 1; Jmin = NLat; Jmax = 1; return 0; }
  Imin = My_max( Imin - 2, 2 );
  Imax = My_min( Imax + 2, NLon-1 );
  Jmin = My_max( Jmin - 2, 2 );
  Jmax = My_min( Jmax + 2, NLat-1 );

  return 0;
}


//================= Make one time step ==================
int ewKernel_Step(double mtime) {
  int i, j, enlarge;
  real absH;
  struct GRIDNODE *nod = new GRIDNODE[NLat * NLon];

#define val_at(node, var) (node * MAX_VARS_PER_NODE) + var

  for (i = 0; i < NLat * NLon; ++i) {
    // nod[i] = Node[i];
    for (j = 0; j < MAX_VARS_PER_NODE; ++j) {
      nod[i].v[j] = Node[i].v[j];
      // if (j == iR1 && Node[i].v[j] != 0.0) printf("%d %f\n", i, Node[i].v[j]);
    }
  }
  // printf("nod: %f\n", nod[249908].v[iR1]);

  int cont_size = sizeof(GRIDNODE) / sizeof(real) * NLat * NLon;
  real *my_pointer = reinterpret_cast<real *>(nod);
  real *c = new real[cont_size];

  for (int i = 0; i < NLat*NLon; i++) {
    int x = i % NLat;
    int y = floor(i/NLon);
    for (int j = 0; j < MAX_VARS_PER_NODE; j++) {
      my_pointer[val_at(i,j)] = Node[i].v[j];
      c[val_at(i,j)] = Node[i].v[j];
    }
    // my_pointer[val_at(i, iH)] = Node[i].v[iH];
    // my_pointer[val_at(i, iR4)] = Node[i].v[iR4];
    // my_pointer[val_at(i, iR1)] = Node[i].v[iR1];
    // my_pointer[val_at(i, iR2)] = Node[i].v[iR2];
    // my_pointer[val_at(i, iM)] = Node[i].v[iM];
    // my_pointer[val_at(i, iN)] = Node[i].v[iN];
    // my_pointer[val_at(i, iD)] = Node[i].v[iD];
    // my_pointer[val_at(i, iTime)] = Node[i].v[iTime];
  }

#pragma acc parallel loop copyin(my_pointer[ : cont_size]) \
    copyout(c[ : cont_size])
  for (i = 1; i < NLat * NLon - 1; i++) {
// #pragma acc loop independent
    // for (j = 1; j < MAX_VARS_PER_NODE - 1; j++) {
      if (my_pointer[val_at(i, iD)] < 0) continue;

      c[val_at(i, iH)] =
          my_pointer[val_at(i, iH)] -
          my_pointer[val_at(i, iR1)] *
              (my_pointer[val_at(i, iM)] - (my_pointer - NLat)[val_at(i, iM)] +
               my_pointer[val_at(i, iN)] * R6[i % NLat] -
               (my_pointer - 1)[val_at(i, iN)] * R6[(i % NLat) - 1]);
      absH = fabs(my_pointer[val_at(i, iH)]);

      if (absH < Par.sshClipThreshold) c[val_at(i, iH)] = 0.;

      if (my_pointer[val_at(i, iH)] > my_pointer[val_at(i, iHmax)])
        c[val_at(i, iHmax)] = my_pointer[val_at(i, iH)];

      if (Par.sshArrivalThreshold && my_pointer[val_at(i, iTime)] < 0 &&
          absH > Par.sshArrivalThreshold)
        c[val_at(i, iTime)] = (real)mtime;
    // }
  }
  
  // open bondary conditions
  if (Jmin <= 2) {
    for (i = 2; i <= (NLon - 1); i++) {
      c[val_at((i-1)*NLat, iH)] = sqrt(pow(c[val_at((i-1)*NLat, iN)], 2.) +
                        0.25 * pow((c[val_at((i-1)*NLat, iM)] + (c-NLat)[val_at((i-1)*NLat, iM)]), 2.)) *
                   C1[i];
      if (c[val_at((i-1)*NLat, iN)] > 0) c[val_at((i-1)*NLat, iH)] = -c[val_at((i-1)*NLat, iH)];
    }
  }
  if (Imin <= 2) {
    for (j = 2; j <= (NLat - 1); j++) {
      c[val_at(i % NLat, iH)] = sqrt(pow(c[val_at(i % NLat, iM)], 2.) +
                        0.25 * pow((c[val_at(i % NLat, iN)] + (c-1)[val_at(i % NLat, iN)]), 2.)) *
                   C2[j];
      if (c[val_at(i % NLat, iM)] > 0) c[val_at(i % NLat, iH)] = -c[val_at(i % NLat, iH)];
    }
  }
  if (Jmax >= (NLat - 1)) {
    for (i = 2; i <= (NLon - 1); i++) {
      c[val_at(((i - 1) * NLat + NLat - 1), iH)] = sqrt(pow((c-1)[val_at((i - 1) * NLat + NLat - 1, iN)], 2.) +
                        0.25 * pow((c[val_at((i - 1) * NLat + NLat - 1, iM)] + (c-1)[val_at((i - 1) * NLat + NLat - 1, iM)]), 2.)) *
                   C3[i];
      if (c[val_at((i - 1) * NLat + NLat - 1, iN)] < 0) c[val_at((i - 1) * NLat + NLat - 1, iH)] = -c[val_at((i - 1) * NLat + NLat - 1, iH)];
    }
  }
  if (Imax >= (NLon - 1)) {
    for (j = 2; j <= (NLat - 1); j++) {
      c[val_at(ind(j, NLon), iH)] = sqrt(pow((c-NLat)[val_at(ind(j, NLon), iM)], 2.) +
                        0.25 * pow((c[val_at(ind(j, NLon), iN)] + (c-1)[val_at(ind(j, NLon), iN)]), 2.)) *
                   C4[j];
      if (c[val_at(ind(j, NLon),iM)] < 0) c[val_at(ind(j, NLon),iH)] = -c[val_at(ind(j, NLon),iH)];
    }
  }
  if (Jmin <= 2) {
    c[val_at(ind(1, 1), iH)] = sqrt(pow(c[val_at(ind(1, 1), iM)], 2.) + pow(c[val_at(ind(1, 1), iN)], 2.)) * C1[1];
    if (c[val_at(ind(1, 1), iN)] > 0) c[val_at(ind(1, 1), iH)] = -c[val_at(ind(1, 1), iH)];
    c[val_at(ind(1, NLon), iH)] = sqrt(pow((c-NLat)[val_at(ind(1, NLon),iM)], 2.) + pow(c[val_at(ind(1, NLon),iN)], 2.)) * C1[NLon];
    if (c[val_at(ind(1, NLon),iN)] > 0) c[val_at(ind(1, NLon),iH)] = -c[val_at(ind(1, NLon),iH)];
  }
  if (Jmin >= (NLat - 1)) {
    c[val_at(ind(1, NLat),iH)] = sqrt(pow(c[val_at(ind(1, NLat),iM)], 2.) + pow((c-1)[val_at(ind(1, NLat),iN)], 2.)) * C3[1];
    if ((c-1)[val_at(ind(1, NLat),iN)] < 0) c[val_at(ind(1, NLat),iH)] = -c[val_at(ind(1, NLat),iH)];
    
    c[val_at(ind(NLat, NLon),iH)] = sqrt(pow((c-NLat)[val_at(ind(NLat, NLon),iM)], 2.) + pow((c-1)[val_at(ind(NLat, NLon),iN)], 2.)) * C3[NLon];
    if ((c-1)[val_at(ind(NLat, NLon),iN)] < 0) c[val_at(ind(NLat, NLon),iH)] = -c[val_at(ind(NLat, NLon),iH)];
  }

   // Move back to Node
  for (i = 1; i < NLat * NLon - 1; i++) {
    for (j = 1; j < MAX_VARS_PER_NODE - 1; j++) {
      Node[i].v[j] = c[val_at(i,j)];
    }
  }

// // moment conservation

// my_pointer = c;
  for (int j = 0; j < MAX_VARS_PER_NODE; j++) {
      my_pointer[val_at(i,j)] = c[val_at(i,j)];
  }

#pragma acc parallel loop copyin(my_pointer[ : cont_size]) \
    copyout(c[ : cont_size])
  for (i = 1; i <= NLat * NLon - 1; i++) {
    if (c[val_at(i,iD)] > 0 && (c+NLat)[val_at(i,iD)] > 0) {
      // printf("Before iM: %f %f\n", c[val_at(i,iM)]);
      c[val_at(i,iM)] = my_pointer[val_at(i,iM)] - my_pointer[val_at(i,iR2)] * ((my_pointer+NLat)[val_at(i,iH)] - my_pointer[val_at(i,iH)]);
      // printf("After iM: %f\n", c[val_at(i,iM)]);
    }
    if (c[val_at(i,iD)] > 0 && (c+1)[val_at(i,iD)] > 0) {
      c[val_at(i,iN)] = my_pointer[val_at(i,iN)] - my_pointer[val_at(i,iR4)] * ((my_pointer+1)[val_at(i,iH)] - my_pointer[val_at(i,iH)]);
    }
  }

  for (i = 1; i < NLat * NLon - 1; i++) {
    for (j = 1; j < MAX_VARS_PER_NODE - 1; j++) {
      Node[i].v[j] = c[val_at(i,j)];
    }
  }

  // open boundaries
  if (Jmin <= 2) {
    for (i = 1; i <= (NLon - 1); i++) {
      nod = &Node[ind(1, i)];
      nod->v[iM] = nod->v[iM] - nod->v[iR2] * (nodR->v[iH] - nod->v[iH]);
    }
  }
  if (Imin <= 2) {
    for (j = 1; j <= NLat; j++) {
      nod = &Node[ind(j, 1)];
      nod->v[iM] = nod->v[iM] - nod->v[iR2] * (nodR->v[iH] - nod->v[iH]);
    }
  }
  if (Jmax >= (NLat - 1)) {
    for (i = 1; i <= (NLon - 1); i++) {
      nod = &Node[ind(NLat, i)];
      nod->v[iM] = nod->v[iM] - nod->v[iR2] * (nodR->v[iH] - nod->v[iH]);
    }
  }
  if (Imin <= 2) {
    for (j = 1; j <= (NLat - 1); j++) {
      nod = &Node[ind(j, 1)];
      nod->v[iN] = nod->v[iN] - nod->v[iR4] * (nodU->v[iH] - nod->v[iH]);
    }
  }
  if (Jmin <= 2) {
    for (i = 1; i <= NLon; i++) {
      nod = &Node[ind(1, i)];
      nod->v[iN] = nod->v[iN] - nod->v[iR4] * (nodU->v[iH] - nod->v[iH]);
    }
  }
  if (Imax >= (NLon - 1)) {
    for (j = 1; j <= (NLat - 1); j++) {
      nod = &Node[ind(j, NLon)];
      nod->v[iN] = nod->v[iN] - nod->v[iR4] * (nodU->v[iH] - nod->v[iH]);
    }
  }

  // calculation area for the next step
  if (Imin > 2) {
    for (enlarge = 0, j = Jmin; j <= Jmax; j++) {
      if (fabs(Node[ind(j, Imin + 2)].v[iH]) > Par.sshClipThreshold) {
        enlarge = 1;
        break;
      }
    }
    if (enlarge) {
      Imin--;
      if (Imin < 2) Imin = 2;
    }
  }
  if (Imax < (NLon - 1)) {
    for (enlarge = 0, j = Jmin; j <= Jmax; j++) {
      if (fabs(Node[ind(j, Imax - 2)].v[iH]) > Par.sshClipThreshold) {
        enlarge = 1;
        break;
      }
    }
    if (enlarge) {
      Imax++;
      if (Imax > (NLon - 1)) Imax = NLon - 1;
    }
  }
  if (Jmin > 2) {
    for (enlarge = 0, i = Imin; i <= Imax; i++) {
      if (fabs(Node[ind(Jmin + 2, i)].v[iH]) > Par.sshClipThreshold) {
        enlarge = 1;
        break;
      }
    }
    if (enlarge) {
      Jmin--;
      if (Jmin < 2) Jmin = 2;
    }
  }
  if (Jmax < (NLat - 1)) {
    for (enlarge = 0, i = Imin; i <= Imax; i++) {
      if (fabs(Node[ind(Jmax - 2, i)].v[iH]) > Par.sshClipThreshold) {
        enlarge = 1;
        break;
      }
    }
    if (enlarge) {
      Jmax++;
      if (Jmax > (NLat - 1)) Jmax = NLat - 1;
    }
  }
  
  delete[] c;
  delete[] nod;
  return 0;
}


//================= Giving back SSH ==================
int ewKernel_Query_SSH( cOgrd& grd )
{
  grd.initialize( getLon(Imin), getLon(Imax), Imax-Imin+1, getLat(Jmin), getLat(Jmax), Jmax-Jmin+1 );

  for( int j=Jmin; j<=Jmax; j++ )
    for( int i=Imin; i<=Imax; i++ )
      grd(i-Imin,j-Jmin) = Node[ind(j,i)].v[iH];

  return 0;
}

int ewKernel_Query_SSH( int *idx, double *val )
// Grid index list will be advanced until value of -1
// Calling function should ensure that (1) the list is ended by this value, (2) val has allocated enouph space
{
  for( int k=0; idx[k] != -1; k++ ) {

    if( idx[k] < 0 ) { val[k] = 0.; continue; } // skip invalid positions

    int j = idx[k]/NLon + 1;
    int i = idx[k] - (j-1)*NLon + 1;
    val[k] = (double)Node[ind(j,i)].v[iH];
  }

  return 0;
}


//================= Giving back EWH ==================
int ewKernel_Query_EWH( cOgrd& grd )
{
  grd.initialize( getLon(Imin), getLon(Imax), Imax-Imin+1, getLat(Jmin), getLat(Jmax), Jmax-Jmin+1 );

  for( int j=Jmin; j<=Jmax; j++ )
    for( int i=Imin; i<=Imax; i++ )
      grd(i-Imin,j-Jmin) = Node[ind(j,i)].v[iHmax];

  return 0;
}

int ewKernel_Query_EWH( int *idx, double *val )
{
  for( int k=0; idx[k] != -1; k++ ) {

    if( idx[k] < 0 ) { val[k] = 0.; continue; }

    int j = idx[k]/NLon + 1;
    int i = idx[k] - (j-1)*NLon + 1;
    val[k] = (double)Node[ind(j,i)].v[iHmax];
  }

  return 0;
}


//================= Giving back ETA ==================
int ewKernel_Query_ETA( cOgrd& grd )
{
  grd.initialize( getLon(Imin), getLon(Imax), Imax-Imin+1, getLat(Jmin), getLat(Jmax), Jmax-Jmin+1 );

  for( int j=Jmin; j<=Jmax; j++ )
    for( int i=Imin; i<=Imax; i++ )
      grd(i-Imin,j-Jmin) = Node[ind(j,i)].v[iTime];

  return 0;
}

int ewKernel_Query_ETA( int *idx, double *val )
{
  for( int k=0; idx[k] != -1; k++ ) {

    if( idx[k] < 0 ) { val[k] = 0.; continue; }

    int j = idx[k]/NLon + 1;
    int i = idx[k] - (j-1)*NLon + 1;
    val[k] = (double)Node[ind(j,i)].v[iTime];
  }

  return 0;
}
