// cOkadaEarthquake.cpp: implementation of the cOkadaEarthquake class
//
//=========================================================================
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "utilits.h"
#include "cOkadaEarthquake.h"



//=========================================================================
cOkadaEarthquake::cOkadaEarthquake()
{
  finalized = 0;
  m0 = 0;
  nfault = 1;
  fault = new cOkadaFault [1];
}


//=========================================================================
cOkadaEarthquake::~cOkadaEarthquake()
{
  if( fault != NULL ) delete [] fault;
}


//=========================================================================
// Read fault(s) from a file
int cOkadaEarthquake::read( char *fname )
{
  FILE *fp;
  char record[256];
  int ierr;

  finalized = 0;

  nfault = utlGetNumberOfRecords( fname );
  if( fault != NULL ) delete [] fault;
  fault = new cOkadaFault [nfault];

  if( (fp = fopen(fname,"rt")) == NULL ) return Err.post(Err.msgOpenFile(fname));

  for( int n=0, line=0; n<nfault; n++ ) {
    ierr = utlReadNextRecord(fp, record, line); if( ierr == EOF ) return Err.post(Err.msgReadFile(fname, line, "Unexpected EOF"));
    ierr = fault[n].read( record ); if(ierr) return ierr;
  }

  fclose( fp );

  return 0;
}


//=========================================================================
// check all ruptures for parameter integrity
int cOkadaEarthquake::finalizeInput()
{
  int ierr,n;

  finalized = 0;

  for( m0=0., n=0; n<nfault; n++ ) {

    ierr = fault[n].check();

    if( ierr ) {
      Err.post( "Fault number: %d", n+1 );
      return( 10*n + ierr );
    }

    m0 += fault[n].getM0();

  }

  finalized = 1;

  return 0;
}


//=========================================================================
double cOkadaEarthquake::getM0()
{
  if( !finalized ) { Err.post( "cOkadaEarthquake::getM0: eq not finalized" ); return -RealMax; }

  return m0;
}

//=========================================================================
double cOkadaEarthquake::getMw()
{
  if( !finalized ) { Err.post( "cOkadaEarthquake::getMw: eq not finalized" ); return -RealMax; }

  return( 2./3.*(log10(m0)-9.1) );
}


//=========================================================================
// get ruptured area to calculate surface displacement
int cOkadaEarthquake::getDeformArea( double threshUz, double& lonmin, double& lonmax, double& latmin, double& latmax )
{
  #define THRESH (threshUz > 0 ? threshUz : -threshUz*uzMax)
  int ierr;
  double corner[8],step,lon,lat,uz,uzMax;


  if( !finalized ) return Err.post("cOkadaEarthquake::calculate: eq not finalized");

  // Approximate initial area by the surface envelope of the fault(s) corners
  lonmin = latmin = RealMax;
  lonmax = latmax = -RealMax;
  for( int n=0; n<nfault; n++ ) {
    fault[n].getSurfaceTrack( corner );
    lonmin = My_min(lonmin,corner[0]); lonmin = My_min(lonmin,corner[2]); lonmin = My_min(lonmin,corner[4]); lonmin = My_min(lonmin,corner[6]);
    lonmax = My_max(lonmax,corner[0]); lonmax = My_max(lonmax,corner[2]); lonmax = My_max(lonmax,corner[4]); lonmax = My_max(lonmax,corner[6]);
    latmin = My_min(latmin,corner[1]); latmin = My_min(latmin,corner[3]); latmin = My_min(latmin,corner[5]); latmin = My_min(latmin,corner[7]);
    latmax = My_max(latmax,corner[1]); latmax = My_max(latmax,corner[3]); latmax = My_max(latmax,corner[5]); latmax = My_max(latmax,corner[7]);
  }
  uzMax = 0.;

  // Step by lon/lat to be used for area expansion
  step = My_max( (lonmax-lonmin)/10, (latmax-latmin)/10 );

  if( threshUz < 0 ) {  // relative threshold -- we need to estimate maximal vertical deformation
    for( lon = lonmin; lon <= lonmax; lon += step ) {
      for( lat = latmin; lat <= latmax; lat += step ) {
        ierr = calculate( lon, lat, uz ); if(ierr) return ierr;
        uzMax = My_max( uzMax, fabs(uz) );
      }
    }
  }

  // Then start to expand until vertical deformation along the edges drops below given threshold
  int mv_le(1),mv_ri(1),mv_dn(1),mv_up(1);
  do {

    // left side
    if( mv_le ) {
      lonmin -= step;
      mv_le = 0;
      ierr = calculate( lonmin, latmin, uz ); if(ierr) return ierr; uzMax = My_max( uzMax, fabs(uz) );
      if( fabs(uz) > THRESH ) { mv_le = 1; mv_dn = 1; }
      ierr = calculate( lonmin, latmax, uz ); if(ierr) return ierr; uzMax = My_max( uzMax, fabs(uz) );
      if( fabs(uz) > THRESH ) { mv_le = 1; mv_up = 1; }
      for( lat=latmin+step; lat<latmax && !mv_le; lat+=step ) {
        ierr = calculate( lonmin, lat, uz ); if(ierr) return ierr; uzMax = My_max( uzMax, fabs(uz) );
        if( fabs(uz) > THRESH ) mv_le = 1;
      }
    }
    // right side
    if( mv_ri ) {
      lonmax += step;
      mv_ri = 0;
      ierr = calculate( lonmax, latmin, uz ); if(ierr) return ierr; uzMax = My_max( uzMax, fabs(uz) );
      if( fabs(uz) > THRESH ) { mv_ri = 1; mv_dn = 1; }
      ierr = calculate( lonmax, latmax, uz ); if(ierr) return ierr; uzMax = My_max( uzMax, fabs(uz) );
      if( fabs(uz) > THRESH ) { mv_ri = 1; mv_up = 1; }
      for( lat=latmin+step; lat<latmax && !mv_ri; lat+=step ) {
        ierr = calculate( lonmax, lat, uz ); if(ierr) return ierr; uzMax = My_max( uzMax, fabs(uz) );
        if( fabs(uz) > THRESH ) mv_ri = 1;
      }
    }
    // bottom side
    if( mv_dn ) {
      latmin -= step;
      mv_dn = 0;
      ierr = calculate( lonmin, latmin, uz ); if(ierr) return ierr; uzMax = My_max( uzMax, fabs(uz) );
      if( fabs(uz) > THRESH ) { mv_dn = 1; mv_le = 1; }
      ierr = calculate( lonmax, latmin, uz ); if(ierr) return ierr; uzMax = My_max( uzMax, fabs(uz) );
      if( fabs(uz) > THRESH ) { mv_dn = 1; mv_ri = 1; }
      for( lon=lonmin+step; lon<lonmax && !mv_dn; lon+=step ) {
        ierr = calculate( lon, latmin, uz ); if(ierr) return ierr; uzMax = My_max( uzMax, fabs(uz) );
        if( fabs(uz) > THRESH ) mv_dn = 1;
      }
    }
    // top side
    if( mv_up ) {
      latmax += step;
      mv_up = 0;
      ierr = calculate( lonmin, latmax, uz ); if(ierr) return ierr; uzMax = My_max( uzMax, fabs(uz) );
      if( fabs(uz) > THRESH ) { mv_up = 1; mv_le = 1; }
      ierr = calculate( lonmax, latmax, uz ); if(ierr) return ierr; uzMax = My_max( uzMax, fabs(uz) );
      if( fabs(uz) > THRESH ) { mv_up = 1; mv_ri = 1; }
      for( lon=lonmin+step; lon<lonmax && !mv_up; lon+=step ) {
        ierr = calculate( lon, latmax, uz ); if(ierr) return ierr; uzMax = My_max( uzMax, fabs(uz) );
        if( fabs(uz) > THRESH ) mv_up = 1;
      }
    }
  } while( mv_le || mv_ri || mv_dn || mv_up );

  return 0;
}


//=========================================================================
// Check and prepare grid for calculations
int cOkadaEarthquake::setupGrid( double threshUz, double resolution, cOgrd& u )
{
  int ierr;
  double lonmin,lonmax,latmin,latmax;

  ierr = getDeformArea( threshUz, lonmin, lonmax, latmin, latmax ); if(ierr) return ierr;

  return setupGrid( lonmin, lonmax, latmin, latmax, resolution, u );
}


//=========================================================================
// Check and prepare grid for calculations
int cOkadaEarthquake::setupGrid( double lonmin, double lonmax, double latmin, double latmax, double resolution, cOgrd& u )
{

  u.xmin = lonmin; u.xmax = lonmax;
  u.ymin = latmin; u.ymax = latmax;

  if( resolution < 0 ) {  // calculate step from fault widths
    #define NODES_PER_WP 20
    #define MAX_STEPS 500
    double step=RealMax;

    for( int n=0; n<nfault; n++ ) {
      if( fault[n].wp/NODES_PER_WP < step ) step = fault[n].wp/NODES_PER_WP;
    }
    u.dx = u.dy = step/REARTH*180/My_PI;
    if( u.dx*MAX_STEPS<(u.xmax-u.xmin) ) u.dx = (u.xmax-u.xmin) / MAX_STEPS;
    if( u.dx*MAX_STEPS<(u.ymax-u.ymin) ) u.dx = (u.ymax-u.ymin) / MAX_STEPS;
    u.dy = u.dx;
  }
  else {
    u.dy = u.dx = resolution;
  }

  u.nx = (int)((u.xmax-u.xmin)/u.dx + 1.e-10) + 1;
  u.ny = (int)((u.ymax-u.ymin)/u.dy + 1.e-10) + 1;
  if( u.nx < 1 || u.ny < 1 ) return -1;
  u.nnod = u.nx*u.ny;
  if( u.val ) delete [] u.val;
  u.val = new double[u.nnod];

  return 0;
}


//=========================================================================
// Calculate surface displacements by summing effect from all ruptures
int cOkadaEarthquake::calculate( double lon, double lat, double& uz, double& ulon, double &ulat )
{
  int n,ierr;
  double uzf,ulonf,ulatf;


  if( !finalized ) return Err.post("cOkadaEarthquake::calculate: eq not finalized");

  for( ulon=ulat=uz=0, n=0; n<nfault; n++ ) {
    ierr = fault[n].calculate( lon, lat, uzf, ulonf, ulatf ); if(ierr) return ierr;
    uz+= uzf; ulon += ulonf; ulat += ulatf;
  }

  return 0;
}


//=========================================================================
// Calculate surface displacements by summing effect from all ruptures
int cOkadaEarthquake::calculate( double lon, double lat, double& uz )
{
  int n,ierr;
  double uzf;


  if( !finalized ) return Err.post("cOkadaEarthquake::calculate: eq not finalized");

  for( uz=0, n=0; n<nfault; n++ ) {
    ierr = fault[n].calculate( lon, lat, uzf ); if(ierr) return ierr;
    uz += uzf;
  }

  return 0;
}


//=========================================================================
// Calculate surface displacements by summing effect from all ruptures
int cOkadaEarthquake::calculate( cOgrd& uZ )
{
  int i,j,n,ierr;
  double uzf;


  if( !finalized ) return Err.post("cOkadaEarthquake::calculate: eq not finalized");

  uZ = 0.;

  // calculate displacenents on a grid
  for( j=0; j<uZ.ny; j++ ) {
    for( i=0; i<uZ.nx; i++ ) {

      for( n=0; n<nfault; n++ ) {
        ierr = fault[n].calculate( uZ.getX(i,j), uZ.getY(i,j), uzf ); if(ierr) return ierr;
        uZ(i,j) = uZ(i,j) + uzf;
      }

    }
  }

  return 0;
}


//=========================================================================
// Calculate surface displacements by summing effect from all ruptures
int cOkadaEarthquake::calculate( cOgrd& uZ, cOgrd& uLon, cOgrd& uLat )
{
  int i,j,n,ierr;
  double uzf,ulonf,ulatf;

  if( !finalized ) return Err.post("cOkadaEarthquake::calculate: eq not finalized");

  uZ = 0.;
  uLon = uZ;
  uLat = uZ;

  // calculate displacenents on a grid
  for( j=0; j<uZ.ny; j++ ) {
    for( i=0; i<uZ.nx; i++ ) {

      for( n=0; n<nfault; n++ ) {
        ierr = fault[n].calculate( uZ.getX(i,j), uZ.getY(i,j), uzf, ulonf, ulatf ); if(ierr) return ierr;
        uZ(i,j) = uZ(i,j) + uzf;
        uLon(i,j) = uLon(i,j) + ulonf;
        uLat(i,j) = uLat(i,j) + ulatf;
      }

    }
  }

  return 0;
}


//=========================================================================
// print earthquake parameter data into a new string
char* cOkadaEarthquake::sprint()
{
  char *info,buf[256];
  int n,bufsize;
  double cord[2*4];


  bufsize = 64 + nfault*256;
  info = new char[bufsize];

  sprintf( info, "Mw=%.2f M0=%-g", getMw(), getM0() );
  sprintf( buf, "\nNumber of faults: %-3d", nfault ); strcat( info, buf );
  for( n=0; n<nfault; n++ ) {
    sprintf( buf, "\n  Fault %d(%d): length=%-.1f  width=%-.1f  slip=%-.2f  top=%-.2f",
             n+1, nfault, fault[n].length/1000, fault[n].width/1000, fault[n].slip, fault[n].getZtop()/1000 );
    strcat( info, buf );
    fault[n].getSurfaceTrack( cord );
    sprintf( buf, "\n    Surface track: %-.2f %-.2f / %-.2f %-.2f / %-.2f %-.2f / %-.2f %-.2f", cord[0],cord[1],cord[2],cord[3],cord[4],cord[5],cord[6],cord[7] );
    strcat( info, buf );
  }

  return info;
}
