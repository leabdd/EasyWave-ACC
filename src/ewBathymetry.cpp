#include <stdio.h>
#include "utilits.h"
#include "cOgrd.h"
#include "easywave.h"


int ewBathymetry( cOgrd& btm )
{
  int ierr;


  // try to read file as grid
  ierr = btm.read( Par.fileBathymetry );

/*
  // Simple bathymetry for tests
  btm.initialize( -5., 5., 60*10+1, -5., 5., 60*10+1 );
  btm.resetVal( -5000. );
  ierr = 0;
*/

  if( ierr == 0 ) ; // ok, file was read successfully as a grid file
  else if( ierr == -1 ) // grid file but some error during reading
    return ierr;
  else if( ierr == 1 ) // unknown grid format
    return Err.post( "Unknown bathymetry format" );
  else // unknown cOgrd::read return code
    return Err.post( "ewLoadBathymetry: unknown cOgrd::read return code" );


  // make bathymetry from topography and calculate stable CFL time step
  double dtLoc=RealMax;
  double dx = REARTH*g2r(btm.dx);
  for( int l=0; l<btm.nnod; l++ ) {

      btm(l) = -btm(l);

      if( btm(l) > 0 ) {

        if( btm(l) < Par.depthMin ) btm(l) = Par.depthMin;
        dtLoc = My_min( dtLoc, dx*cosdeg(btm.getY(l))/sqrt(9.81*btm(l)) );
    }
  }

  if( !Par.timestep ) { // time step not explicitly defined
    Log.print("Stable CFL time step: %g sec", dtLoc);

    // kind of round the time step

    if( dtLoc > 15 ) Par.timestep = 15.;
    else if( dtLoc > 10 ) Par.timestep = 10.;
    else if( dtLoc > 5 ) Par.timestep = 5.;
    else if( dtLoc > 4 ) Par.timestep = 4.;
    else if( dtLoc > 3 ) Par.timestep = 3.;
    else if( dtLoc > 2 ) Par.timestep = 2.;
    else if( dtLoc > 1 ) Par.timestep = 1.;
    else Par.timestep = 0.9*dtLoc;

    Log.print("timestep will be: %g sec", Par.timestep);
  }

  // Correct bathymetry for edge artefacts
  for( int i=0; i<btm.nx; i++ ) {
    if( btm(i,0) > 0 && btm(i,1) <= 0 ) btm(i,0) = 0;
    if( btm(i,btm.ny-1) > 0 && btm(i,btm.ny-2) <= 0 ) btm(i,btm.ny-1) = 0;
  }
  for( int j=0; j<btm.ny; j++ ) {
    if( btm(0,j) > 0 && btm(1,j) <= 0 ) btm(0,j) = 0;
    if( btm(btm.nx-1,j) > 0 && btm(btm.nx-2,j) <= 0 ) btm(btm.nx-1,j) = 0;
  }

  return 0;
}
