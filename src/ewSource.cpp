#include <stdio.h>
#include <string.h>
#include "utilits.h"
#include "cOkadaEarthquake.h"
#include "easywave.h"


//====================================================
int ewSource( cOgrd& btm, cOgrd& src )
{
  int ierr;
  double uzMin,uzMax;
  cOgrd uZ,uLon,uLat;


  // try to read file as grid
  Err.disable();
  ierr = uZ.read( Par.fileSource );
  Err.enable();

  if( ierr == 0 ) { // ok, file was read successfully as a grid file
    Log.print( "Source interpolated from grid" );
    if( Par.horiz ) {
      char *grdUlon = utlFileAddExtension( Par.fileSource, "lon" );
      ierr = uLon.read( grdUlon ); if( ierr ) return ierr;
      char *grdUlat = utlFileAddExtension( Par.fileSource, "lat" );
      ierr = uLat.read( grdUlat ); if( ierr ) return ierr;
    }
  }
  else if( ierr == -1 ) // grid file but some error during reading
    return ierr;
  else if( ierr == 1 ) { // unknown grid format: means the file is probably a fault file

    cOkadaEarthquake eq;

    ierr = eq.read( Par.fileSource ); if(ierr) return ierr;
    ierr = eq.finalizeInput(); if(ierr) return ierr;

    Log.print( "Earthquake source:" );
    for( int n=0; n<eq.nfault; n++ )
      Log.print( "  fault #%d: Mw=%g, slip=%g, L=%g, W=%g, G=%g", n+1, eq.fault[n].mw, eq.fault[n].slip, eq.fault[n].length/1000, eq.fault[n].width/1000, eq.fault[n].mu );

    // Automatically setup grid
    double resolution = 1./60.;
    eq.setupGrid( Par.ssh0Threshold, resolution, uZ );

    // Compute displacements on the grid(s)
    if( Par.horiz )
      eq.calculate( uZ, uLon, uLat );
    else
      eq.calculate( uZ );

  } // src_type == fault

  else // unknown cOgrd::read return code
    return Err.post( "ewSource: unknown cOgrd::read return code" );


  // Account for horizontal movements ("bathymetry-effect")
  // be sure uLon and uLat already exist and are have same dimensions as uZ
  if( Par.horiz ) {
    int ib,jb;
    double dbdx,dbdy;
    double lon,lat,dlon,dlat;
    dlat = g2r(btm.dy)*REARTH;

    for( int j=0; j<uZ.ny-1; j++ ) {
      lat = uZ.getY(0,j);
      dlon = dlat*cosdeg(lat);
      for( int i=0; i<uZ.nx-1; i++ ) {
        lon = uZ.getX(i,j);
        btm.getIJ( btm.getNearestIdx(lon,lat), ib, jb );
        dbdx = (-2*btm(ib-2,jb)-btm(ib-1,jb)+btm(ib+1,jb)+2*btm(ib+2,jb))/10/dlon;
        dbdy = (-2*btm(ib,jb-2)-btm(ib,jb-1)+btm(ib,jb+1)+2*btm(ib,jb+2))/10/dlat;
        uZ(i,j) = uZ(i,j) + uLon(i,j)*dbdx + uLat(i,j)*dbdy;
      }
    }
    uZ.write("uZ_h");
  }

  // Get maximum absolute surface vertical dislocation
  uZ.getExtrema( uzMin, uzMax );
  Log.print( "Initial vertical range: %g to %g m", uzMin, uzMax );

  if( Par.timeMax < 1.e-3 ) {
    uZ.write("ssh0.grd", Par.fmt2Dout);
    Log.print( "Source saved as 'ssh0.grd'" );
    return 0;
  }

  // Final interpolation to the bathymetric grid
  src = btm;
  src = 0.;
  ierr = src.interpolateFrom( uZ, 0. );

  // cut small deformations according to the two minimum-uplift thresholds
  if( Par.ssh0Threshold != 0 ) {
    double uzAbs = My_max(uzMax, -uzMin);
    double thresh = (Par.ssh0Threshold > 0 ? Par.ssh0Threshold : -Par.ssh0Threshold*uzAbs);

    for( int l=0; l<src.nnod; l++ )
      if( fabs(src(l)) < thresh ) src(l) = 0.;
  }

  return 0;
}
