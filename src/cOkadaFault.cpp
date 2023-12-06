#include <stdio.h>
#include <string.h>
#include <math.h>
#include "utilits.h"
#include "cOkadaFault.h"

cOptions OptSclaws(3,  "BLS | W&C | L2W",  "Blaser | Wells and Coppersmith | Japan: Length=2*Width");
enum {                                  FLT_SCL_BLS=0,     FLT_SCL_WAC,          FLT_SCL_L2W };

cOptions OptRefpos(5,  "CENTER | BOTTOM-LEFT | TOP-LEFT | BOTTOM-MIDDLE | TOP-MIDDLE",  "Okada's coord.: (L/2,W/2) | Okada's coord.: (0,0) | Okada's coord.: (0,W) | Okada's coord.: (L/2,0) | Okada's coord.: (L/2,W)");
enum {                FLT_POS_C=0, FLT_POS_BL, FLT_POS_TL, FLT_POS_BM,    FLT_POS_TM };

static int flag_ad;  // flag to adjust depth

//=========================================================================
// Constructor
cOkadaFault::cOkadaFault()
{
  lat = lon = depth = strike = dip = rake = RealMax;
  mw = slip = length = width = 0.;
  refpos = FLT_POS_C;
  sclaw = FLT_SCL_BLS;
  mu = DEFAULT_RIGIDITY;
  // derivative parameters
  zbot = sind = cosd = sins = coss = tand = coslat = wp = dslip = sslip = 0;
  // flags
  checked = 0;
}



//=========================================================================
// Destructor
cOkadaFault::~cOkadaFault()
{
}


//=========================================================================
// Reset
void cOkadaFault::reset()
{
  lat = lon = depth = strike = dip = rake = RealMax;
  mw = slip = length = width = 0.;
  refpos = FLT_POS_C;
  mu = DEFAULT_RIGIDITY;
  sclaw = FLT_SCL_BLS;
  zbot = sind = cosd = sins = coss = tand = coslat = wp = dslip = sslip = 0;
  checked = 0;
}


//=========================================================================
// read fault parameters from input string. read only. consistency check in separate method
int cOkadaFault::read( char *faultparam )
{
  char *cp,buf[64];


  // origin location
  cp = strstr( faultparam, "-loc" );
  if( cp ) {
    if( sscanf( cp, "%*s %lf %lf %lf", &lon, &lat, &depth ) != 3 ) return Err.post( "cOkadaFault::read: position" );
    depth = fabs(depth)*1000;
  }

  // adjust depth if fault breaks through surface
  flag_ad = 0;
  cp = strstr( faultparam, "-ad" );
  if( cp ) flag_ad = 1;

  // reference point
  cp = strstr( faultparam, "-refpos" );
  if( cp  ) {
    if( sscanf( cp, "%*s %s", buf ) != 1 ) return Err.post( "cOkadaFault::read: refpos" );
    refpos = OptRefpos.getI(buf); if( refpos == -1 ) return Err.post( "cOkadaFault::read: invalid position keyword" );
  }

  // magnitude
  cp = strstr( faultparam, "-mw" );
  if( cp ) if( sscanf( cp, "%*s %lf", &mw ) != 1 ) return Err.post( "cOkadaFault::read: mw" );

  // slip
  cp = strstr( faultparam, "-slip" );
  if( cp ) if( sscanf( cp, "%*s %lf", &slip ) != 1 ) return Err.post( "cOkadaFault::read: slip" );

  // strike
  cp = strstr( faultparam, "-strike" );
  if( cp ) if( sscanf( cp, "%*s %lf", &strike ) != 1 ) return Err.post( "cOkadaFault::read: strike" );

  // dip
  cp = strstr( faultparam, "-dip" );
  if( cp ) if( sscanf( cp, "%*s %lf", &dip ) != 1 ) return Err.post( "cOkadaFault::read: dip" );

  // rake
  cp = strstr( faultparam, "-rake" );
  if( cp ) if( sscanf( cp, "%*s %lf", &rake ) != 1 ) return Err.post( "cOkadaFault::read: rake" );

  // length and width
  cp = strstr( faultparam, "-size" );
  if( cp ) {
    char buf2[16];

    if( sscanf( cp, "%*s %s %s", buf, buf2 ) != 2 ) return Err.post( "cOkadaFault::read: size" );

    if( !stricmp(buf,"auto") ) {
      // following command line parameter should be scaling relations keyword
      sclaw = OptSclaws.getI(buf2);
      if( sclaw == -1 ) return Err.post( "cOkadaFault::read: invalid scaling law keyword" );
    }
    else {
      // explicitly given L and W
      if( sscanf( buf, "%lf", &length ) != 1 ) return Err.post( "cOkadaFault::read: size" );
      if( sscanf( buf2, "%lf", &width ) != 1 ) return Err.post( "cOkadaFault::read: size" );
      length *= 1000;
      width *= 1000;
    }
  }

  // rigidity
  cp = strstr( faultparam, "-rigidity" );
  if( cp ) {
    if( sscanf( cp, "%*s %lf", &mu ) != 1 ) return Err.post( "cOkadaFault::read: rigidity" );
    mu *= 1.e+9;
  }

  return 0;
}


//================================================================================
int cOkadaFault::check()
// Check readed fault parameters for consistency and calculate secondary parameters
{
  int ierr;

  // check necessary parameters
  if( lon == RealMax ) { Err.post( "cOkadaFault::check: lon" ); return FLT_ERR_DATA; }
  if( lat == RealMax ) { Err.post( "cOkadaFault::check: lat" ); return FLT_ERR_DATA; }
  if( depth == RealMax ) { Err.post( "cOkadaFault::check: depth" ); return FLT_ERR_DATA; }
  if( strike == RealMax ) { Err.post( "cOkadaFault::check: strike" ); return FLT_ERR_STRIKE; }
  if( rake == RealMax ) { Err.post( "cOkadaFault::check: rake" ); return FLT_ERR_DATA; }
  if( dip == RealMax ) { Err.post( "cOkadaFault::check: dip" ); return FLT_ERR_DATA; }

  // cache trigonometric expressions
  sind = sindeg( dip );
  cosd = cosdeg( dip );
  sins = sindeg( 90-strike );
  coss = cosdeg( 90-strike );
  tand = tandeg( dip );
  coslat = cosdeg( lat );


  // branching through given mw or slip
  if( !mw && !slip ) {
    Err.post( "cOkadaFault::check: expected either mw, or slip" ); return FLT_ERR_DATA;
  }
  else if( !mw && slip ) {
    if( slip<0 ) {
      rake = rake - 180;
      slip = -slip;
    }
    if( !length || !width ) {
      Err.post( "cOkadaFault::check: slip requires both length and width" ); return FLT_ERR_DATA;
    }
    mw = 2./3. * (log10(mu*length*width*slip) - 9.1);
  }
  else if( mw && !slip ) {
    if( !length && !width ) {
      ierr = scale(); if(ierr) return ierr;
    }
    else if( length && width ) {
      ;
    }
    else {
      Err.post( "cOkadaFault::check: length and width should always accompany each other" ); return FLT_ERR_DATA;
    }
    slip = mw2m0() / mu / length / width;
  }
  else { // if( mw && slip )
    Err.post( "cOkadaFault::check: expected either mw, or slip" ); return FLT_ERR_DATA;
  }


  // calculate bottom of the fault
  switch( refpos ) {
    double ztop;
  case FLT_POS_C:
    ztop = depth - width/2*sind;
    if( ztop < 0 ) {
      if( flag_ad ) {
        ztop = 0.;
        depth = ztop + width/2*sind;
      }
      else {
        Err.post( "cOkadaFault::check: negative ztop" );
        return FLT_ERR_ZTOP;
      }
    }
    zbot = depth + width/2*sind;
    break;
  case FLT_POS_TL:
  case FLT_POS_TM:
    zbot = depth + width*sind;
    break;
  case FLT_POS_BL:
  case FLT_POS_BM:
    ztop = depth - width*sind;
    if( ztop < 0 ) {
      if( flag_ad ) {
        ztop = 0.;
        depth = ztop + width*sind;
      }
      else {
        Err.post( "cOkadaFault::check: negative ztop" );
        return FLT_ERR_ZTOP;
      }
    }
    zbot = depth;
    break;
  }

  // slip components
  dslip = slip*sindeg(rake);
  sslip = slip*cosdeg(rake);

  // surface projection of width
  wp = width*cosd;

  checked = 1;

  return 0;
}


//================================================================================
// Implying scaling laws to fault length and width
int cOkadaFault::scale()
// Fault type depends on the rake angle as following: rake varies from 0° to 180° and from 0° to -180°.
// Positive rake angles larger than 20° from the horizontal axis mean reverse (thrust) faults:
// negative rake angles with absolute values larger than 20° from the horizontal axis mean normal faults
// rake directions within +/-20° from horizontal axis mean strike-slip faults
{
  double lgL,lgW;

  if( sclaw == FLT_SCL_BLS ) { // Blaser et al. (2010)

    if( fabs(rake) > 20 && fabs(rake) < 160 ) {
      if( rake > 0 ) { // reverse faulting
        lgL = -2.37 + 0.57*mw;
        lgW = -1.86 + 0.46*mw;
      }
      else { // normal faulting
        lgL = -1.91 + 0.52*mw;
        lgW = -1.20 + 0.36*mw;
      }
    }
    else { // strike-slip faulting
      lgL = -2.69 + 0.64*mw;
      lgW = -1.12 + 0.33*mw;
    }
  }

  else if( sclaw == FLT_SCL_L2W ) { // "Okal" relations used by JMA, where L=2W
    lgL = -1.80 + 0.50*mw;
    lgW = lgL - log10(2.);  // since W=L/2
  }

  else if( sclaw == FLT_SCL_WAC ) { // Wells and Coppersmith
    if( fabs(rake) > 20 && fabs(rake) < 160 ) {
      if( rake > 0 ) { // reverse faulting
        lgL = -2.42 + 0.58*mw;
        lgW = -1.61 + 0.41*mw;
      }
      else { // normal faulting
        lgL = -1.88 + 0.50*mw;
        lgW = -1.14 + 0.35*mw;
      }
    }
    else { // strike-slip faulting
      lgL = -2.57 + 0.62*mw;
      lgW = -0.76 + 0.27*mw;
    }
  }

  else
    return Err.post("cOkadaFault::scale: unknown scaling law");

  length = pow( 10., lgL ) * 1000;
  width = pow( 10., lgW ) * 1000;

  return 0;
}


//=========================================================================
double cOkadaFault::mw2m0()
{
  return pow(10., 3.*mw/2 + 9.1);
}


//=========================================================================
double cOkadaFault::getM0()
{
  if( !checked ) { Err.post( "cOkadaFault::getM0: fault not checked" ); return -RealMax; }

  return mw2m0();
}

//=========================================================================
double cOkadaFault::getMw()
{
  if( !checked ) { Err.post( "cOkadaFault::getMw: fault not checked" ); return -RealMax; }

  return mw;
}


//=========================================================================
double cOkadaFault::getZtop()
{
  return( zbot - width*sind );
}

//=========================================================================
int cOkadaFault::getSurfaceTrack( double *cord )
{
  local2global( 0., 0., cord[0], cord[1] );
  local2global( 0., wp, cord[2], cord[3] );
  local2global( length, wp, cord[4], cord[5] );
  local2global( length, 0., cord[6], cord[7] );

  return 0;
}

//=========================================================================
int cOkadaFault::global2local( double glon, double glat, double& lx, double& ly )
// from global geographical coordinates into local Okada's coordinates
{
  double x,y;

  // center coordinate system to refpos (lon/lat), convert to meters
  y = REARTH * g2r(glat - lat);
  x = REARTH * coslat * g2r(glon - lon);

  // rotate according to strike
  lx =  x*coss + y*sins;
  ly = -x*sins + y*coss;

  // finally shift to Okada's origin point (BL)
  switch( refpos ) {
  case FLT_POS_C:  lx = lx + length/2; ly = ly + wp/2; break;
  case FLT_POS_TM: lx = lx + length/2; ly = ly + wp  ; break;
  case FLT_POS_TL: lx = lx           ; ly = ly + wp  ; break;
  case FLT_POS_BL: lx = lx           ; ly = ly       ; break;
  case FLT_POS_BM: lx = lx + length/2; ly = ly       ; break;
  }

  return 0;
}



//=========================================================================
int cOkadaFault::local2global( double lx, double ly, double& glon, double& glat )
// from local Okada's coordinates to global geographical
{
  double x=0.,y=0.,gx,gy;


  // define local coordinates relative to the fault refpos
  switch( refpos ) {
  case FLT_POS_C:  x = lx - length/2; y = ly - wp/2; break;
  case FLT_POS_TM: x = lx - length/2; y = ly - wp  ; break;
  case FLT_POS_TL: x = lx           ; y = ly - wp  ; break;
  case FLT_POS_BL: x = lx           ; y = ly       ; break;
  case FLT_POS_BM: x = lx - length/2; y = ly       ; break;
  }

  // back-rotate to geographical axes (negative strike!). Values are still in meters!
  gx =  x*coss + y*(-sins);
  gy = -x*(-sins) + y*coss;

  // convert meters to degrees. This is offset in degrees relative to refpos. Add refpos coordinates for absolute values
  glat = r2g(gy/REARTH) + lat;
  glon = r2g(gx/REARTH/cosdeg(lat)) + lon;

  return 0;
}


//=========================================================================
int cOkadaFault::calculate( double lon0, double lat0, double& uz, double& ulon, double &ulat )
{
  double x,y,ux,uy;


  if( !checked ) { Err.post( "cOkadaFault::calculate: attempt with non-checked fault" ); return FLT_ERR_INTERNAL; }

  global2local( lon0, lat0, x, y );

  // Okada model
  okada( length, width, zbot, sind, cosd, sslip, dslip, x, y, 1, ux,uy,uz );
  if( isnan(uz) || isnan(ulon) || isnan(ulat) ) { Err.post( "cOkadaFault::calculate: NaN" ); return FLT_ERR_INTERNAL; }

  // back-rotate horizontal deformations to global coordinates (negative strike!)
  ulon =  ux*coss + uy*(-sins);
  ulat = -ux*(-sins) + uy*coss;

  return 0;
}



//=========================================================================
int cOkadaFault::calculate( double lon0, double lat0, double &uz )
{
  double x,y,ux,uy;


  if( !checked ) { Err.post( "cOkadaFault::calculate: attempt with non-checked fault" ); return FLT_ERR_INTERNAL; }

  global2local( lon0, lat0, x, y );

  // Okada model
  okada( length, width, zbot, sind, cosd, sslip, dslip, x, y, 0, ux,uy,uz );
  if( isnan(uz) ) { Err.post( "cOkadaFault::calculate: NaN" ); return FLT_ERR_INTERNAL; }

  return 0;
}



//=========================================================================
// assess deformed area
int cOkadaFault::getDeformArea( double threshUz, double& lonmin, double& lonmax, double& latmin, double& latmax )
{
  #define THRESH (threshUz > 0 ? threshUz : -threshUz*uzMax)
  int ierr;
  double corner[8],step,lon,lat,uz,uzMax;


  if( !checked ) return Err.post("cOkadaFault::getDeformArea: fault not checked");

  // Approximate initial area by the surface envelope of the fault(s) corners
  lonmin = latmin = RealMax;
  lonmax = latmax = -RealMax;
  getSurfaceTrack( corner );
  lonmin = My_min(lonmin,corner[0]); lonmin = My_min(lonmin,corner[2]); lonmin = My_min(lonmin,corner[4]); lonmin = My_min(lonmin,corner[6]);
  lonmax = My_max(lonmax,corner[0]); lonmax = My_max(lonmax,corner[2]); lonmax = My_max(lonmax,corner[4]); lonmax = My_max(lonmax,corner[6]);
  latmin = My_min(latmin,corner[1]); latmin = My_min(latmin,corner[3]); latmin = My_min(latmin,corner[5]); latmin = My_min(latmin,corner[7]);
  latmax = My_max(latmax,corner[1]); latmax = My_max(latmax,corner[3]); latmax = My_max(latmax,corner[5]); latmax = My_max(latmax,corner[7]);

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
