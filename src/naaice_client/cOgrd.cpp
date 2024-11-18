#include <stdio.h>
#include <string.h>
#include <math.h>
#include "utilits.h"
#include "cOgrd.h"


int iabs( int i )
{
  return( (i<0) ? (-i) : i );
}


//=========================================================================
// Zero Constructor
cOgrd::cOgrd( )
{
  xmin = xmax = dx = 0.;
  nx = 0;
  ymin = ymax = dy = 0.;
  ny = 0;
  nnod = 0;
  geo = 1;
  val = NULL;
}


//=========================================================================
// Copy constructor similar to operator =
cOgrd::cOgrd( const cOgrd& grd )
{
  xmin=grd.xmin; xmax=grd.xmax; dx=grd.dx; nx=grd.nx;
  ymin=grd.ymin; ymax=grd.ymax; dy=grd.dy; ny=grd.ny;
  nnod=grd.nnod;
  geo=grd.geo;

  val = new double[nnod];
  memcpy( val, grd.val, nnod*sizeof(double) );
}


//=========================================================================
// Start grid from scattered data
cOgrd::cOgrd( int npt, double *x, double *y, double *z, int default_nx, double noval )
{
  int n;

  xmin = RealMax; xmax = -RealMax; ymin = RealMax; ymax = -RealMax;
  for( n=0; n<npt; n++ ) {
    if( x[n] < xmin ) xmin = x[n];
    if( x[n] > xmax ) xmax = x[n];
    if( y[n] < ymin ) ymin = y[n];
    if( y[n] > ymax ) ymax = y[n];
  }
  double tiny = (xmax-xmin) * 1.e-6;

  // Try to determinate if coordinates are distributed along regular grid (constant steps in both directions)

  // Assess dX and dY -- minimal distances between data points
  dx = dy = RealMax;
  for( n=0; n<npt-1; n++ ) {
    for( int nn=n+1; nn<npt; nn++ ) {
      double r = fabs( x[nn]-x[n] );
      if( r > tiny && r < dx ) dx = r;
      r = fabs( y[nn]-y[n] );
      if( r > tiny && r < dy ) dy = r;
    }
  }

  // Rounding correction of dX and dY
  nx = (xmax-xmin)/dx + 1;
  dx = (xmax-xmin)/(nx-1);
  ny = (ymax-ymin)/dy + 1;
  dy = (ymax-ymin)/(ny-1);

  // Check if coordinates are indeed aligned along the regular grid
  for( n=0; n<npt; n++ ) {
    int i = (x[n]-xmin)/dx;
    if( fabs(x[n]-(xmin+i*dx)) > tiny ) break;
    int j = (y[n]-ymin)/dy;
    if( fabs(y[n]-(ymin+j*dy)) > tiny ) break;
  }

  if( n == npt ) {
    // Means data points are indeed aligned along the regular grid
    // All previous estimations of grid parameters are correct
  }
  else {
    // Create grid based on default_nx (here default_nx is number of intervals between xmin and xmax)
    if( default_nx == 0 )
      dx = (xmax-xmin)/10;
    else
      dx = (xmax-xmin)/default_nx;
    nx = (xmax-xmin)/dx + 1;
    dy = dx;
    ny = (ymax-ymin)/dy + 1;
  }

  nnod = nx*ny;
  geo = 1;

  // Fill grid values with the default 'noval' value (passed by parameters)
  val = new double[nnod];
  for( n=0; n<nnod; n++ ) val[n]=noval;

  // Now place original data onto the grid. Assign value to the closest grid node
  for( n=0; n<npt; n++ ) {

    int i = (int)((x[n]-xmin)/dx);
    int j = (int)((y[n]-ymin)/dy);

    double fx = (x[n] - (xmin+dx*i))/dx;
    double fy = (y[n] - (ymin+dy*j))/dy;

    if( fx < 0.5 && fy < 0.5 )
      val[idx(i,j)] = z[n];
    else if( fx < 0.5 && fy >= 0.5 )
      val[idx(i,j+1)] = z[n];
    else if( fx >= 0.5 && fy < 0.5 )
      val[idx(i+1,j)] = z[n];
    else
      val[idx(i+1,j+1)] = z[n];
  }

}


//=========================================================================
// Destructor
cOgrd::~cOgrd()
{
  if(val) delete [] val;
}



//=========================================================================
double& cOgrd::operator() ( int i, int j )
{
  return( val[idx(i,j)] );
}


//=========================================================================
double& cOgrd::operator() ( int l )
{
  return( val[l] );
}


//=========================================================================
cOgrd& cOgrd::operator= ( const cOgrd& grd )
{
  xmin=grd.xmin; xmax=grd.xmax; dx=grd.dx; nx=grd.nx;
  ymin=grd.ymin; ymax=grd.ymax; dy=grd.dy; ny=grd.ny;
  nnod=grd.nnod;
  geo=grd.geo;

  if( val ) delete [] val;
  val = new double[nnod];
  memcpy( val, grd.val, nnod*sizeof(double) );

  return *this;
}


//=========================================================================
cOgrd& cOgrd::operator= ( double value )
{

  for( int l=0; l<nnod; l++ )
    val[l] = value;

  return *this;
}


//=========================================================================
cOgrd& cOgrd::operator*= ( double coeff )
{

  for( int l=0; l<nnod; l++ )
    val[l] *= coeff;

  return *this;
}


//=========================================================================
cOgrd& cOgrd::operator+= ( double cval )
{

  for( int l=0; l<nnod; l++ )
    val[l] += cval;

  return *this;
}


//=========================================================================
cOgrd& cOgrd::operator+= ( cOgrd& grd )
{
  int l;
  int i,j,i1,i2,j1,j2;


  // if the two grids have the same shape
  if( fabs(xmin-grd.xmin)<dx/10 && fabs(xmax-grd.xmax)<dx/10 && nx==grd.nx && fabs(ymin-grd.ymin)<dy/10 && fabs(ymax-grd.ymax)<dy/10 && ny==grd.ny ) {

    for( l=0; l<nnod; l++ )
      val[l] += grd.val[l];
  }
  else { // the two grids have different shapes. Do bi-linear interpolation

    // straightforward but somewhat slow variant
    //for( l=0; l<nnod; l++ )
      //val[l] += grd.getVal( getX(l), getY(l) );

    // accelerate: use only the actual part of the grid
    i1 = (int)((grd.xmin-xmin)/dx);
    if( i1 < 0 ) i1 = 0;
    i2 = (int)((grd.xmax-xmin)/dx) + 1;
    if( i2 > nx-1 ) i2 = nx-1;
    j1 = (int)((grd.ymin-ymin)/dy);
    if( j1 < 0 ) j1 = 0;
    j2 = (int)((grd.ymax-ymin)/dy) + 1;
    if( j2 > ny-1 ) j2 = ny-1;
    for( j=j1; j<=j2; j++ ) {
      for( i=i1; i<=i2; i++ ) {
        val[idx(i,j)] += grd.getVal( getX(i,j), getY(i,j) );
      }
    }
  }

  return *this;
}


//=========================================================================
// Initialize the grid
int cOgrd::initialize( double xmin0, double xmax0, int nx0, double ymin0, double ymax0, int ny0 )
{

  xmin = xmin0;
  xmax = xmax0;
  nx = nx0;
  dx = (xmax-xmin)/(nx-1);

  ymin = ymin0;
  ymax = ymax0;
  ny = ny0;
  dy = (ymax-ymin)/(ny-1);

  nnod = nx*ny;

  if( val ) delete [] val;

  val = new double[nnod];
  for( int l=0; l<nnod; l++ ) val[l]=nan("");

  return 0;
}


//=========================================================================
// Total reset
void cOgrd::reset()
{
  xmin = xmax = dx = 0.;
  nx = 0;
  ymin = ymax = dy = 0.;
  ny = 0;

  nnod = 0;

  if( val != NULL ) delete [] val;
  val = NULL;
}


//=========================================================================
// Reset values
void cOgrd::resetVal()
{
  for( int l=0; l<nnod; l++ ) val[l]=nan("");
}


//=========================================================================
// Reset values to a given value
void cOgrd::resetVal( double newval )
{
  for( int l=0; l<nnod; l++ ) val[l]=newval;
}


//=========================================================================
// Set value at given node
void cOgrd::setVal( double value, int i, int j )
{

  val[idx(i,j)] = value;

}


//=========================================================================
// Set value at given node
void cOgrd::setVal( double value, int idx )
{

  val[idx] = value;

}


//=========================================================================
// Get offset from I and J
int cOgrd::getIdx( int i, int j )
{
    return( idx(i,j) );
}


//=========================================================================
// Get IJ-indices from the offset
void cOgrd::getIJ( int idx, int& i, int& j )
{

  // I is the inner loop (data stored by rows)
  j = idx/nx;
  i = idx - j*nx;

}


//=========================================================================
// Get longitude from IJ-indeces
double cOgrd::getX( int i, int j )
{
  return( xmin + i*dx );
}


//=========================================================================
// Get longitude from the offset
double cOgrd::getX( int idx )
{
  int i,j;

  getIJ( idx, i, j );
  return getX(i,j);
}


//=========================================================================
// Get lattitude from IJ-indeces
double cOgrd::getY( int i, int j )
{
  return( ymin + j*dy );
}


//=========================================================================
// Get lattitude from the offset
double cOgrd::getY( int idx )
{
  int i,j;

  getIJ( idx, i, j );
  return getY(i,j);
}


//=========================================================================
// Get value at given node
double cOgrd::getVal( int idx )
{

  return( val[idx] );

}


//=========================================================================
// Get value at given node
double cOgrd::getVal( int i, int j )
{

  return( val[idx(i,j)] );

}


//=========================================================================
// Get value with interpolation (bi-linear)
double cOgrd::getVal( double x, double y )
{
  int i0,j0;
  double v00,v01,v10,v11;
  double fx,fy,val_l,val_r,result;


  i0 = (int)((x-xmin)/dx);
  if( i0<0 || (i0+1)>=nx ) return nan("");
  j0 = (int)((y-ymin)/dy);
  if( j0<0 || (j0+1)>=ny ) return nan("");

  fx = (x - (xmin+dx*i0))/dx;
  fy = (y - (ymin+dy*j0))/dy;

  if( isnan(v00 = getVal(i0  ,j0  )) ) return nan("");
  if( isnan(v01 = getVal(i0  ,j0+1)) ) return nan("");
  if( isnan(v10 = getVal(i0+1,j0  )) ) return nan("");
  if( isnan(v11 = getVal(i0+1,j0+1)) ) return nan("");

  val_l = (1-fy)*v00 + fy*v01;
  val_r = (1-fy)*v10 + fy*v11;

  result = (1-fx)*val_l + fx*val_r;

  return( result );
}


//=========================================================================
// Get maximal value on a grid
double cOgrd::getMaxVal()
{
  int l;
  double vmax;

  for( vmax=-RealMax, l=0; l<nnod; l++ )
    if( !isnan(val[l]) && (val[l] > vmax) )
      vmax = val[l];

  return vmax;
}


//=========================================================================
// Get maximal value and its position on a grid
double cOgrd::getMaxVal( int& i, int& j )
{
  int l,lmax;
  double vmax;

  for( lmax=0,vmax=-RealMax, l=0; l<nnod; l++ ) {
    if( !isnan(val[l]) && (val[l] > vmax) ) {
      vmax = val[l];
      lmax = l;
    }
  }

  getIJ( lmax, i, j );

  return vmax;
}


//=========================================================================
// Get minimal value on a grid
double cOgrd::getMinVal()
{
  int l;
  double vmin;


  for( vmin=RealMax, l=0; l<nnod; l++ )
    if( !isnan(val[l]) && (val[l] < vmin) )
      vmin = val[l];

  return vmin;
}


//=========================================================================
// Get minimal value and its position on a grid
double cOgrd::getMinVal( int& i, int& j )
{
  int l,lmin;
  double vmin;


  for( lmin=0,vmin=RealMax, l=0; l<nnod; l++ ) {
    if( !isnan(val[l]) && (val[l] < vmin) ) {
      vmin = val[l];
      lmin = l;
    }
  }

  getIJ( lmin, i, j );

  return vmin;
}


//=========================================================================
// Get maximal absolute value on a grid
double cOgrd::getMaxAbsVal()
{
  int l;
  double vmax;


  for( vmax=-RealMax, l=0; l<nnod; l++ )
    if( !isnan(val[l]) && (fabs(val[l]) > vmax) )
      vmax = fabs(val[l]);

  return vmax;
}


//=========================================================================
// Get maximal absolute value and its position on a grid
double cOgrd::getMaxAbsVal( int& i, int& j )
{
  int l,lmax;
  double vmax;


  for( lmax=0,vmax=-RealMax, l=0; l<nnod; l++ ) {
    if( !isnan(val[l]) && (fabs(val[l]) > vmax) ) {
      vmax = fabs(val[l]);
      lmax = l;
    }
  }

  getIJ( lmax, i, j );

  return vmax;
}


//=========================================================================
// Get maximal absolute value along grid boundaries
double cOgrd::getMaxAbsValBnd()
{
  int i,j;
  double vmax=-RealMax;

  for( i=0; i<nx; i++ ) {
    if( !isnan(val[idx(i,0)]) && (fabs(val[idx(i,0)]) > vmax) ) vmax = fabs(val[idx(i,0)]);
    if( !isnan(val[idx(i,ny-1)]) && (fabs(val[idx(i,ny-1)]) > vmax) ) vmax = fabs(val[idx(i,ny-1)]);
  }

  for( j=0; j<ny; j++ ) {
    if( !isnan(val[idx(0,j)]) && (fabs(val[idx(0,j)]) > vmax ) ) vmax = fabs(val[idx(0,j)]);
    if( !isnan(val[idx(nx-1,j)]) && (fabs(val[idx(nx-1,j)]) > vmax) ) vmax = fabs(val[idx(nx-1,j)]);
  }

  return vmax;
}


//=========================================================================
// Get min-max values on a grid
void cOgrd::getExtrema( double& vmin, double & vmax )
{
  int l;

  for( vmin=RealMax,vmax=-RealMax, l=0; l<nnod; l++ ) {
    if( !isnan(val[l]) ) {
      if( val[l] < vmin ) vmin = val[l];
      if( val[l] > vmax ) vmax = val[l];
    }
  }

}


//=========================================================================
// Integrate 'energy' over the grid (sum of power 2)
double cOgrd::getEnergy()
{
  double energy(0);

  for( int l=0; l<nnod; l++ ) {
    if( !isnan(val[l]) ) {
      energy += val[l]*val[l];
    }
  }

  return energy;
}


//=========================================================================
// Distance between the two points at the grid in kilometers
double cOgrd::distance( double x1, double y1, double x2, double y2)
{

  if( geo ) {
    // Geographical coordinates
    const double G2R = 3.14159265358979/180.;  // multiplyer to convert from degrees into radians
    const double Rearth = 6371.;  // in km!

    if( (x2-x1)*(x2-x1)+(y2-y1)*(y2-y1) > 1. ) {
      // Haversine formula for distance between any two points on the Earth surface
      // Distance has same unit as Earth radius
      double a = pow(sin(G2R*(y2-y1)/2), 2.) + cos(G2R*y1)*cos(G2R*y2)*pow(sin(G2R*(x2-x1)/2), 2.);
      return ( Rearth * 2 * asin(sqrt(a)) );
    }
    else {
      // small distance, less than 1 degree (~100 km) use simpler expression
      double dlat = G2R*(y2-y1)*Rearth;
      double dlon = G2R*(x2-x1)*Rearth*cos(G2R*(y1+y2)/2);
      return sqrt( dlon*dlon + dlat*dlat );
    }
  }
  else {
    // Cartesian coordinates
    return sqrt( (x2-x1)*(x2-x1)+(y2-y1)*(y2-y1) );
  }

}

double cOgrd::distance( int idx1, int idx2 )
{
  return distance( getX(idx1), getY(idx1), getX(idx2), getY(idx2) );
}

double cOgrd::distance( int i1, int j1, int i2, int j2 )
{
  return distance( getX(i1,j1), getY(i1,j1), getX(i2,j2), getY(i2,j2) );
}


//=========================================================================
// Get nearest node
int cOgrd::getNearestIdx( double x0, double y0 )
{

  if( x0<xmin || x0>xmax || y0<ymin || y0>ymax )
    return -1;

  int i0 = (int)((x0-xmin)/dx);
  int j0 = (int)((y0-ymin)/dy);

  double fx = (x0 - (xmin+dx*i0))/dx;
  double fy = (y0 - (ymin+dy*j0))/dy;

  if( fx < 0.5 && fy < 0.5 )
    return idx(i0,j0);
  else if( fx < 0.5 && fy >= 0.5 )
    return idx(i0,j0+1);
  else if( fx >= 0.5 && fy < 0.5 )
    return idx(i0+1,j0);
  else
    return idx(i0+1,j0+1);

}


//=========================================================================
// Get nearest conditioned node: isoline
int cOgrd::getNearestIdx( double x0, double y0, double viso, int direction )
{
  int i,j,i0,j0,rad,n;
  double valC,dValC;


  n = getNearestIdx( x0, y0 );
  if( n == -1 ) return -1;

  getIJ( n, i0,j0 );

  for( rad=0; rad<nx && rad<ny; rad++ ) {
    for( j=j0-rad; j<=j0+rad; j++ ) {
      for( i=i0-rad; i<=i0+rad; i++ ) {
        if( iabs(i-i0) != rad && iabs(j-j0) != rad ) continue;
        if( i<1 || i>nx-2 || j<1 || j>ny-2 ) continue;
        valC = val[idx(i,j)];
        if( isnan(valC) ) continue;
        dValC = valC-viso;
        for( int neib=1; neib<=8; neib++ ) {
          int in,jn;
          switch( neib ) {
            case 1: in=i-1; jn=j  ; break;
            case 2: in=i+1; jn=j  ; break;
            case 3: in=i  ; jn=j-1; break;
            case 4: in=i  ; jn=j+1; break;
            case 5: in=i-1; jn=j-1; break;
            case 6: in=i+1; jn=j+1; break;
            case 7: in=i-1; jn=j+1; break;
            case 8: in=i+1; jn=j-1; break;
          }
          if( ((*this)(in,jn)-viso) * dValC <= 0 ) {
            if( direction < 0 ) { if( valC <= viso) return idx(i,j); else return idx(in,jn); }
            if( direction > 0 ) { if( valC >= viso) return idx(i,j); else return idx(in,jn); }
            if( direction == 0 ) { if( fabs(dValC) < fabs((*this)(in,jn)-viso) ) return idx(i,j); else return idx(in,jn); }
          }
        } // neib
      } // i
    } // j
  } // rad

  return -1;
}


//=========================================================================
// Get nearest conditioned node: values range
// Attention! Current implementation assumes that nodes at the (n+1)'th orbit are all farther than nodes at the n'th orbit
int cOgrd::getNearestIdx( double x0, double y0, double rangemin, double rangemax )
{
  int i,j,i0,j0,rad,n;


  n = getNearestIdx( x0, y0 );
  if( n == -1 ) return -1;
  if( val[n] >= rangemin && val[n] <= rangemax ) return n;

  getIJ( n, i0,j0 );

  for( rad=1; rad<nx && rad<ny; rad++ ) {
    for( j=j0-rad; j<=j0+rad; j++ ) {
      for( i=i0-rad; i<=i0+rad; i++ ) {
        if( iabs(i-i0) != rad && iabs(j-j0) != rad ) continue;
        if( i<0 || i>nx-1 || j<0 || j>ny-1 ) continue;
        n = idx(i,j);
        if( isnan(val[n]) ) continue;
        if( val[n] >= rangemin && val[n] <= rangemax ) return n;
      }
    }
  } // rad

  return -1;
}


//=========================================================================
// Check if the shapes are equal
int cOgrd::isSameShapeTo( cOgrd& grd )
{
  if( xmin != grd.xmin ) return 0;
  if( xmax != grd.xmax ) return 0;
  if( nx != grd.nx ) return 0;
  if( ymin != grd.ymin ) return 0;
  if( ymax != grd.ymax ) return 0;
  if( ny != grd.ny ) return 0;

  return 1;
}


//=========================================================================
// Cut-off a subgrid
cOgrd* cOgrd::extract( int i1, int i2, int j1, int j2 )
{
  cOgrd *grd;

  if( i1 < 0 || i2 > (nx-1) || j1 < 0 || j2 > (ny-1) ) { Err.post("subGrid: bad ranges"); return NULL; }

  grd = new cOgrd();
  grd->initialize( getX(i1,0), getX(i2,0), (i2-i1+1), getY(0,j1), getY(0,j2), (j2-j1+1) );


  for( int j=j1; j<=j2; j++ ) {
    for( int i=i1; i<=i2; i++ ) {
      (*grd)(i-i1,j-j1) = this->getVal(i,j);
    }
  }

  return grd;
}


//=========================================================================
// Cut-off a subgrid
cOgrd* cOgrd::extract( double x1, double x2, double y1, double y2 )
{
  int i1,i2,j1,j2;

  i1 = (int)((x1-xmin)/dx); if( i1 < 0 ) i1 = 0;
  i2 = (int)((x2-xmin)/dx); if( i2 > (nx-1) ) i2 = nx-1;
  j1 = (int)((y1-ymin)/dy); if( j1 < 0 ) j1 = 0;
  j2 = (int)((y2-ymin)/dy); if( j2 > (ny-1) ) j2 = ny-1;

  return extract( i1, i2, j1, j2 );
}


//=========================================================================
// Resample to lower resolution

cOgrd* cOgrd::resample( int factor )
{
  int i,j,ii,jj;
  double xmaxN,ymaxN;

  // Get new number of nodes and new xmax, ymax
  for( ii=i=0; i<nx; i++ ) {
    if( (i/factor)*factor != i ) continue;
    ii++;
    xmaxN = getX(i,0);
  }
  for( jj=j=0; j<ny; j++ ) {
    if( (j/factor)*factor != j ) continue;
    jj++;
    ymaxN = getY(0,j);
  }

  cOgrd *grd = new cOgrd();
  grd->initialize( xmin, xmaxN, ii, ymin, ymaxN, jj );

  for( jj=j=0; j<ny; j++ ) {
    if( (j/factor)*factor != j ) continue;
    for( ii=i=0; i<nx; i++ ) {
      if( (i/factor)*factor != i ) continue;
      (*grd)(ii,jj) = (*this)(i,j);
      ii++;
    }
    jj++;
  }

  return grd;
}


//=========================================================================
// Intersection region with another grid
int cOgrd::getIntersectionRegion( const cOgrd &grd, int& imin, int& imax, int& jmin, int& jmax )
{

  if( xmin < grd.xmin ) {
    if( xmax < grd.xmin ) return -1;
    imin = (int)((grd.xmin-xmin)/dx);
  }
  else if( xmin <= grd.xmax ) {
    imin = 0;
  }
  else
    return -1;

  if( xmax < grd.xmin )
    return -1;
  else if( xmax <= grd.xmax ) {
    imax = nx-1;
  }
  else {
    imax = (int)((grd.xmax-xmin)/dx);
  }

  if( ymin < grd.ymin ) {
    if( ymax < grd.ymin ) return -1;
    jmin = (int)((grd.ymin-ymin)/dy);
  }
  else if( ymin <= grd.ymax ) {
    jmin = 0;
  }
  else
    return -1;

  if( ymax < grd.ymin )
    return -1;
  else if( ymax <= grd.ymax ) {
    jmax = ny-1;
  }
  else {
    jmax = (int)((grd.ymax-ymin)/dy);
  }

  return 0;
}



//=========================================================================
// Interpolate grid values from another O-grid (bi-linear)
int cOgrd::interpolateFrom( cOgrd &grd, double noval )
{
  int ierr,imin,imax,jmin,jmax;
  double v;

  ierr = getIntersectionRegion( grd, imin, imax, jmin, jmax ); if(ierr) return Err.post("cOgrd::interpolateFrom: grids do not overlap");

  for( int j=jmin; j<=jmax; j++ ) {
    for( int i=imin; i<=imax; i++ ) {
      v = grd.getVal( getX(i,j), getY(i,j) );
      if( isnan(v) ) v = noval;
      val[idx(i,j)] = v;
    }
  }

  return( 0 );
}


//=========================================================================
// Smooth data on grid
void cOgrd::smooth( int radius )
{
  int i,j,k,ik,jk;
  int l;
  double sumwt;
  double wt[10] = { 1.0, 0.5, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25 };

  if( radius == 0 ) return;

  cOgrd tmp( *this );

  for( i=0; i<nx; i++ ) {
    for( j=0; j<ny; j++ ) {

      l = idx(i,j);

      for( sumwt=tmp(l)=0, k=0; k<=radius; k++ ) {
        for( ik=i-k; ik<=i+k; ik++ ) {
          if( ik<0 || ik>=nx ) continue;
          for( jk=j-k; jk<=j+k; jk++ ) {
            if( jk<0 || jk>=ny ) continue;
            if( iabs(ik-i)==k || iabs(jk-j)==k ) {
              tmp(l) += wt[k] * ((*this)(ik,jk));
              sumwt += wt[k];
            }
          }
        }
      }
      tmp(l) /= sumwt;
    }
  }

  *this = tmp;
}
