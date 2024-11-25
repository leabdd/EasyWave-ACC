#ifndef OGRD_H
#define OGRD_H

extern cOptions OptGrdFormats;

// Calculate absolute offset from IJ-indices. Values are stored by rows.
#define idx(i,j) this->nx*(j)+(i)

class cOgrd
{

protected:


public:
  int nx,ny;
  int nnod;
  int geo;            // 1 if grid is in lon/lat [default], otherwise coordinate system is cartesian
  double xmin,xmax;
  double ymin,ymax;
  double dx,dy;
  double *val;

  cOgrd();
  cOgrd( const cOgrd& );
  cOgrd( int npt, double *x, double *y, double *z, int default_nx, double noval );
  ~cOgrd();
  double& operator() ( int i, int j );
  double& operator() ( int idx );
  cOgrd& operator= ( const cOgrd& grd );
  cOgrd& operator= ( double value );
  cOgrd& operator*= ( double coeff );
  cOgrd& operator+= ( double coeff );
  cOgrd& operator+= ( cOgrd& grd );

  int initialize( double xmin0, double xmax0, int nx0, double ymin0, double ymax0, int ny0 );
  void reset();
  void resetVal();
  void resetVal( double newval );

  void setVal( double value, int i, int j );
  void setVal( double value, int idx );

  int getIdx( int i, int j );
  void getIJ( int idx, int& i, int& j );
  double getX( int i, int j );
  double getX( int idx );
  double getY( int i, int j );
  double getY( int idx );
  double getVal( int idx );
  double getVal( int i, int j );
  double getVal( double x, double y );
  double getMaxVal();
  double getMaxVal( int& i, int& j );
  double getMinVal();
  double getMinVal( int& i, int& j );
  double getMaxAbsVal();
  double getMaxAbsVal( int& i, int& j );
  double getMaxAbsValBnd();
  double getEnergy();
  void getExtrema( double& vmin, double & vmax );
  double distance( double x1, double y1, double x2, double y2);
  double distance( int idx1, int idx2 );
  double distance( int i1, int j1, int i2, int j2 );
  int getNearestIdx( double x, double y );
  int getNearestIdx( double x, double y, double visoline, int direction );
  int getNearestIdx( double x, double y, double rangemin, double rangemax );

  int isSameShapeTo( cOgrd& grd );
  cOgrd* extract( int i1, int i2, int j1, int j2 );
  cOgrd* extract( double x1, double x2, double y1, double y2 );
  cOgrd* resample( int factor );
  int getIntersectionRegion( const cOgrd &grd, int& imin, int& imax, int& jmin, int& jmax );
  int interpolateFrom( cOgrd &grd, double noval );

  char *whichFormat( const char *fname );
  int read( const char *fname );
  int write( const char *fname, const char *fmt );
  int write( const char *fname );

  void smooth( int radius );

private:
  int read_DSAA( const char *fname );
  int write_DSAA( const char *fname );
  int read_DSBB( const char *fname );
  int write_DSBB( const char *fname );
  int write_DOUBLE( const char *fname );
  int read_ESRI( const char *fname );
  int write_ESRI( const char *fname );
  int read_XYZ( const char *fname );
  int write_XYZ( const char *fname );
  int read_GEBCO( const char *fname );
};


class cOgrdSparse {

private:
  FILE *fdat;

public:
  char *fileInd;
  char *fileGrd;
  char *aboutInd;
  char *aboutDat;
  char *recID;
  int nInd;
  int *ind;
  int nTime;
  float *timef;
  float *dataf;

  cOgrdSparse();
  ~cOgrdSparse();
  int readInd( const char *fname );
  int writeInd( const char *fileInd, const char *fileGrd, const char *strAbout, int nInd, int* grdInd );
  int open( const char *fileData );
  int next();
  int seek( const char *recordID );
  int append( const char *fData, const char *recordID, float times, float *data );
  int append( const char *fData, const char *recordID, int nt, float *times, float **data );
  int openOld( const char *fileData );
  int nextOld();
};

#endif  // OGRD_H
