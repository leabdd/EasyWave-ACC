#include <stdio.h>
#include <string.h>
#include <math.h>
#include "utilits.h"
#include "cOgrd.h"

#define ROWWISE 1
#define COLWISE 2
#define TOP2BOT -1
#define BOT2TOP 1

cOptions OptGrdFormats( 5, "DSAA | DSBB | DOUBLE (write only) | ESRI | XYZ | GEBCO", "GoldenSoftware text | GoldenSoftware binary | ESRI (ArcGIS) text | text 3 columns | GEBCO CDL text dump from NetCDF");


//=========================================================================
// Determine format of a grid file
// Returns: format keyword on success, or 'unknown', or NULL by file open/read error
char *cOgrd::whichFormat( const char *fname )
{
  int ierr;
  #define KWLEN 254
  char keyword[KWLEN];
  float x,y,z;


  // Attempt to determine file format from the beginning of the file. Try to find a keyword.
  FILE *fp = fopen(fname,"rb"); if(!fp) { Err.post(Err.msgOpenFile(fname)); return NULL; }
  ierr = fread( keyword,1,KWLEN, fp );
  fclose( fp );

  if( !strincmp(keyword, "DSAA", 4) )        return strdup("DSAA");
  else if( !strincmp(keyword, "DSBB", 4) )   return strdup("DSBB");
  else if( !strincmp(keyword, "ncols", 5) )  return strdup("ESRI");
  else if( !strincmp(keyword, "netcdf", 6) ) return strdup("GEBCO");
  else if( sscanf(keyword," %f %f %f", &x, &y, &z) == 3 ) return strdup("XYZ");
  else return strdup("unknown");
}


//=========================================================================
// Read grid file. Can handle different 2D grid formats.
// for currently supported formats see header file cOgrdIO.h
// Returns: 0 on success, -1 by error, 1 in case of unknown file format
int cOgrd::read( const char *fname )
{
  int ierr;
  char *keyword;

  keyword = whichFormat( fname ); if( !keyword ) return -1;

  if( !strincmp(keyword, "DSAA", 4) )        { ierr = read_DSAA(fname); if(ierr) return -1; else return 0; }
  else if( !strincmp(keyword, "DSBB", 4) )   { ierr = read_DSBB(fname); if(ierr) return -1; else return 0; }
  else if( !strincmp(keyword, "ESRI", 4) )  { ierr = read_ESRI(fname); if(ierr) return -1; else return 0; }
  else if( !strincmp(keyword, "GEBCO", 5) ) { ierr = read_GEBCO(fname); if(ierr) return -1; else return 0; }
  else if( !strincmp(keyword, "XYZ", 3) ) { ierr = read_XYZ(fname); if(ierr) return -1; else return 0; }
  else if( !strincmp(keyword, "unknown", 7) ) { return 1; }
  else { return -2; }
}


//=========================================================================
// write down the grid
int cOgrd::write( const char *fname, const char *fmt )
{

  if( !strincmp(fmt, "DSAA", 4) ) return write_DSAA( fname );
  else if( !strincmp(fmt, "DSBB", 4) ) return write_DSBB( fname );
  else if( !strincmp(fmt, "Double", 6) ) return write_DOUBLE( fname );
  else if( !strincmp(fmt, "ESRI", 4) ) return write_ESRI( fname );
  else if( !strincmp(fmt, "XYZ", 3) ) return write_XYZ( fname );
  else if( !strincmp(fmt, "GEBCO", 8) ) return Err.post("cOgrd::write: cannot make output in GEBCO format");
  else
    return Err.post("cOgrd::write: unknown format keyword");
}


//=========================================================================
// write down the grid in default format: DSBB
int cOgrd::write( const char *fname )
{
  return write_DSBB( fname );
}


//=========================================================================
// Golden Software text file (DSAA)
int cOgrd::read_DSAA( const char *grdfile )
{
  FILE *fp;
  char dsaa_label[8],buf[32];
  int ierr;
  const char* errmsg = "Not a valid DSAA file";
  #define RET_ERR { fclose(fp); return Err.post(errmsg); }


  if( (fp = fopen( grdfile, "rt" )) == NULL ) return Err.post(Err.msgOpenFile(grdfile));
  ierr = fscanf( fp, "%s", dsaa_label ); if( ierr!=1 || strcmp(dsaa_label,"DSAA") ) RET_ERR
  ierr = fscanf( fp, " %d %d ", &nx, &ny ); if( ierr!=2 ) RET_ERR
  ierr = fscanf( fp, " %lf %lf ", &xmin, &xmax ); if( ierr!=2 ) RET_ERR
  ierr = fscanf( fp, " %lf %lf ", &ymin, &ymax ); if( ierr!=2 ) RET_ERR
  ierr = fscanf( fp, " %*s %*s " );   // zmin, zmax

  nnod = nx*ny;
  dx = (xmax-xmin)/(nx-1);
  dy = (ymax-ymin)/(ny-1);

  if( val ) delete [] val;
  val = new double[nnod];
  for( int l=0; l<nnod; l++ ) val[l]=nan("");

  for( int j=0; j<ny; j++ ) {
    for( int i=0; i<nx; i++ ) {
      ierr = fscanf( fp, " %s", buf );
      if(ierr != 1) RET_ERR
      if( sscanf( buf, " %lf", &val[idx(i,j)] ) != 1 ) val[idx(i,j)] = nan("");
    }
  }

  fclose( fp );

  return 0;
}

int cOgrd::write_DSAA( const char *fname )
{
  FILE *fp;
  int i,j,cnt;

  char *f_name = new char [strlen(fname)+5];
  sprintf( f_name, "%s.grd", fname );
  fp = fopen( f_name, "wt" );
  delete [] f_name;

  fprintf( fp, "DSAA\n" );
  fprintf( fp, "%d %d\n", nx, ny );
  fprintf( fp, "%f %f\n", xmin, xmax );
  fprintf( fp, "%f %f\n", ymin, ymax );
  double vmin,vmax;
  getExtrema( vmin, vmax );
  fprintf( fp, "%f %f\n", vmin, vmax );

  for( cnt=0, j=0; j<ny; j++ ) {
    for( i=0; i<nx; i++ ) {
      cnt++;
      if( isnan(val[idx(i,j)]) )
        fprintf( fp, " NaN" );
      else
        fprintf( fp, " %g", val[idx(i,j)] );
      if( cnt == 10 ) {
        fprintf( fp, "\n" );
        cnt = 0;
      }
    }
    fprintf( fp, "\n\n" );
    cnt = 0;
  }

  fclose( fp );

  return 0;
}


//=========================================================================
// Golden Software binary file (DSBB)
int cOgrd::read_DSBB( const char *grdfile )
{
  FILE *fp;
  char buf[8]; memset(buf,0,8);
  int ierr;
  short shval;
  float fval;
  double dval;
  const char* errmsg = "Not a valid DSBB file";
  #define RET_ERR { fclose(fp); return Err.post(errmsg); }


  if( (fp = fopen( grdfile, "rb" )) == NULL ) return Err.post(Err.msgOpenFile(grdfile));
  ierr = fread( buf, 4, 1, fp ); if( ierr!=1 || strncmp(buf,"DSBB",4) ) RET_ERR
  ierr = fread( &shval, sizeof(short), 1, fp ); nx = shval;
  ierr = fread( &shval, sizeof(short), 1, fp ); ny = shval;
  ierr = fread( &xmin, sizeof(double), 1, fp ); ierr = fread( &xmax, sizeof(double), 1, fp );
  ierr = fread( &ymin, sizeof(double), 1, fp ); ierr = fread( &ymax, sizeof(double), 1, fp );
  ierr = fread( &dval, sizeof(double), 1, fp ); ierr = fread( &dval, sizeof(double), 1, fp ); // zmin zmax

  nnod = nx*ny;
  dx = (xmax-xmin)/(nx-1);
  dy = (ymax-ymin)/(ny-1);

  if( val ) delete [] val;
  val = new double[nnod];
  //for( int l=0; l<nnod; l++ ) val[l]=nan("");

  for( int j=0; j<ny; j++ ) {
    for( int i=0; i<nx; i++ ) {
      ierr = fread( &fval, sizeof(float), 1, fp );
      val[idx(i,j)] = (double)fval;
    }
  }

  fclose( fp );

  return 0;
}

int cOgrd::write_DSBB( const char *fname )
{
  FILE *fp;
  short i2buf;
  float r4buf;
  double vmin,vmax;
  int i,j;

  char *f_name = new char [strlen(fname)+5];
  sprintf( f_name, "%s.grd", fname );
  fp = fopen( f_name, "wb" );
  delete [] f_name;

  fwrite( "DSBB", 4,1, fp );
  i2buf = (short)nx; fwrite( &i2buf, sizeof(short), 1, fp );
  i2buf = (short)ny; fwrite( &i2buf, sizeof(short), 1, fp );
  fwrite( &xmin, sizeof(double), 1, fp );
  fwrite( &xmax, sizeof(double), 1, fp );
  fwrite( &ymin, sizeof(double), 1, fp );
  fwrite( &ymax, sizeof(double), 1, fp );
  getExtrema( vmin, vmax );
  fwrite( &vmin, sizeof(double), 1, fp );
  fwrite( &vmax, sizeof(double), 1, fp );

  for( j=0; j<ny; j++ ) {
    for( i=0; i<nx; i++ ) {
      r4buf = (float)val[idx(i,j)];
      fwrite( &r4buf, sizeof(float), 1, fp );
    }
  }

  fclose( fp );

  return 0;
}

//=========================================================================
// Write Double Binary File
int cOgrd::write_DOUBLE( const char *fname )
{
  FILE *fp;
  int i2buf;
  double r4buf;
  double vmin,vmax;
  int i,j;

  char *f_name = new char [strlen(fname)+5];
  sprintf( f_name, "%s.grd", fname );
  fp = fopen( f_name, "wb" );
  delete [] f_name;

  i2buf = nx; fwrite( &i2buf, sizeof(int), 1, fp );
  i2buf = ny; fwrite( &i2buf, sizeof(int), 1, fp );
  fwrite( &xmin, sizeof(double), 1, fp );
  fwrite( &xmax, sizeof(double), 1, fp );
  fwrite( &ymin, sizeof(double), 1, fp );
  fwrite( &ymax, sizeof(double), 1, fp );
  getExtrema( vmin, vmax );
  fwrite( &vmin, sizeof(double), 1, fp );
  fwrite( &vmax, sizeof(double), 1, fp );

  for( j=0; j<ny; j++ ) {
    for( i=0; i<nx; i++ ) {
      r4buf = val[idx(i,j)];
      fwrite( &r4buf, sizeof(double), 1, fp );
    }
  }

  fclose( fp );

  return 0;
}


//=========================================================================
// ESRI (ArcGIS) text (*.asc)
int cOgrd::read_ESRI( const char *grdfile )
{
  FILE *fp;
  char buf[32];
  int ierr,noval;
  long pos;
  double cellsize;
  const char* errmsg = "Not a valid ESRI file";
  #define RET_ERR { fclose(fp); return Err.post(errmsg); }


  if( (fp = fopen( grdfile, "rt" )) == NULL ) return Err.post(Err.msgOpenFile(grdfile));
  ierr = fscanf( fp, "%s %d", buf, &nx ); if( ierr!=2 || stricmp(buf,"ncols") ) RET_ERR
  ierr = fscanf( fp, "%s %d", buf, &ny ); if( ierr!=2 || stricmp(buf,"nrows") ) RET_ERR
  ierr = fscanf( fp, "%s %lf", buf, &xmin ); if( ierr!=2 || stricmp(buf,"xllcorner") ) RET_ERR
  ierr = fscanf( fp, "%s %lf", buf, &ymin ); if( ierr!=2 || stricmp(buf,"yllcorner") ) RET_ERR
  ierr = fscanf( fp, "%s", buf ); if( ierr!=1 ) RET_ERR
  if( !stricmp(buf,"cellsize") ) {
    ierr = fscanf( fp, " %lf", &cellsize ); if( ierr!=1 ) RET_ERR
    dx = dy = cellsize;
  }
  else if( !stricmp(buf,"dx") ) {
    ierr = fscanf( fp, " %lf %s %lf", &dx, buf, &dy ); if( ierr!=3 || stricmp(buf,"dy") ) RET_ERR
  }

  xmax = xmin + (nx-1)*dx;
  ymax = ymin + (ny-1)*dy;
  nnod = nx*ny;

  pos = ftell(fp);
  ierr = fscanf( fp, " %s", buf );
  if( !stricmp(buf,"nodata_value") )
    ierr = fscanf( fp, "%d", &noval );
  else {
    noval = 0;
    fseek( fp, pos, SEEK_SET );
  }

  if( val ) delete [] val;
  val = new double[nnod];
  for( int l=0; l<nnod; l++ ) val[l]=nan("");

  for( int j=ny-1; j>=0; j-- ) {
    for( int i=0; i<nx; i++ ) {
      ierr = fscanf( fp, " %s", buf );
      if(ierr != 1) {
        RET_ERR
      }
      if( sscanf( buf, " %lf", &val[idx(i,j)] ) != 1 ) val[idx(i,j)] = nan("");
      if( noval && fabs(val[idx(i,j)]-noval) < 1.e-6 ) val[idx(i,j)] = nan("");
    }
  }

  fclose( fp );

  return 0;
}

int cOgrd::write_ESRI( const char *fname )
{
  FILE *fp;
  const int noval = -9999;


  char *f_name = new char [strlen(fname)+5];
  sprintf( f_name, "%s.asc", fname );
  fp = fopen( f_name, "wt" );
  delete [] f_name;

  fprintf( fp, "ncols %d\n", nx );
  fprintf( fp, "nrows %d\n", ny );
  fprintf( fp, "xllcorner %f\n", xmin );
  fprintf( fp, "yllcorner %f\n", ymin );
  fprintf( fp, "cellsize %f\n", dx );
  fprintf( fp, "nodata_value %d\n", noval );

  for( int j=ny-1; j>=0; j-- ) {
    for( int i=0; i<nx; i++ ) {
      if( isnan(val[idx(i,j)]) )
        fprintf( fp, " %d", noval );
      else
        fprintf( fp, " %g", val[idx(i,j)] );
    }
    fprintf( fp, "\n" );
  }

  fclose( fp );

  return 0;
}


//=========================================================================
// XYZ text file
int cOgrd::read_XYZ( const char *fname )
{
  #define MAXRECLEN 254
  FILE *fp;
  char record[254];
  int i,j,line;
  int ordering,ydirection;
  int nxny;
  double x0,x,y0,y,z;


  // Open plain XYZ-file
  if( (fp = fopen( fname, "rt" )) == NULL ) return Err.post(Err.msgOpenFile(fname));

  // Check xyz-file format, define number of nodes and min-max
  rewind( fp );
  for( line=0,nxny=0,xmin=ymin=RealMax,xmax=ymax=-RealMax; utlReadNextDataRecord( fp, record, line ) != EOF; ) {
    if( sscanf( record, "%lf %lf %lf", &x, &y, &z ) != 3 ) { fclose(fp); return Err.post(Err.msgReadFile( fname, line, "expected X Y Z" )); }
    nxny++;
    if( x < xmin ) xmin = x;
    if( x > xmax ) xmax = x;
    if( y < ymin ) ymin = y;
    if( y > ymax ) ymax = y;
  }

  // Read first two lines and define if file is row- or column-wise
  rewind( fp );
  line = 0;
  utlReadNextDataRecord( fp, record, line );
  sscanf( record, "%lf %lf", &x0, &y0 );
  utlReadNextDataRecord( fp, record, line );
  sscanf( record, "%lf %lf", &x, &y );
  if( x0==x && y0!=y )
    ordering = COLWISE;
  else if( x0!=x && y0==y )
    ordering = ROWWISE;
  else
    { fclose(fp); return Err.post(Err.msgReadFile( fname, 0, "Cannot recognise data ordering" )); }

  // Define nx and ny
  rewind( fp );
  utlReadNextDataRecord( fp, record );
  sscanf( record, "%lf %lf", &x0, &y0 );
  if( ordering == ROWWISE ) {
    nx = 1;
    while( utlReadNextDataRecord( fp, record ) != EOF ) {
      sscanf( record, "%lf %lf", &x, &y );
      if( y != y0 ) break;
      nx++;
    }
    ny = nxny / nx;
    if( y > y0 )
      ydirection = BOT2TOP;
    else
      ydirection = TOP2BOT;
  }
  else { //if( ordering == COLWISE ) {
    ny = 1;
    while( utlReadNextDataRecord( fp, record ) != EOF ) {
      sscanf( record, "%lf %lf", &x, &y );
      if( x != x0 ) break;
      if( ny == 1 ) {
        if( y > y0 )
          ydirection = BOT2TOP;
        else
          ydirection = TOP2BOT;
      }
      ny++;
    }
    nx = nxny / ny;
  }

  if( nx*ny != nxny )
    { fclose(fp); return Err.post( Err.msgReadFile( fname, 0, "nx*ny != nxny" ) ); }

  // Other grid parameters
  dx = (xmax-xmin)/(nx-1);
  dy = (ymax-ymin)/(ny-1);

  nnod = nx*ny;

  // Allocate memory for z-values
  if( val ) delete [] val;
  val = new double[nnod];
  for( int l=0; l<nnod; l++ ) val[l]=nan("");

  // Read z-values
  rewind( fp );
  if( ordering == ROWWISE ) {
    if( ydirection == BOT2TOP ) {
      for( j=0; j<ny; j++ ) {
        for( i=0; i<nx; i++ ) {
          utlReadNextDataRecord( fp, record );
          if( sscanf( record, "%*s %*s %lf", &val[idx(i,j)] ) != 1 ) val[idx(i,j)] = nan("");
        }
      }
    }
    else { // ydirection == TOP2BOT
      for( j=ny-1; j>=0; j-- ) {
        for( i=0; i<nx; i++ ) {
          utlReadNextDataRecord( fp, record );
          if( sscanf( record, "%*s %*s %lf", &val[idx(i,j)] ) != 1 ) val[idx(i,j)] = nan("");
        }
      }
    }
  }
  else { //if( ordering == COLWISE ) {
    if( ydirection == BOT2TOP ) {
      for( i=0; i<nx; i++ ) {
        for( j=0; j<ny; j++ ) {
          utlReadNextDataRecord( fp, record );
          if( sscanf( record, "%*s %*s %lf", &val[idx(i,j)] ) != 1 ) val[idx(i,j)] = nan("");
        }
      }
    }
    else { // ydirection == TOP2BOT
      for( i=0; i<nx; i++ ) {
        for( j=ny-1; j>=0; j-- ) {
          utlReadNextDataRecord( fp, record );
          if( sscanf( record, "%*s %*s %lf", &val[idx(i,j)] ) != 1 ) val[idx(i,j)] = nan("");
        }
      }
    }
  }

  fclose( fp );

  return 0;
}


int cOgrd::write_XYZ( const char *fname )
{
  FILE *fp;
  int i,j;


  char *f_name = new char [strlen(fname)+5];
  sprintf( f_name, "%s.xyz", fname );
  fp = fopen( f_name, "wt" );
  delete [] f_name;


  for( j=0; j<ny; j++ ) {
    for( i=0; i<nx; i++ ) {
      if( isnan(val[idx(i,j)]) )
        fprintf( fp, " %g %g NaN\n", getX(i,j), getY(i,j) );
      else
        fprintf( fp, " %g %g %g\n", getX(i,j), getY(i,j), val[idx(i,j)] );
    }
  }

  fclose( fp );

  return 0;
}


//=========================================================================
// Dumped GEBCO_08 or GEBCO_2014 NetCDF file - CDL text file
// resulted by "ncdump foo.nc > foo.cdl" command
int cOgrd::read_GEBCO( const char *fname )
{
  FILE *fp;
  char buf[1024];
  int ierr;
  int flag_ver; enum {vG08=1, vG14};
  const char* errmsg = "Not a valid GEBCO text dump! Convert original binary NetCDF file using 'ncdump file.nc > file.cdl'";
  #define RET_ERR { fclose(fp); return Err.post(errmsg); }


  // First find out which GEBCO version
  if( utlFileFindRecord( fname, "GEBCO_2014 Grid", 0, buf ) )
    flag_ver = vG14;
  else if( utlFileFindRecord( fname, "GEBCO One Minute Grid", 0, buf ) )
    flag_ver = vG08;
  else
    return Err.post(errmsg);


  fp = fopen( fname, "rt" );

  if( flag_ver == vG08 ) {

    ierr = utlFileParceToString( fp, "x_range =" ); if( ierr ) RET_ERR
    ierr = fscanf( fp, "%lf, %lf", &xmin, &xmax ); if( ierr!=2 ) RET_ERR
    ierr = utlFileParceToString( fp, "y_range =" ); if( ierr ) RET_ERR
    ierr = fscanf( fp, "%lf, %lf", &ymin, &ymax ); if( ierr!=2 ) RET_ERR
    ierr = utlFileParceToString( fp, "dimension =" ); if( ierr ) RET_ERR
    ierr = fscanf( fp, "%d, %d", &nx, &ny ); if( ierr!=2 ) RET_ERR

    nnod = nx*ny;
    dx = (xmax-xmin)/(nx-1);
    dy = (ymax-ymin)/(ny-1);

    if( val ) delete [] val;
    val = new double[nnod];
    for( int l=0; l<nnod; l++ ) val[l]=nan("");

    ierr = utlFileParceToString( fp, "z =" ); if( ierr ) RET_ERR

    for( int j=ny-1; j>=0; j-- ) {
      for( int i=0; i<nx; i++ ) {
        ierr = fscanf( fp, " %s", buf ); if(ierr != 1) RET_ERR
        if( buf[strlen(buf)-1] == ',' ) buf[strlen(buf)-1] = '\0';
        if( sscanf( buf, " %lf", &val[idx(i,j)] ) != 1 ) val[idx(i,j)] = nan("");
      }
    }
  } // vG08

  else if( flag_ver == vG14 ) {

    ierr = utlFileParceToString( fp, "lat =" ); if( ierr ) RET_ERR
    ierr = fscanf( fp, "%d", &ny ); if( ierr!=1 ) RET_ERR
    ierr = utlFileParceToString( fp, "lon =" ); if( ierr ) RET_ERR
    ierr = fscanf( fp, "%d", &nx ); if( ierr!=1 ) RET_ERR

    nnod = nx*ny;

    if( val ) delete [] val;
    val = new double[nnod];
    for( int l=0; l<nnod; l++ ) val[l]=nan("");

    ierr = utlFileParceToString( fp, "elevation =" ); if( ierr ) RET_ERR

    //for( int j=ny-1; j>=0; j-- ) {
    for( int j=0; j<ny; j++ ) {
      for( int i=0; i<nx; i++ ) {
        ierr = fscanf( fp, " %s", buf ); if(ierr != 1) RET_ERR
        if( buf[strlen(buf)-1] == ',' ) buf[strlen(buf)-1] = '\0';
        if( sscanf( buf, " %lf", &val[idx(i,j)] ) != 1 ) val[idx(i,j)] = nan("");
      }
    }

    ierr = utlFileParceToString( fp, "lat =" ); if( ierr ) RET_ERR
    for( int j=0; j<ny; j++ ) {
      ierr = fscanf( fp, " %s", buf ); if(ierr != 1) RET_ERR
      if( j == 0) {
        if( buf[strlen(buf)-1] == ',' ) buf[strlen(buf)-1] = '\0';
        if( sscanf( buf, " %lf", &ymin ) != 1 ) RET_ERR
      }
      else if( j == ny-1 ) {
        if( buf[strlen(buf)-1] == ',' ) buf[strlen(buf)-1] = '\0';
        if( sscanf( buf, " %lf", &ymax ) != 1 ) RET_ERR
      }
    }
    dy = (ymax-ymin)/(ny-1);
    ymin += dy/2;
    ymax += dy/2;

    ierr = utlFileParceToString( fp, "lon =" ); if( ierr ) RET_ERR
    for( int i=0; i<nx; i++ ) {
      ierr = fscanf( fp, " %s", buf ); if(ierr != 1) RET_ERR
      if( i == 0) {
        if( buf[strlen(buf)-1] == ',' ) buf[strlen(buf)-1] = '\0';
        if( sscanf( buf, " %lf", &xmin ) != 1 ) RET_ERR
      }
      else if( i == nx-1 ) {
        if( buf[strlen(buf)-1] == ',' ) buf[strlen(buf)-1] = '\0';
        if( sscanf( buf, " %lf", &xmax ) != 1 ) RET_ERR
      }
    }
    dx = (xmax-xmin)/(nx-1);
    xmin -= dx/2;
    xmax -= dx/2;

  } // vG14

  else
    RET_ERR

  fclose( fp );

  return 0;
}
