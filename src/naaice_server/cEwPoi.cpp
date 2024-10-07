#include <stdio.h>
//#include <stdlib.h>
#include "utilits.h"
#include "easywave.h"
#include "cEwPoi.h"

#define validPos(n) (idxW[(n)] != BADIDX)

// Constructor
cEwPoi::cEwPoi()
{
  nPos = 0;
  nt = 0;
  btm = NULL;
  id = NULL;
  idxW = idxC = NULL;
  lon0 = lat0 = tvect = NULL;
  ssh = NULL;
}


// Destructor
cEwPoi::~cEwPoi()
{
  // btm should not be deleted here since it is only a reference to an elsewhere declared object
  if( idxW ) delete [] idxW;
  if( idxC ) delete [] idxC;
  if( lon0 ) delete [] lon0;
  if( lat0 ) delete [] lat0;
  if( tvect ) delete [] tvect;
  for( int n=0; n<nPos; n++ ) {
    delete [] id[n];
    delete [] ssh[n];
  }
  if( id ) delete [] id;
  if( ssh ) delete [] ssh;

}


// Load POIs and find corresponding nodes on bathymetry
int cEwPoi::load( const char *fname, cOgrd& btm0, int nTime )
{

  // Link to bathymetry
  btm = &btm0;

  // Get number of positions
  nPos = utlGetNumberOfRecords( fname );

  // Allocate arrays; all by not 'ts' -- use special routine to allocate mareograms
  idxW = new int [nPos+1];
  idxC = new int [nPos+1];
  id = new char * [nPos]; for( int n=0; n<nPos; n++ ) { id[n] = new char [POIIDLEN]; memset( id[n], 0, POIIDLEN ); }
  lon0 = new double [nPos];
  lat0 = new double [nPos];
  tvect = new double [nTime];
  ssh = new double * [nPos]; for( int n=0; n<nPos; n++ ) { ssh[n] = new double [nTime]; memset( ssh[n], 0, nTime*sizeof(double) ); }


  // read POIs from file
  FILE *fp = fopen(fname,"rt"); if(!fp) return Err.post(Err.msgOpenFile(fname));
  int line(0),nAcc(0);
  char record[256];
  for( int n=0; n<nPos; n++ ) {

    if( utlReadNextRecord( fp, record, line ) == EOF ) return Err.post(Err.msgReadFile(fname,line,"3 parameters"));
    if( sscanf( record, "%s %lf %lf", id[n], &lon0[n], &lat0[n] ) != 3 ) return Err.post(Err.msgReadFile(fname,line,"3 parameters"));

    int idxbtm;

    // Take the closest water node
    idxbtm = btm->getNearestIdx( lon0[n], lat0[n], (double)0.1, (double)20000. );

    if( idxbtm < 0 || ( Par.poiSearchDist > 0 && utlSphereDistance(lon0[n],lat0[n], btm->getX(idxbtm),btm->getY(idxbtm)) > Par.poiSearchDist ) ) {
      Log.print( "! Unable to find proper offshore position: %s", id[n] );
      idxW[n] = BADIDX;
      continue;
    }

    nAcc++;
    idxW[n] = idxbtm;
  }
  idxW[nPos] = -1;  // this is importnat flag to signalize the end of the list for kernek query functions

  Log.print( "%d POIs of %d loaded successfully; %d POIs rejected", nAcc, nPos, (nPos-nAcc) );

  if( Par.poiReport ) report();

  return 0;
}


//============================================================================================
// Report about POIs loading and setting
void cEwPoi::report()
{
  if( !nPos ) return;

  // report rejected POIs
  FILE *fp = fopen( "poi_rejected.lst", "wt" );
  for( int n=0; n < nPos; n++ )
    if( !validPos(n) ) fprintf( fp, "%s\n", id[n] );
  fclose(fp);

  // report accepted POIs
  fp = fopen( "poi_report.lst", "wt" );
  fprintf( fp, "ID lon lat lonW latW depW distW\n" );

  for( int n=0; n < nPos; n++ ) {
    if( !validPos(n) ) continue;
    fprintf( fp, "%s %8.4f %8.4f", id[n], lon0[n], lat0[n] );
    fprintf( fp, "  %8.4f %8.4f %7.1f", btm->getX(idxW[n]),btm->getY(idxW[n]),btm->val[idxW[n]] );
    fprintf( fp, " %7.3f", 0.001*utlSphereDistance( lon0[n],lat0[n], btm->getX(idxW[n]), btm->getY(idxW[n]) ) );
    fprintf( fp, "\n" );
  }
  fclose(fp);

  return;
}


//==================================================
void cEwPoi::append( double now_time, double *now_ssh )
{
  if( !nPos ) return;

  tvect[nt] = now_time;

  for( int n=0; n<nPos; n++ )
    ssh[n][nt] = now_ssh[n];

  nt++;

  return;
}


//==================================================
void cEwPoi::dump()
{
  if( !nPos ) return;

  char buf[64];
  FILE *fp;

  sprintf( buf, "%s.poi.ssh", Par.modelName );
  fp = fopen( buf, "wt" );

  fprintf( fp, "Minute" );
  for( int n=0; n<nPos; n++ )
    if (validPos(n)) fprintf( fp, "   %s", id[n] );
  fprintf( fp, "\n" );

  for( int k=0; k<nt; k++ ) {

    fprintf( fp, "%6.2f", tvect[k]/60. );

    for( int n=0; n<nPos; n++ ) {
      if (validPos(n)) fprintf( fp, " %7.3f", ssh[n][k] );
    }
    fprintf( fp, "\n" );
  }

  fclose( fp );

  return;
}
