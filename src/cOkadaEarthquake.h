#ifndef OKADAEARTHQUAKE_H
#define OKADAEARTHQUAKE_H

#include "cOgrd.h"
//#include "cGeo.h"
#include "cOkadaFault.h"


class cOkadaEarthquake
{
protected:

  int finalized;

public:

  int nfault;            // total nuber of Okada faults
  double m0;             // total earthquake moment
  cOkadaFault *fault;    // array of composing faults

  cOkadaEarthquake();
  ~cOkadaEarthquake();
  int read( char *fname );
  int finalizeInput();
  double getM0();
  double getMw();
  int getDeformArea( double threshUz, double& lonmin, double& lonmax, double& latmin, double& latmax );
  int setupGrid( double threshUz, double resolution, cOgrd& u );
  int setupGrid( double lonmin, double lonmax, double latmin, double latmax, double resolution, cOgrd& u );
  int calculate( double lon, double lat, double& uz );
  int calculate( double lon, double lat, double& uz, double& ulon, double &ulat );
//  int calculate( cGeoArray& arr, int posZ, int posLon, int posLat );
  int calculate( cOgrd& uZ );
  int calculate( cOgrd& uZ, cOgrd& uLon, cOgrd& uLat );
  char *sprint();

};

#endif // OKADAEARTHQUAKE_H
