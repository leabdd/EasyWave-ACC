#ifndef OKADAFAULT_H
#define OKADAFAULT_H

#define FLT_ERR_DATA      1
#define FLT_ERR_ZTOP      3
#define FLT_ERR_INTERNAL  4
#define FLT_ERR_STRIKE    6

#define DEFAULT_RIGIDITY 3.5e+10

extern cOptions OptSclaws;
extern cOptions OptRefpos;

class cOkadaFault
{
public:

  int refpos;                 // 0- one of POS_XX (see above definitions)
  int sclaw;
  double mw;
  double slip;
  double lon,lat,depth;
  double strike;
  double dip;
  double rake;
  double length,width,wp;
  double mu;

  cOkadaFault();
  ~cOkadaFault();
  void reset();
  int read( char *faultparam );
  int check();
  int scale();
  double getMw();
  double getM0();
  double getZtop();
  int calculate( double lon, double lat, double& uz, double& ulon, double &ulat );
  int calculate( double lon, double lat, double& uz );
  int getSurfaceTrack( double *cord );
  int getDeformArea( double threshUz, double& lonmin, double& lonmax, double& latmin, double& latmax );

private:

  int checked;
  double sind;
  double cosd;
  double sins;
  double coss;
  double tand;
  double coslat;
  double zbot;
  double dslip;
  double sslip;

  double mw2m0();
  int global2local( double glon, double glat, double& lx, double& ly );
  int local2global( double lx, double ly, double& glon, double& glat );

};

int okada( double L,double W,double D,double sinD,double cosD,double U1,double U2,double x,double y,int flag_xy, double& Ux,double& Uy,double& Uz );

#endif // OKADAFAULT_H
