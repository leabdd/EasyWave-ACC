#!/bin/bash

EWPATH=../bin

SSHFILE=eWave.ewh.grd
FONT=$EWPATH/FreeMonoBold.ttf

LEGEND=scale+range

# Check command line parameters
if [ $# -eq 0 ]; then
  VMIN=0.1
  VMAX=10.
elif [ $# -eq 2 ]; then
  VMIN=$1
  VMAX=$2
else
  echo ""
  echo "Usage: sshmax2png.sh [scaleMin scaleMax]"
  echo "   where optional scale is given in meters, default scale- from 0.1 to 10 m"
  echo "   avoid using 0 as ScaleMin because of logarithmic scale!"
  exit 1
fi

# Check number of grd-files in current directory
# We assume presence of a single grd -- bathymetry
ngrids=0
for f in *.btm
do
  let ngrids+=1
done
if [ $ngrids -gt 1 ]; then
  echo "More than one grid. Do not know which one to use!"
  exit 2
fi

# Execute converter
$EWPATH/ew2png -grdB $f -palB $EWPATH/topo4sshmaxBW.cpt -transparency 0.001 -grdW $SSHFILE -palW $EWPATH/sshmax.rel.cpt -log -minmax $VMIN $VMAX -legend $LEGEND -font $FONT
