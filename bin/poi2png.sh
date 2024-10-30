#!/bin/bash

EWPATH=../bin
POIFILE=eWave.poi.summary
ALL=0
SIZE=3

while [[ $# -ge 1 ]]
do
key="$1"

case $key in
    -size) SIZE="$2" ; shift ;;
    -all) ALL=1 ;;
    *) 
    echo ""
    echo "Usage: poi2png.sh [-size s] [-all]"
    exit 1
    ;;
esac
shift
done

#echo " ALL: " $ALL "  SIZE: " $SIZE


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
if [ $ALL == 1 ]; then
  $EWPATH/poi2png -grd $f -palGrd $EWPATH/topo4sshmaxBW.cpt -poi $POIFILE -palPoi $EWPATH/ewh.cpt -col 5 -size $SIZE -all
else
  $EWPATH/poi2png -grd $f -palGrd $EWPATH/topo4sshmaxBW.cpt -poi $POIFILE -palPoi $EWPATH/ewh.cpt -col 5 -size $SIZE 
fi
