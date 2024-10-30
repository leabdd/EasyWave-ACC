#!/bin/bash

#SBATCH --output=results/out.%j
#SBATCH --error=results/err.%j
#SBATCH --exclusive
#SBATCH --time=00:10:00    # walltime

# IMPORTANT: set path to binaries
EWPATH=../bin

FONT=$EWPATH/FreeMonoBold.ttf

# Check command line parameters
if [ $# -eq 1 ]; then
  SSHFILE=eWave.$1.ssh.grd
  VMAX=0.5
elif [ $# -eq 2 ]; then
  SSHFILE=eWave.$1.ssh.grd
  VMAX=$2
else
  echo ""
  echo "Usage: ssh2png <timelabel|all> [scaleMax]"
  echo "   where optional scale is given in meters, default scale- from -0.5 to 0.5 m"
  echo "e.g., ssh2png 00h30 10"
  echo "   to present data from eWave.00h30.ssh.grd using 10 meter scale"
  echo "      ssh2png.cmd all"
  echo "   use 'all' to create a movie over all available time frames"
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
if [ "$1" == "all" ]; then
  echo "Batch processing to animated GIF"
  echo "Enter frame scale [%]: "
  read fscale
  echo "Enter frame rate [fps]: "
  read fps
  nmb=0
  for s in eWave.?????.ssh.grd
  do
    let nmb+=1
    OUTFILE=ssh$(printf "%.3d" "$nmb")
    echo "$s -> $OUTFILE.png"
    $EWPATH/ew2png -grdB $f -palB $EWPATH/topo.cpt -transparency 0.01 -grdW $s -palW $EWPATH/ssh.rel.cpt -log -minmax -$VMAX $VMAX -legend scale+time -font $FONT -output $OUTFILE
  done
  OUTFILE=ssh.gif
  if [ -f $OUTFILE ]
  then
    rm $OUTFILE
  fi
  echo "Merging frames into animated GIF: $OUTFILE"
  convert -resize $fscale% -delay $((100/$fps)) -loop 1 ssh*.png $OUTFILE
  echo "Removing frames"
  rm ssh*.png
else
  $EWPATH/ew2png -grdB $f -palB $EWPATH/topo.cpt -transparency 0.01 -grdW $SSHFILE -palW $EWPATH/ssh.rel.cpt -log -minmax -$VMAX $VMAX -legend range+scale+time -font $FONT
#  $EWPATH/ew2png -grdB $f -palB $EWPATH/topo.cpt -transparency 0.01 -grdW $SSHFILE -palW $EWPATH/ssh.rel.cpt -log -minmax -$VMAX $VMAX -font $FONT
fi

