#!/bin/bash
# Render the three H01 animations one after another (they share 4 cores).
cd /tmp/claude-0/-home-user-laravel/b27e7329-1d04-5587-b49d-00c5a0208523/scratchpad/h01/movie || exit 1
set -u
render () {   # mode  seconds  outfile
  local mode=$1 secs=$2 out=$3
  echo "=== $mode ($secs s)" >> render3.log
  nice -n 12 node frames.js "$mode" "frames_$mode" 20 "$secs" >> render3.log 2>&1
  nice -n 12 ffmpeg -y -framerate 20 -i "frames_$mode/f%05d.png" -c:v libx264 \
    -pix_fmt yuv420p -crf 26 -preset medium -movflags +faststart "$out" \
    >> render3.log 2>&1
  echo "DONE $out" >> render3.log
}
render compare   42 h01_1_comparison.mp4
render hero      42 h01_2_vc_closeup.mp4
render turntable 24 h01_3_turntable.mp4
echo ALLDONE >> render3.log
