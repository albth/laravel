#!/bin/bash
cd /tmp/claude-0/-home-user-laravel/b27e7329-1d04-5587-b49d-00c5a0208523/scratchpad/h01/movie || exit 1
nice -n 15 node frames.js frames 20 42 > render.log 2>&1
nice -n 15 ffmpeg -y -framerate 20 -i frames/f%05d.png -c:v libx264 -pix_fmt yuv420p \
  -crf 20 -vf "scale=1920:1080" -movflags +faststart h01_vc_vs_typical.mp4 >> render.log 2>&1
echo ENCODED >> render.log
