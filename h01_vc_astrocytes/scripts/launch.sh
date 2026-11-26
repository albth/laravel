#!/bin/bash
# Launch the H01 jobs from the right directory, detached.
cd /tmp/claude-0/-home-user-laravel/b27e7329-1d04-5587-b49d-00c5a0208523/scratchpad/h01 || exit 1
nohup python3 -u pass2_null.py 0 2 >> n0.log 2>&1 &
nohup python3 -u pass2_null.py 1 2 >> n1.log 2>&1 &
nohup python3 -u pass1b.py 0 1 >> w3.log 2>&1 &
sleep 3
pgrep -af "pass2_null.py|pass1b.py" | grep -v bash | sed 's/ -u / /'
