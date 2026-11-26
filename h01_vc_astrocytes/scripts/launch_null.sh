#!/bin/bash
cd /tmp/claude-0/-home-user-laravel/b27e7329-1d04-5587-b49d-00c5a0208523/scratchpad/h01 || exit 1
nohup python3 -u pass2_null.py 0 2 >> n0.log 2>&1 &
nohup python3 -u pass2_null.py 1 2 >> n1.log 2>&1 &
sleep 3; pgrep -af "pass2_null.py" | grep -v bash | sed 's/ -u / /'
