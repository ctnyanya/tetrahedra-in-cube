# 用法 round3.sh 轮次 : 两段 GPU 搜索 + CPU 去块再压紧; GPU 搜完即停压紧, 然后自动做证书和双验证
cd "$(dirname "$0")/.."; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; R=$1
bash tet/memguard.sh $$ > tet/logs/r${R}_mem.log 2>&1 &
.venv/bin/python tet/snap.py save $R
nice .venv/bin/python tet/sweep.py $R ${2:-13} ${3:-34} > tet/logs/r${R}_a.log 2>&1 & A=$!
nice .venv/bin/python tet/sweep.py $R ${4:-35} ${5:-50} > tet/logs/r${R}_b.log 2>&1 & B=$!
stale(){ [ -f "$1" ] && [ $(( $(date +%s) - $(stat -c %Y "$1") )) -gt 1500 ]; }   # 25 分钟没有新任务完成 = 卡死
busy(){ for s in ${2:-13} ${4:-35}; do stale tet/tmp_r${R}_$s.alive && { echo "卡死: 起点 n=$s 的一段 25 分钟无进展, 中止本轮"; kill $A $B; pkill -f "tet/sweep.py $R "; [ -n "$X" ] && kill -TERM -- -$X; exit 1; }; done;  kill -0 $A 2>/dev/null || kill -0 $B 2>/dev/null; }
k=0; while busy "$@"; do k=$((k+1))
  setsid nice -n 15 .venv/bin/python tet/relax.py $(seq -s, 49 -1 13) 20 $((R*100+k)) 6 > tet/logs/r${R}_relax_$k.log 2>&1 & X=$!
  while kill -0 $X 2>/dev/null; do busy "$@" || { kill -TERM -- -$X; break; }; sleep 5; done
  wait $X 2>/dev/null
done
wait $A; EA=$?; wait $B; EB=$?
tail -n 1 tet/logs/r${R}_a.log tet/logs/r${R}_b.log; echo "退出码 a=$EA b=$EB"; grep -l Traceback tet/logs/r${R}_*.log
.venv/bin/python tet/finalize.py > tet/logs/r${R}_final.log 2>&1; echo "finalize 退出码 $?"; tail -n 60 tet/logs/r${R}_final.log
.venv/bin/python tet/snap.py cmp $R
exit 0
