#!/bin/bash
# Stage 03 窗口监控:每体系 完成/运行/排队 窗口数 + 累计采样 + GPU 空闲。
_find_project_root() {
  local dir="$1"
  while [ "$dir" != "/" ]; do
    if [ -f "$dir/.procar3-root" ]; then
      echo "$dir"
      return 0
    fi
    dir="$(dirname "$dir")"
  done
  echo "ERROR: could not locate proCAR3_v1 project root" >&2
  return 1
}
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(_find_project_root "$SCRIPT_DIR")"
SCRATCH="$PROJECT_ROOT/02-umbrella_sampling"
echo "======== [$(date '+%F %T')] 伞形采样窗口监控 ========"
for T in T1 T2 T3 T4; do
  wd="$SCRATCH/03_umbrella_windows/$T"
  [ -f "$wd/windows.dat" ] || { echo "  $T: 未 setup"; continue; }
  NW=$(wc -l < "$wd/windows.dat")
  done=0; ns=0
  for w in "$wd"/win*/; do
    [ -f "$w/umbrella.gro" ] && done=$((done+1))
    if [ -f "$w/umbrella.log" ]; then
      st=$(awk '/Step +Time/{getline;s=$1} END{print s+0}' "$w/umbrella.log" 2>/dev/null)
      ns=$(awk "BEGIN{print $ns + ${st:-0}*0.002/1000}")
    fi
  done
  run=$(squeue -u zhang.boy -h -r -n "win_$T" -t R 2>/dev/null | wc -l)
  pd=$(squeue -u zhang.boy -h -r -n "win_$T" -t PD 2>/dev/null | wc -l)
  printf "  %s: 完成 %2d/%2d | 运行 %2d | 排队 %2d | 累计采样 %.0f/%d ns\n" \
      "$T" "$done" "$NW" "$run" "$pd" "$ns" "$((NW*30))"
done
echo "  --- gpuq GPU 空闲 ---"
sinfo -p gpuq -N -h -O "Gres:26,GresUsed:26" 2>/dev/null | awk '
{split($1,a,":");split($2,b,":");c=a[3];gsub(/[^0-9].*/,"",c);u=b[3];gsub(/[^0-9].*/,"",u);t[a[2]]+=c;used[a[2]]+=u}
END{for(k in t)printf "  %-5s 空闲 %d/%d\n",k,t[k]-used[k],t[k]}'
echo "  --- 我的 A30/P100 占用(bonus上限 a30=28 p100=20)---"
squeue -u zhang.boy -h -r -o "%t %b" 2>/dev/null | awk '$1=="R"{split($2,x,":");g[x[2]]++} END{printf "  A30=%d P100=%d\n",g["A30"]+0,g["P100"]+0}'
