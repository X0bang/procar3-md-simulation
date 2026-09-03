#!/bin/bash
# 伞形采样实时监控:平衡进度 + GPU 空闲 + 抢占/排队检测。
# 用法: bash monitor.sh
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
SCRATCH_US="$PROJECT_ROOT/02-umbrella_sampling"
SYSTEMS="T1 T2 T3 T4"
RELAX_STEPS=15000000     # 30 ns @ 2fs

echo "======== [$(date '+%F %T')] 伞形采样监控 ========"

# 1) 队列状态
echo "--- SLURM us_equil ---"
squeue -u zhang.boy -h -n us_equil -o "  %.16i q=%.6q %.5T %.10M %.14R %b" 2>/dev/null \
  || echo "  (无 us_equil 任务)"

# 2) 每体系平衡进度(min -> eq1..6 -> relax%)
echo "--- 平衡进度 ---"
for T in $SYSTEMS; do
  d=$SCRATCH_US/01_equilibration/$T
  stage="未开始"
  [ -f "$d/step6.0_minimization.gro" ] && stage="min done"
  for s in 1 2 3 4 5 6; do [ -f "$d/step6.${s}_equilibration.gro" ] && stage="eq${s} done"; done
  if [ -f "$d/step7_relax.gro" ]; then
    stage="✅ relax 完成 (平衡结束)"
  elif [ -f "$d/step7_relax.log" ]; then
    st=$(awk '/Step +Time/{getline; s=$1} END{print s+0}' "$d/step7_relax.log" 2>/dev/null)
    pct=$(awk "BEGIN{printf \"%.0f\", 100*${st:-0}/$RELAX_STEPS}")
    ns=$(awk "BEGIN{printf \"%.1f\", ${st:-0}*0.002/1000}")
    stage="relax ${pct}% (${ns}/30 ns)"
  fi
  printf "  %-3s %s\n" "$T" "$stage"
done

# 3) GPU 空闲(可靠法:sinfo Gres vs GresUsed)
echo "--- gpuq GPU 空闲 ---"
sinfo -p gpuq -N -h -O "Gres:26,GresUsed:26" 2>/dev/null | awk '
{
  split($1,a,":"); split($2,b,":"); t=a[2];
  c=a[3]; gsub(/[^0-9].*/,"",c); u=b[3]; gsub(/[^0-9].*/,"",u);
  tot[t]+=c; used[t]+=u;
}
END{ for(k in tot) printf "  %-5s 空闲 %d / 共 %d\n", k, tot[k]-used[k], tot[k]; }'

# 4) 我占用的 GPU(区分 bonus / 非bonus)
echo "--- 我的 GPU 占用 ---"
squeue -u zhang.boy -h -o "%q %t %b" 2>/dev/null | awk '
{ q=$1; g=$3; sub(/.*:/,"",g); if(g=="")g=1; if($2=="R"){tot[q]+=g} }
END{ n=tot["normal"]+0; printf "  非bonus(normal)运行 %d/8;  bonus 运行 %d\n", n, tot["bonus"]+0; }'
echo "==============================================="
