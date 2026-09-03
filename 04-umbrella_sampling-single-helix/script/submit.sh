#!/bin/bash
# 按卡型优先级提交:A100 > A30 > P100
#
# ⚠️ 顺序的依据是**实测吞吐**,不是直觉。同命令行、同 4 CPU、同带 pull 的窗口作业实测:
#     A100-PCIE-40GB   均值 162.5 ns/day  (155.6-168.1,很稳)
#     A30              均值  85.2 ns/day  (50.6-103.6,双峰、极不稳)
#     Tesla P100-12GB  均值  52.1 ns/day
#   而 GRES/gpu=2.0 **不分卡型** —— 慢卡纯亏:跑得越久,CPU 和内存的账单按时长等比例膨胀,
#   而 GPU 那 2.0 一分不省。A100 比 A30 快 1.6-3.1 倍,单价完全一样。
#   约束:gpgpu QOS 限每用户 1 张 A100,bonus 限 6 张(全集群仅 6 张)。所以策略是
#   "A100 先占满 -> 转 A30 -> 尽量避开 P100"。
#
# 用法:
#   ./submit.sh script/01_run_equil.slurm                    # 自动选卡
#   ./submit.sh script/02_run_smd.slurm --array=1-2           # 透传任意 sbatch 参数
#   NEED=4 ./submit.sh ...                                    # 手动指定需要几张卡
#   FORCE=A30 ./submit.sh ...                                 # 强制卡型
#
# 计费(实测 scontrol,PriorityFlags 空 => 各项相加;已用分区总量逐位验证):
#   gpuq: CPU=1.0/核, Mem=2.0/**GiB**, GPU=2.0/张
#   注意 Mem 的 G 后缀是**除数**:SchedMD 文档 "mem=0.25G on 8GiB -> 2 billed units"。

set -euo pipefail
SCRIPT=${1:?用法: $0 <slurm脚本> [额外 sbatch 参数...]}
shift || true

# ⚠️ 迁移后 SLURM 的 --output/--error 改成了**相对路径** log/xxx。
#    SLURM 按**提交目录**解析相对路径,并且在脚本运行**之前**就要打开日志文件 ——
#    所以脚本里 mkdir 来不及。若从别的目录提交,作业会因无法打开日志而直接失败,
#    而且报错信息很不直观。这里提前拦一道。
LOGDIR=$(grep -m1 -oE '^#SBATCH --output=\S+' "$SCRIPT" | sed 's/.*=//' | xargs dirname 2>/dev/null || echo ".")
if [ "$LOGDIR" != "." ] && [ ! -d "$LOGDIR" ]; then
  echo "❌ 当前目录下没有 ${LOGDIR}/ —— SLURM 的 --output 是相对路径,会因无法建日志而失败。" >&2
  echo "   请先 cd 到子项目根目录再提交,例如:" >&2
  echo "     cd $(cd "$(dirname "$SCRIPT")/.." && pwd)" >&2
  exit 1
fi

PRIORITY=(A100 A30 P100)

free_of () {
  # 某型号当前**可调度**的空闲卡数
  #  -N 不可省:sinfo 默认把 Gres/GresUsed/State 相同的节点折叠成一行,不加会严重低估。
  #  只统计 idle/mix 节点:allocated 节点即使 GPU 空着也调度不上(没有空闲 CPU 配给它)。
  #  用 ":" 切分而不是 gsub 去非数字 —— 后者会把卡名里的数字(A30 的 30、A100 的 100)拼进去。
  sinfo -N -p gpuq -h -t idle,mix -O "Gres:48,GresUsed:48" 2>/dev/null | awk -v g="$1" '
    {
      tot=0; use=0
      n=split($0, f, /[ \t]+/)
      for (i=1;i<=n;i++) {
        if (f[i] ~ ("gpu:" g ":")) {
          split(f[i], p, ":")
          v=p[3]; sub(/\(.*/, "", v)
          if (f[i] ~ /\(S:/)   tot = v+0
          if (f[i] ~ /\(IDX:/) use = v+0
        }
      }
      if (tot>0) free += tot-use
    } END{print free+0}'
}

# 需要几张卡
NEED=${NEED:-}
if [ -z "$NEED" ]; then
  arr=$(printf '%s\n' "$@" | grep -oE '^--array=.*' | head -1 | cut -d= -f2 || true)
  [ -z "$arr" ] && arr=$(grep -oE '^#SBATCH --array=\S+' "$SCRIPT" | head -1 | cut -d= -f2 || true)
  if [ -n "$arr" ]; then
    # ⚠️ 有 %N 节流时,真正的并发上限是 N,不是任务总数
    NEED=$(python3 -c "
a='$arr'
thr=int(a.split('%')[1]) if '%' in a else None
n=0
for part in a.split('%')[0].split(','):
    if '-' in part:
        x,y=part.split('-'); n+=int(y)-int(x)+1
    else: n+=1
print(min(n,thr) if thr else n)")
  else
    NEED=1
  fi
fi

echo "本次需要 ${NEED} 张卡。当前可调度空闲(idle/mix 节点):"
declare -A FREE=()
for g in "${PRIORITY[@]}"; do FREE[$g]=$(free_of "$g"); done

# 选型规则(2026-07-27 修正,别改回"取第一个有空闲的"):
#   1) 按速度优先级找**能吃下整批**的型号(n >= NEED)——够快又够宽,最优。
#   2) 都吃不下时,选**空闲最多**的型号,而不是最快的。
#   3) 全为 0 时按优先级排队等最快的卡。
# ⚠️ 原逻辑是"优先级顺序取第一个 n>=1",这在批量提交时是反的:实测遇到
#    A30 空 2 张 / P100 空 14 张、提交 14 个窗口,它选了 A30 —— 12 个窗口排队干等,
#    而 14 张 P100 整批闲置。单窗口提交时两种逻辑等价,所以这个坑只在批量时暴露。
CHOSEN=""
if [ -n "${FORCE:-}" ]; then
  CHOSEN=$FORCE
else
  for g in "${PRIORITY[@]}"; do
    if [ "${FREE[$g]}" -ge "$NEED" ]; then CHOSEN=$g; break; fi
  done
  if [ -z "$CHOSEN" ]; then
    best=0
    for g in "${PRIORITY[@]}"; do
      if [ "${FREE[$g]}" -gt "$best" ]; then best=${FREE[$g]}; CHOSEN=$g; fi
    done
  fi
fi

for g in "${PRIORITY[@]}"; do
  printf "  %-5s %s 张" "$g" "${FREE[$g]}"
  if [ "$g" = "$CHOSEN" ]; then
    if [ "${FREE[$g]}" -ge "$NEED" ]; then printf "   <- 选中(可全部立即开跑)"
    else printf "   <- 选中(空闲最多;先跑 %s 个,其余排队)" "${FREE[$g]}"; fi
  fi
  echo
done
[ -n "${FORCE:-}" ] && echo "  (FORCE 指定为 $CHOSEN)"
[ -z "$CHOSEN" ] && CHOSEN=${PRIORITY[0]} && echo "  ⚠ 三种卡型都无空闲,按优先级排队等 ${CHOSEN}。"

# ---- QOS ----
# ⚠️ 关键机制(实测验证过,别改):`gpuq` 的**分区 QOS 就是 gpgpu**
#    (`scontrol show partition gpuq` -> `QoS=gpgpu`)。分区 QOS 对该分区的**所有**作业生效,
#    **不管作业自己挂的是哪个 QOS**。bonus 之所以能突破,是因为它带 `OverPartQOS` 标志。
#    => 所以必须统计**该用户在 gpuq 上的全部 GPU**(含 bonus),而不是只数 gpgpu QOS 下的。
#       实证:手上有 18 张 bonus 卡时提一个 normal 作业,立刻被 QOSMaxGRESPerUser 挡住。
#    上限(sacctmgr 实测):
#      gpgpu : gres/gpu=8   其中 a100=1,  a30=8,  p100=8    不可被抢占
#      bonus : gres/gpu=48  其中 a100=6,  a30=28, p100=20   可被抢占
INUSE=$(squeue -u "$USER" -h -t R -p gpuq -O "tres-alloc:100" 2>/dev/null \
        | grep -oE "gres/gpu=[0-9]+" | cut -d= -f2 | paste -sd+ - | bc 2>/dev/null || echo 0)
INUSE=${INUSE:-0}
declare -A GPGPU_CAP=( [A100]=1 [A30]=8 [P100]=8 )
INUSE_TYPE=$(squeue -u "$USER" -h -t R -p gpuq -O "tres-alloc:100" 2>/dev/null \
        | grep -ioE "gres/gpu:${CHOSEN}=[0-9]+" | cut -d= -f2 | paste -sd+ - | bc 2>/dev/null || echo 0)
INUSE_TYPE=${INUSE_TYPE:-0}
QOS=""
if [ $((INUSE + NEED)) -gt 8 ]; then
  QOS="--qos=bonus"
  echo "  gpuq 上已占 ${INUSE} 张(含 bonus),加本次共 $((INUSE+NEED)) > 分区QOS上限 8 -> --qos=bonus"
elif [ $((INUSE_TYPE + NEED)) -gt "${GPGPU_CAP[$CHOSEN]:-8}" ]; then
  QOS="--qos=bonus"
  echo "  ${CHOSEN} 已占 ${INUSE_TYPE} 张,加本次共 $((INUSE_TYPE+NEED)) > gpgpu 对该卡型的上限 ${GPGPU_CAP[$CHOSEN]} -> --qos=bonus"
else
  echo "  gpuq 上已占 ${INUSE} 张,加本次共 $((INUSE+NEED)) ≤ 8 -> normal(不可被抢占)✓"
fi

set -x
sbatch --gres=gpu:${CHOSEN}:1 ${QOS} "$@" "$SCRIPT"
