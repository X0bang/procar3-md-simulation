#!/bin/bash
#SBATCH --job-name=vid
#SBATCH --account=wehi
#SBATCH --partition=regular
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --output=log/%x_%A_%a.out
#SBATCH --error=log/%x_%A_%a.err
# 正式科研风格 MD 牵拉动画: trjconv 抽帧 -> PyMOL 渲染(卡通蛋白+透明膜+透明水) -> Blender 编码 mp4。
# 提交: sbatch --array=1-4 script/05_render_video.slurm   (array 1..4 = T1..T4)
set -e
US=/vast/projects/callab_procar_boyue/proCAR3_v1/02-umbrella_sampling
cd "$US"
SYS=T${SLURM_ARRAY_TASK_ID}
BLENDER=/vast/projects/callab_procar_boyue/tools/blender/blender
ENCODE=$US/output/video/encode_std.py   # 用户 encode.py 的副本 + Standard view transform(避免 AgX 洗白)
RENDER=$US/output/video/render_md.py
INDIR=$(ls -d $US/00_charmm_gui/${SYS}-charmm-gui-*/gromacs)
WORK=$US/output/video/${SYS}_work; FRAMES=$WORK/frames
rm -rf "$WORK"; mkdir -p "$FRAMES"

echo "=== [$(date)] $SYS: trjconv 抽帧 ==="
module load gromacs/2024.2_CUDA12.4
printf "SOLU\nSYSTEM\n" | gmx trjconv -s $US/02_smd/$SYS/smd.tpr -f $US/02_smd/$SYS/smd.xtc \
    -n $INDIR/index.ndx -pbc mol -center -dump 0 -o $WORK/topol.pdb
printf "SOLU\nSYSTEM\n" | gmx trjconv -s $US/02_smd/$SYS/smd.tpr -f $US/02_smd/$SYS/smd.xtc \
    -n $INDIR/index.ndx -pbc mol -center -skip 7 -o $WORK/traj.xtc

echo "=== [$(date)] $SYS: PyMOL 渲染 (1600x900) ==="
module purge 2>/dev/null || true
module load pymol/3.1.0
pymol -cq $RENDER -- $WORK/topol.pdb $WORK/traj.xtc $FRAMES 1600 900 all

echo "=== [$(date)] $SYS: Blender 编码 mp4 ==="
$BLENDER -b -P $ENCODE -- --frames-dir $FRAMES --aspect ${SYS}_16x9 --fps 24 --container MPEG4

mv $FRAMES/procar3_${SYS}_16x9.mp4 $US/output/video/${SYS}_pull_16x9.mp4
rm -rf "$WORK"
echo "=== [$(date)] DONE $SYS -> output/video/${SYS}_pull_16x9.mp4 ==="
