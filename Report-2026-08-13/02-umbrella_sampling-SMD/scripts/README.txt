复现本报告图表的脚本(md_env python):
  nature_figs.py    Fig 1-8  (Nature 规格,读 04_wham/T*/v2/pmf.xvg)
  make_schematic.py Fig 0    (2D 示意, MDAnalysis+matplotlib)
  pymol_prep.py + render_pymol.py  Fig 0b (3D, PyMOL 3.1.0); 中间产物 protein_T1.pdb/coords.txt
  post_process.py   Jacobian 修正 + 深度 + 排序 + dgpred 对照
  plan_overlap.py   相邻窗重叠核查
  t3_pull_anim.py   T3 SMD 牵拉动画 (MDAnalysis 读 02_smd/T3/smd.{tpr,xtc} -> images/T3_pull.gif)
