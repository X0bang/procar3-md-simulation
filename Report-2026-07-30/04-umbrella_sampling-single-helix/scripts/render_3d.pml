# fig12 第 1 步(共 3 步):prepare_3d_pdb.py -> 本文件 -> annotate_3d.py
# 输入 /tmp/pml/sys.pdb 由 prepare_3d_pdb.py 生成(蛋白 + 磷脂,已去水去离子)。
# 输出路径是占位符 RENDER_OUT,调用时用 sed 替换,见 README「数据与脚本」。
load /tmp/pml/sys.pdb, sys
hide everything
bg_color white
set ray_opaque_background, 1
set orthoscopic, 1
set ray_shadows, 0
set antialias, 2
set two_sided_lighting, 1
set ray_trace_mode, 0

# 只保留穿过螺旋的一个薄片(y 方向 ±18 Å),否则脂质挡住一切
select helixcen, sys and polymer.protein and name CA
python
from pymol import cmd
c = cmd.centerofmass("helixcen")
cmd.select("slab", f"sys and (y > {c[1]-18}) and (y < {c[1]+18})")
python end

select Pup, slab and resn POPC and name P
select Plo, slab and resn POPE and name P
select Pps, slab and resn POPS and name P
show spheres, Pup or Plo or Pps
set sphere_scale, 0.75, Pup or Plo or Pps
color skyblue, Pup
color wheat, Plo
color firebrick, Pps

select tails, slab and resn POPC+POPE+POPS and not name P
show sticks, tails
set stick_radius, 0.10, tails
color grey85, tails
set stick_transparency, 0.55, tails

select prot, sys and polymer.protein
show cartoon, prot
set cartoon_transparency, 0.0, prot
set cartoon_cylindrical_helices, 1
set cartoon_helix_radius, 2.6
color grey50, prot
color salmon, prot and resi 7-24
select krg, prot and resi 28-30
show sticks, krg
set stick_radius, 0.28, krg
color purple, krg
select polar, prot and resi 13-15
show sticks, polar
set stick_radius, 0.26, polar
color deepteal, polar

reset
turn x, -90
zoom slab, -4
png RENDER_OUT, width=1400, height=1500, dpi=200, ray=1
