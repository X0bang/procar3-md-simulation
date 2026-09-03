# PyMOL: 正式科研风格 MD 渲染 —— 卡通蛋白 + 透明脂膜 + 透明水,16:9。
# run: pymol -cq render_md.py -- <topol.pdb> <traj.xtc|none> <outdir> <W> <H> <states:test|all>
from pymol import cmd
import sys, math, os

pdb, xtc, outdir, W, H, mode = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
os.makedirs(outdir, exist_ok=True)
cmd.set("max_threads", int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
cmd.load(pdb, "sys")
if xtc != "none":
    cmd.load_traj(xtc, "sys")
N = cmd.count_states("sys")

# --- 对齐:让拉伸方向(链A质心 state1->末态,xy)转到屏幕水平(+x) ---
a1 = cmd.centerofmass("chain A", state=1)
aN = cmd.centerofmass("chain A", state=N)
dx, dy = aN[0]-a1[0], aN[1]-a1[1]
ang = math.degrees(math.atan2(dy, dx))
cen = cmd.centerofmass("sys", state=1)
cmd.rotate("z", -ang, "sys", origin=cen, camera=0)

# --- 表征 ---
cmd.hide("everything")
cmd.bg_color("white")
# 蛋白:卡通,分链
cmd.dss("sys")
cmd.show("cartoon", "polymer.protein")
cmd.set("cartoon_transparency", 0.0)
cmd.set("cartoon_fancy_helices", 1)
cmd.color("0x2878B5", "chain A")   # A 蓝(被拉)
cmd.color("0xF8AC8C", "chain B")   # B 橙
cmd.color("0x9AC9DB", "chain C")   # C 浅蓝
# 脂膜:透明 sticks
cmd.select("lip", "resn POPC+POPE+POPS")
cmd.show("sticks", "lip")
cmd.set("stick_radius", 0.10)
cmd.color("gray70", "lip")
cmd.set("stick_transparency", 0.65, "lip")
# 磷原子小球点出膜面
cmd.show("spheres", "lip and name P")
cmd.set("sphere_scale", 0.35, "lip and name P")
cmd.color("gray50", "lip and name P")
cmd.set("sphere_transparency", 0.3, "lip and name P")
# 水:抽稀(每6个)透明小球
idx = []
cmd.iterate("resn TIP3 and name OH2", "idx.append(index)", space={'idx': idx})
keep = idx[::6]
if keep:
    cmd.select("watkeep", "index " + "+".join(map(str, keep)))
    cmd.show("spheres", "watkeep")
    cmd.set("sphere_scale", 0.28, "watkeep")
    cmd.color("0xBFD7EA", "watkeep")
    cmd.set("sphere_transparency", 0.72, "watkeep")

# --- 渲染设置 ---
cmd.set("ray_opaque_background", 1)
cmd.set("ray_shadows", 0)
cmd.set("antialias", 1)
cmd.set("ambient", 0.45)
cmd.set("ray_trace_mode", 0)
cmd.set("orthoscopic", 1)
cmd.set("transparency_mode", 1)

# --- 相机:侧视(膜法线 z 竖直,拉伸 x 水平) ---
cmd.reset()
cmd.turn("x", -90)
# 贴膜+蛋白取景、加大裁切让体系占满 >80%。轨迹按三聚体质心居中 -> 链A最远仅到
# 画面 ~+3nm(约60%处),远不到边,故可狠裁而不出框;膜边裁出画面看似"无限膜",更专业。
cmd.zoom("(polymer.protein) or (resn POPC+POPE+POPS)", buffer=-28, state=0)
cmd.turn("y", 6); cmd.turn("x", 4)   # 轻微立体角

states = list(range(1, N+1)) if mode == "all" else sorted(set([1, N]))
import time
for i, s in enumerate(states):
    t0 = time.time()
    cmd.set("state", s)
    cmd.ray(W, H)
    cmd.png(f"{outdir}/frame_{s:04d}.png", dpi=150)
    print(f"  state {s}: {time.time()-t0:.1f}s -> frame_{s:04d}.png", flush=True)
print("DONE", len(states), "frames")
