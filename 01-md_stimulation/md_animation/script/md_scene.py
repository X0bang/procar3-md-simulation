#!/usr/bin/env python3
"""
正式 MD 过程动画 —— Blender 场景 (写实:真实脂质 + 真实水 + 周期盒)
Formal MD-process animation: real lipids, real waters, periodic cell.

与主页卡片动图(animation-plans/)的分工:
  卡片动图 = 示意性,膜是深色剪影板,无水,为"3 秒内被看懂"服务
  本片      = 写实性,逐帧真实原子位置,为"正式展示 MD 过程"服务

    blender -b -P md_scene.py -- --system T3 --frames 360 --out <dir>

实现要点:
  * 几何逐帧更新走 **frame_change_pre 处理器 + foreach_set**,不打关键帧 ——
    1 万个球 × 360 帧若打关键帧会让 .blend 爆炸,处理器是唯一现实做法。
  * 因此本脚本**必须在同一个 Blender 进程里直接出帧**(不走 保存.blend -> 另开进程渲染),
    处理器不会被保存进 .blend。并行靠 use_placeholder 占位,多实例各渲各的帧。
  * 文字(时间戳/图例)不在这里烧,交给 annotate.py 用 PIL 后期合成 —— 排版可控得多。
"""
import argparse, math, sys
from pathlib import Path
import numpy as np
import bpy
from mathutils import Vector

argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
ap = argparse.ArgumentParser()
ap.add_argument("--system", default="T3")
ap.add_argument("--frames", type=int, default=360)
ap.add_argument("--npz", default=None)
ap.add_argument("--out", default=None)
ap.add_argument("--samples", type=int, default=96)
ap.add_argument("--res", default="1280x720")
ap.add_argument("--preview-frame", type=int, default=0, help=">0 则只渲这一帧")
ap.add_argument("--tile", type=int, default=1,
                help="横向铺 ±N 个周期像:盒子只有 45 Å 宽,不铺的话 16:9 画幅两侧全是空白")
ap.add_argument("--slab", type=float, default=13.0,
                help="只渲 |y| < slab (Å) 的脂质与水 —— 全渲的话水会把体系糊成牛奶")
args = ap.parse_args(argv)


def find_root(p: Path) -> Path:
    for q in [p, *p.parents]:
        if (q / ".procar3-root").exists():
            return q
    raise RuntimeError("找不到 .procar3-root")


ROOT = find_root(Path(__file__).resolve().parent)
BASE = ROOT / "01-md_stimulation" / "md_animation"
NPZ = Path(args.npz) if args.npz else BASE / "infile" / f"mdfull_{args.system}.npz"
OUT = Path(args.out) if args.out else BASE / "outfile" / f"{args.system}_frames"
OUT.mkdir(parents=True, exist_ok=True)
RES = tuple(int(v) for v in args.res.split("x"))

Z = np.load(NPZ)
CA, BEAD, LIP, WAT, ION = Z["ca"], Z["bead"], Z["lipid"], Z["water"], Z["ion"]
LIPRES, TIME, BOX = Z["lipid_resname"], Z["time_ns"], Z["box"]
NF = min(args.frames, CA.shape[0])
NRES = int(Z["nres"])
print(f"[data] {NF} 帧 | CA{CA.shape} lipid{LIP.shape} water{WAT.shape} ion{ION.shape}")
print(f"[data] t = {TIME[0]:.1f} .. {TIME[NF-1]:.1f} ns | 盒 {BOX[0]}")

S = 0.1                                   # Å -> BU
CA, BEAD, LIP, WAT, ION = (a * S for a in (CA, BEAD, LIP, WAT, ION))
BOXBU = BOX * S


def srgb(h, a=1.0):
    h = h.lstrip("#"); o = []
    for i in (0, 2, 4):
        c = int(h[i:i+2], 16) / 255.0
        o.append(c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4)
    return (*o, a)


# 配色沿用项目视觉语言;脂质分色沿用 Report-2026-07-30 那张 fig12 的约定
C_CHAIN = ["#0F3C5C", "#2E7BA8", "#6FB3D2"]
C_IFACE = "#E8734A"
C_POPC, C_POPE, C_POPS = "#4E92B0", "#D8B98A", "#B4585C"
C_WATER = "#C8D8E0"   # 近乎无色:所有色彩留给蛋白和脂质
C_ION = "#7E6BA8"
C_BG_IN, C_BG_OUT = "#FAFCFD", "#DCE6EE"

bpy.ops.wm.read_factory_settings(use_empty=True)
sc = bpy.context.scene
sc.render.fps = 30
sc.frame_start, sc.frame_end = 1, NF


def mat(name, col, rough=0.35, alpha=1.0, coat=0.0):
    m = bpy.data.materials.new(name); m.use_nodes = True
    b = m.node_tree.nodes["Principled BSDF"]
    b.inputs["Base Color"].default_value = srgb(col)
    b.inputs["Roughness"].default_value = rough
    if "Coat Weight" in b.inputs: b.inputs["Coat Weight"].default_value = coat
    if alpha < 1.0: b.inputs["Alpha"].default_value = alpha
    return m


M_CHAIN = [mat(f"ch{i}", c, 0.34, coat=0.2) for i, c in enumerate(C_CHAIN)]
M_IFACE = mat("iface", C_IFACE, 0.28, coat=0.2)
M_POPC, M_POPE, M_POPS = (mat("popc", C_POPC, 0.30, 0.55),
                          mat("pope", C_POPE, 0.30, 0.55),
                          mat("pops", C_POPS, 0.30, 0.55))
M_WATER = mat("water", C_WATER, 0.10, 0.13)
M_ION = mat("ion", C_ION, 0.25, 0.9)


def proto_sphere(name, r, m, subdiv=2):
    bpy.ops.mesh.primitive_ico_sphere_add(subdivisions=subdiv, radius=r)
    o = bpy.context.object; o.name = name
    o.data.materials.clear(); o.data.materials.append(m)
    bpy.ops.object.shade_smooth()
    return o


def point_cloud(name, pts, proto, tile=0, dx=0.0):
    """tile>0 时横向复制 ±tile 个周期像。所有副本**共享同一 mesh 数据**,
    处理器只更新一次 mesh,周期像自动同步 —— 否则要维护多份坐标。"""
    me = bpy.data.meshes.new(name)
    me.from_pydata([tuple(p) for p in pts], [], [])
    first = None
    for k in range(-tile, tile + 1):
        ob = bpy.data.objects.new(f"{name}_{k}", me)
        ob.location = (k * dx, 0, 0)
        sc.collection.objects.link(ob)
        pr = proto if k == 0 else proto.copy()
        if k != 0:
            sc.collection.objects.link(pr)
        pr.parent = ob
        pr.location = (0, 0, 0)
        ob.instance_type = "VERTS"
        if k == 0:
            first = ob
    return first, me


# ---- 蛋白:三条 CA 螺旋管 ----
coils = []
for ci in range(3):
    cu = bpy.data.curves.new(f"coil{ci}", "CURVE")
    cu.dimensions = "3D"; cu.resolution_u = 14
    cu.bevel_depth = 0.11; cu.bevel_resolution = 6; cu.use_fill_caps = True
    sp = cu.splines.new("NURBS"); sp.points.add(NRES - 1)
    for i, q in enumerate(CA[0, ci]):
        sp.points[i].co = (float(q[0]), float(q[1]), float(q[2]), 1.0)
    sp.order_u = 3; sp.use_endpoint_u = True
    ob = bpy.data.objects.new(f"coil{ci}", cu)
    ob.data.materials.append(M_CHAIN[ci]); sc.collection.objects.link(ob)
    coils.append(cu)

bead_ob, bead_me = point_cloud("beads", BEAD[0], proto_sphere("p_bead", 0.10, M_IFACE, 3))

# ---- 脂质:按 resname 分三组(上叶 POPC / 下叶 POPE+POPS),半透明 ----
lip_groups = {}
for rn, m, rad in (("POPC", M_POPC, 0.105), ("POPE", M_POPE, 0.105), ("POPS", M_POPS, 0.105)):
    sel = np.where(LIPRES == rn)[0]
    if len(sel) == 0:
        continue
    ob, me = point_cloud(f"lip_{rn}", LIP[0][sel], proto_sphere(f"p_{rn}", rad, m, 1),
                         tile=args.tile, dx=float(BOXBU[0][0]))
    lip_groups[rn] = (sel, me)
    print(f"[geom] {rn}: {len(sel)} 原子")

wat_ob, wat_me = point_cloud("water", WAT[0], proto_sphere("p_wat", 0.125, M_WATER, 1),
                            tile=args.tile, dx=float(BOXBU[0][0]))
ion_ob, ion_me = point_cloud("ions", ION[0], proto_sphere("p_ion", 0.10, M_ION, 2),
                            tile=args.tile, dx=float(BOXBU[0][0]))
print(f"[geom] water {WAT.shape[1]} | ions {ION.shape[1]}")

# ---- 周期盒线框 ----
bx, by, bz = (float(v) for v in BOXBU[0])
bpy.ops.mesh.primitive_cube_add(size=1)
box = bpy.context.object; box.name = "cell"
box.scale = (bx, by, bz)
bpy.ops.object.transform_apply(scale=True)
bpy.ops.object.modifier_add(type="WIREFRAME")
box.modifiers[-1].thickness = 0.035
box.data.materials.append(mat("cell", "#8FA3B2", 0.5, 0.55))

# ---- 布光:亮调,与卡片动图同一套语言 ----
def area(name, loc, e, size, col="#FFFFFF"):
    d = bpy.data.lights.new(name, "AREA"); d.energy = e; d.size = size
    d.color = srgb(col)[:3]
    o = bpy.data.objects.new(name, d); o.location = loc
    sc.collection.objects.link(o)
    o.rotation_euler = (Vector((0, 0, 0)) - Vector(loc)).to_track_quat("-Z", "Y").to_euler()
    return o


area("key", (-9, -7, 9), 3000, 14, "#FFF6EC")
area("rim", (9, 8, 3), 1600, 10, "#FFFFFF")
area("fill", (7, -8, -9), 700, 16, "#DCE6EE")

world = bpy.data.worlds.new("w"); sc.world = world; world.use_nodes = True
wnt = world.node_tree; wnt.nodes.clear()
tc = wnt.nodes.new("ShaderNodeTexCoord"); mp = wnt.nodes.new("ShaderNodeMapping")
gr = wnt.nodes.new("ShaderNodeTexGradient"); gr.gradient_type = "SPHERICAL"
rp = wnt.nodes.new("ShaderNodeValToRGB")
rp.color_ramp.elements[0].position = 0.15; rp.color_ramp.elements[0].color = srgb(C_BG_OUT)
rp.color_ramp.elements[1].position = 0.95; rp.color_ramp.elements[1].color = srgb(C_BG_IN)
bgn = wnt.nodes.new("ShaderNodeBackground"); bgn.inputs["Strength"].default_value = 1.9
wo = wnt.nodes.new("ShaderNodeOutputWorld")
wnt.links.new(tc.outputs["Window"], mp.inputs["Vector"])
wnt.links.new(mp.outputs["Vector"], gr.inputs["Vector"])
wnt.links.new(gr.outputs["Color"], rp.inputs["Fac"])
wnt.links.new(rp.outputs["Color"], bgn.inputs["Color"])
wnt.links.new(bgn.outputs["Background"], wo.inputs["Surface"])
mp.inputs["Location"].default_value = (-0.5, -0.5, 0)
mp.inputs["Scale"].default_value = (1.6, 1.6, 1.0)

# ---- 相机:侧视,盒子填满画面高度;主体右移,左侧留给后期的信息栏 ----
tgt = bpy.data.objects.new("tgt", None); tgt.location = (0, 0, 0); sc.collection.objects.link(tgt)
piv = bpy.data.objects.new("piv", None); sc.collection.objects.link(piv)
cd = bpy.data.cameras.new("cam"); cd.lens = 70
cd.sensor_fit = "VERTICAL"      # 显式竖向拟合,取景才可算
cd.shift_x = 0.0; cd.shift_y = -0.035
cam = bpy.data.objects.new("cam", cd); cam.parent = piv
# 视野高度 = 2*d*tan(FOV_v/2);要盒子(bz)占 78% -> 视野 = bz/0.78
# 注意:Blender 竖向拟合用的是 sensor_height(默认 24mm),不是 sensor_width(36mm)。
# 按 36 算会把视野高估 1.5 倍,相机贴太近,盒子被裁掉。
_fov_v = 2 * math.atan((cd.sensor_height / 2.0) / cd.lens)
cam.location = (0, -(bz / 0.78) / (2 * math.tan(_fov_v / 2)), bz * 0.02)
sc.collection.objects.link(cam); sc.camera = cam
tr = cam.constraints.new("TRACK_TO"); tr.target = tgt
tr.track_axis, tr.up_axis = "TRACK_NEGATIVE_Z", "UP_Y"
# 极缓慢的方位角漂移:让画面"活着",但不做整圈旋转 —— 正式视频不该像转盘
piv.rotation_euler = (0, 0, 0); piv.keyframe_insert("rotation_euler", frame=1)
piv.rotation_euler = (0, 0, math.radians(26)); piv.keyframe_insert("rotation_euler", frame=NF)
for fc in piv.animation_data.action.fcurves:
    for kp in fc.keyframe_points:
        kp.interpolation = "LINEAR"

# ---- 逐帧更新:处理器 + foreach_set(1 万个球打关键帧会让 .blend 爆炸)----
SLAB = args.slab * S
FAR = 1e4          # 挪到这里 = 移出画幅;顶点数保持恒定,foreach_set 才能用


def _cut(P):
    """只保留 |y| < SLAB 的原子;其余挪到画面外。
    正式 MD 视频若把 3206 个水分子全渲出来,叠加起来就是一片不透明的牛奶,
    蛋白完全看不见 —— 剖切是让水'可见但不挡事'的唯一办法。"""
    Q = P.copy()
    # 不对称:相机在 -y 侧,把蛋白**前方**的原子几乎全切掉,环境只保留在其身后。
    # 对称剖切时前方那层脂质和水会一直糊在蛋白上,主体永远不干净。
    Q[(Q[:, 1] < -0.15 * SLAB) | (Q[:, 1] > SLAB)] = FAR
    return Q


def upd(scene, _dg=None):
    f = min(max(scene.frame_current - 1, 0), NF - 1)
    for ci in range(3):
        sp = coils[ci].splines[0]
        for i, q in enumerate(CA[f, ci]):
            sp.points[i].co = (float(q[0]), float(q[1]), float(q[2]), 1.0)
    bead_me.vertices.foreach_set("co", BEAD[f].ravel()); bead_me.update()
    for rn, (sel, me) in lip_groups.items():
        me.vertices.foreach_set("co", _cut(LIP[f][sel]).ravel()); me.update()
    wat_me.vertices.foreach_set("co", _cut(WAT[f]).ravel()); wat_me.update()
    ion_me.vertices.foreach_set("co", ION[f].ravel()); ion_me.update()


bpy.app.handlers.frame_change_pre.append(upd)

# ---- 渲染设置 ----
sc.render.engine = "CYCLES"
sc.cycles.samples = args.samples
sc.cycles.use_denoising = True
sc.cycles.max_bounces = 6
sc.cycles.transparent_max_bounces = 40      # 水+脂质叠了很多层,给够否则远处会发黑
sc.view_settings.view_transform = "AgX"
for lk in ("AgX - Medium High Contrast", "AgX - Base Contrast", "None"):
    if lk in sc.view_settings.bl_rna.properties["look"].enum_items.keys():
        sc.view_settings.look = lk; break
sc.render.resolution_x, sc.render.resolution_y = RES
sc.render.image_settings.file_format = "PNG"
sc.render.image_settings.color_mode = "RGB"
sc.render.image_settings.color_depth = "8"
sc.render.filepath = str(OUT / "frame_")
sc.render.use_overwrite = False
sc.render.use_placeholder = True

prefs = bpy.context.preferences.addons.get("cycles")
if prefs:
    cp = prefs.preferences
    for dt in ("OPTIX", "CUDA", "NONE"):
        try: cp.compute_device_type = dt
        except TypeError: continue
        cp.get_devices()
        if dt != "NONE" and any(d.type == dt for d in cp.devices):
            for d in cp.devices: d.use = (d.type == dt)
            sc.cycles.device = "GPU"; print(f"[render] GPU {dt}"); break
    else:
        sc.cycles.device = "CPU"; print("[render] CPU")

cnt_nodes = sc.node_tree
sc.use_nodes = True
cnt = sc.node_tree; cnt.nodes.clear()
rl = cnt.nodes.new("CompositorNodeRLayers")
comp = cnt.nodes.new("CompositorNodeComposite")
cnt.links.new(rl.outputs["Image"], comp.inputs["Image"])

print(f"[scene] res={RES} samples={sc.cycles.samples} frames={NF}")
if args.preview_frame > 0:
    sc.frame_set(args.preview_frame)
    sc.render.filepath = str(OUT / f"preview_f{args.preview_frame:04d}")
    sc.render.use_overwrite = True
    bpy.ops.render.render(write_still=True)
    print(f"[out] {sc.render.filepath}.png")
else:
    bpy.ops.render.render(animation=True)
    print(f"[out] {OUT}")
