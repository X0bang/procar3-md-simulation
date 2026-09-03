#!/usr/bin/env python3
"""
proCAR3 主页展示动图 —— Blender 场景构建脚本
Build the Blender scene for the proCAR3 homepage showcase animation.

设计依据见 ../procar3-plan.md。几何全部由本脚本从项目里的真实 PDB 直接构建,
不依赖 Molecular Nodes 等任何第三方插件(避免版本兼容风险)。

用法 / Usage:
    blender -b -P build_scene.py -- --aspect 4x3 --preview
    blender -b -P build_scene.py -- --aspect 16x9 --frames 192 --out <dir>
"""
import argparse
import csv
import math
import os
import sys
from pathlib import Path

import bpy
import mathutils
from mathutils import Vector

# ---------------------------------------------------------------------------
# 参数 / CLI
# ---------------------------------------------------------------------------
argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
ap = argparse.ArgumentParser()
ap.add_argument("--aspect", choices=["4x3", "16x9"], default="4x3")
ap.add_argument("--system", default="T1", help="T1..T4")
ap.add_argument("--frames", type=int, default=192)
ap.add_argument("--out", default=None)
ap.add_argument("--preview", action="store_true", help="低采样小分辨率,只渲一帧")
ap.add_argument("--preview-frame", type=int, default=90)
ap.add_argument("--samples", type=int, default=0, help="0 = 按 preview/final 自动")
ap.add_argument("--res-scale", type=float, default=1.0)
ap.add_argument("--beads", action="store_true", help="画脂质头基珠层(剪影带方案下默认关闭)")
ap.add_argument("--motes", type=int, default=0, help="背景微粒数量,0=关闭")
ap.add_argument("--traj", default=None,
                help="extract_traj.py 生成的 .npz;给了就播真实 MD 轨迹而不是静态模型")
ap.add_argument("--save-blend", default=None)
args = ap.parse_args(argv)


def find_project_root(start: Path) -> Path:
    for p in [start, *start.parents]:
        if (p / ".procar3-root").exists():
            return p
    raise RuntimeError("找不到项目根目录 (.procar3-root)")


SCRIPT_DIR = Path(bpy.path.abspath("//")) if bpy.data.filepath else Path(__file__).resolve().parent
PROJECT_ROOT = find_project_root(Path(__file__).resolve().parent)
PLAN_DIR = PROJECT_ROOT / "animation-plans"
OUT_DIR = Path(args.out) if args.out else PLAN_DIR / "renders" / f"{args.system}_{args.aspect}"
OUT_DIR.mkdir(parents=True, exist_ok=True)

SYS_N = args.system[-1]
CG_DIR = next((PROJECT_ROOT / "CHARRM-GUI-v2").glob(f"charmm-gui-proCAR_T{SYS_N}-*"))
ASSEMBLY_PDB = CG_DIR / "step5_assembly.pdb"
IFACE_CSV = CG_DIR / "analysis" / "static_interface_contacts.csv"

# ---------------------------------------------------------------------------
# 美术常量 / Art-direction constants  (见 plan.md §3, §4)
# ---------------------------------------------------------------------------
S = 0.1                     # Å -> Blender unit (1 BU = 1 nm)
FPS = 30

def srgb(hex_str, alpha=1.0):
    """十六进制 sRGB -> Blender 线性 RGBA"""
    h = hex_str.lstrip("#")
    out = []
    for i in (0, 2, 4):
        c = int(h[i:i + 2], 16) / 255.0
        out.append(c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4)
    return (*out, alpha)


# 亮调方案:浅色背景 + 深色剪影膜带。深色带在亮底上是全片最强的图形元素,
# 而且与浅色主页天然匹配(深底版本反而要担心和页面撞色)。
C_CHAIN = ["#1B5E8C", "#3D8AC0", "#7FB8D8"]   # 同色相三明度 = 三个相同拷贝
C_IFACE_BASE = "#E8734A"
C_IFACE_HOT = "#C82423"
C_RIM = "#FFFFFF"
C_LIPID_HEAD = "#8895A2"
C_CORE = "#26333F"                            # 剪影带:深板岩
C_BG_IN = "#FAFCFD"                           # 背景中心:近白
C_BG_OUT = "#D5E1EA"                          # 背景边缘:浅冷灰蓝

# 分镜关键帧 (plan.md §6),按 192 帧基准,其他帧数按比例缩放
BEATS = [0, 36, 78, 114, 150, 192]
# 静态设计模型严格 C3 对称,转 120° 即视觉重合;但真实 MD 帧三条链各不相同,
# 那个技巧失效 -> 播轨迹时必须转满 360°,循环靠"乒乓采样的坐标"闭合。
AZIMUTH_TOTAL = 360.0 if args.traj else 120.0
# 仰角上限不能太高:接近顶视时相机等于"穿过膜看蛋白",近端脂质会糊住主体,
# 而且竖直螺旋被透视压扁、主体反而变小。~50° already 足够读出三重对称。
ELEV_LOW, ELEV_HIGH = 8.0, (50.0 if args.aspect == "4x3" else 40.0)
DOLLY_TOP = 0.84                            # 抬升到顶时轻微推近,补偿俯视下的视觉缩小
COIL_R = 0.112      # 螺旋管壁半径:决定圈与圈之间还剩多少缝,太粗就糊成实心棒
CYL_R = 0.33        # 界面珠外推目标半径 = 螺旋外廓,保证珠子不被管子吞掉
MEMB_RADIUS = 20.0    # 要超出画幅,但必须 < 相机距离(~37),否则相机会站进盘子里                           # 膜只保留这个半径内的珠子,避免糊到镜头上
DOF_FSTOP = 8.0 if args.aspect == "4x3" else 5.6
CAM_DIST_MULT = 1.0 if args.aspect == "4x3" else 1.15
CAM_SHIFT_X = 0.0 if args.aspect == "4x3" else -0.10   # 16:9 主体左移,右侧留文字位

if args.aspect == "4x3":
    RES = (832, 624)
else:
    RES = (1280, 720)
RES = (int(RES[0] * args.res_scale) // 2 * 2, int(RES[1] * args.res_scale) // 2 * 2)


def beat(i):
    """把 192 帧基准的分镜点缩放到实际帧数"""
    return 1 + round(BEATS[i] * (args.frames - 1) / BEATS[-1])


# ---------------------------------------------------------------------------
# PDB 解析 / Parse the real structure
# ---------------------------------------------------------------------------
def parse_assembly(path):
    chains = {"PROA": {}, "PROB": {}, "PROC": {}}   # segid -> resid -> {atom: Vector}
    lipid_p, box_hint = [], []
    with open(path) as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            name = line[12:16].strip()
            resn = line[17:21].strip()
            resid = line[22:26].strip()
            seg = line[72:76].strip()
            xyz = Vector((float(line[30:38]), float(line[38:46]), float(line[46:54])))
            if seg in chains:
                chains[seg].setdefault(int(resid), {})[name] = xyz
            elif resn in ("POPC", "POPE", "POPS") and name == "P":
                lipid_p.append(xyz)
            if resn in ("POPC", "POPE", "POPS"):
                box_hint.append(xyz)
    return chains, lipid_p, box_hint


def interface_resids(path):
    with open(path) as fh:
        return [int(r["resid"]) for r in csv.DictReader(fh)
                if r["in_contact"].strip().lower() in ("true", "1")]


chains, lipid_p, box_pts = parse_assembly(ASSEMBLY_PDB)
IFACE = set(interface_resids(IFACE_CSV))
print(f"[geom] chains={[len(v) for v in chains.values()]} lipidP={len(lipid_p)} iface={sorted(IFACE)}")

# 以蛋白质心为世界原点,膜法向 = z
all_ca = [a["CA"] for ch in chains.values() for a in ch.values() if "CA" in a]
ORIGIN = sum(all_ca, Vector()) / len(all_ca)
prot_z = [v.z for v in all_ca]
PROT_H = (max(prot_z) - min(prot_z)) * S

# 膜的上下叶与厚度(由磷平面实测)
pz = sorted(v.z for v in lipid_p)
mid = ORIGIN.z
upper = [z for z in pz if z > mid]
lower = [z for z in pz if z <= mid]
MEMB_HALF = ((sum(upper) / len(upper)) - (sum(lower) / len(lower))) / 2.0 * S
# 周期盒尺寸(用于铺展膜,让脂双层延伸出画幅 —— plan.md §7.2)
# 必须用**真实周期长度**(gro 文件最后一行),不能用原子外接盒 —— 后者比周期大,铺出来会有拼缝
def read_box_nm(gro):
    with open(gro) as fh:
        last = [ln for ln in fh if ln.strip()][-1]
    v = [float(x) for x in last.split()[:3]]
    return Vector((v[0], v[1], 0.0))          # gro 单位已是 nm = BU


BOX = read_box_nm(CG_DIR / "gromacs" / "step5_input.gro")
print(f"[geom] protein_h={PROT_H:.2f} memb_half={MEMB_HALF:.2f} box={BOX.x:.2f}x{BOX.y:.2f} BU")


def w(v: Vector) -> Vector:
    """PDB 坐标 -> Blender 世界坐标"""
    return (v - ORIGIN) * S


# ---------------------------------------------------------------------------
# 场景初始化 / Reset scene
# ---------------------------------------------------------------------------
bpy.ops.wm.read_factory_settings(use_empty=True)
scene = bpy.context.scene
scene.render.fps = FPS
scene.frame_start, scene.frame_end = 1, args.frames


def new_mat(name, base, rough=0.35, coat=0.0, sss=0.0, emit=None, emit_str=0.0,
            transmission=0.0):
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    b = m.node_tree.nodes["Principled BSDF"]
    b.inputs["Base Color"].default_value = srgb(base)
    b.inputs["Roughness"].default_value = rough
    if "Coat Weight" in b.inputs:
        b.inputs["Coat Weight"].default_value = coat
    if "Subsurface Weight" in b.inputs:
        b.inputs["Subsurface Weight"].default_value = sss
        b.inputs["Subsurface Radius"].default_value = (0.6, 0.35, 0.25)
    if "Transmission Weight" in b.inputs:
        b.inputs["Transmission Weight"].default_value = transmission
    if emit:
        b.inputs["Emission Color"].default_value = srgb(emit)
        b.inputs["Emission Strength"].default_value = emit_str
    return m


# ---- 材质 (plan.md §3.2) ----
MAT_CHAIN = [new_mat(f"chain{i}", c, rough=0.35, coat=0.2, sss=0.05)
             for i, c in enumerate(C_CHAIN)]
MAT_IFACE = new_mat("interface", C_IFACE_BASE, rough=0.25, coat=0.25, sss=0.05,
                    emit=C_IFACE_HOT, emit_str=0.0)
MAT_HEAD = new_mat("lipid_head", C_LIPID_HEAD, rough=0.18, transmission=0.05)
# 纵深靠**全局大气体积**实现(见下面 world 部分),不用逐材质的深度节点 —— 更物理、也更省心
MAT_MOTE = new_mat("mote", C_RIM, rough=0.5, emit=C_RIM, emit_str=1.4)


# ---------------------------------------------------------------------------
# 几何:三条螺旋 = 穿过 CA 的光滑管 / Three helices as smooth tubes through CA
# ---------------------------------------------------------------------------
def make_tube(name, pts, mat, depth=COIL_R):
    cu = bpy.data.curves.new(name, "CURVE")
    cu.dimensions = "3D"
    cu.resolution_u = 16
    cu.bevel_depth = depth
    cu.bevel_resolution = 8
    cu.use_fill_caps = True
    sp = cu.splines.new("NURBS")
    sp.points.add(len(pts) - 1)
    for i, p in enumerate(pts):
        sp.points[i].co = (p.x, p.y, p.z, 1.0)
    # order 3:贴合 CA 轨迹,保留可见的螺旋盘绕。order 4 会把线圈抹平成"肉虫"
    sp.order_u = 3
    sp.use_endpoint_u = True
    ob = bpy.data.objects.new(name, cu)
    ob.data.materials.append(mat)
    scene.collection.objects.link(ob)
    return ob


def make_helix_cylinder(name, ca_pts, mat, radius=CYL_R):
    """用 CA 坐标的主轴(SVD)拟合螺旋轴,画一根带圆头的干净圆柱。
    实测:直接把 CA 轨迹画成管子,三条链在小尺寸下会叠成一团面条,读不出三重对称;
    圆柱是膜蛋白示意图的标准表示,轮廓干净,96px 下依然成立。"""
    import numpy as np
    P = np.array([tuple(v) for v in ca_pts])
    c = P.mean(axis=0)
    axis = np.linalg.svd(P - c)[2][0]
    t = (P - c) @ axis
    if t[-1] < t[0]:                       # 统一 N->C 朝向
        axis, t = -axis, -t
    start, end = c + axis * t.min(), c + axis * t.max()
    length = float(np.linalg.norm(end - start))
    bpy.ops.mesh.primitive_cylinder_add(vertices=64, radius=radius, depth=length)
    ob = bpy.context.object
    ob.name = name
    ob.location = tuple((start + end) / 2)
    ob.rotation_mode = "QUATERNION"
    ob.rotation_quaternion = Vector(axis.tolist()).to_track_quat("Z", "Y")
    bpy.ops.object.shade_smooth()
    bpy.ops.object.modifier_add(type="BEVEL")
    ob.modifiers[-1].width = radius * 0.42
    ob.modifiers[-1].segments = 8
    ob.data.materials.clear()
    ob.data.materials.append(mat)
    return ob, Vector(c.tolist()), Vector(axis.tolist())


TRAJ = None
if args.traj:
    import numpy as _np
    _z = _np.load(args.traj)
    TRAJ = {"ca": _z["ca"] * S, "bead": _z["bead"] * S,
            "nres": int(_z["nres"]), "system": str(_z["system"])}
    print(f"[traj] {args.traj} -> {TRAJ['ca'].shape[0]} 帧, 每链 {TRAJ['nres']} 残基, {TRAJ['system']}")
    assert TRAJ["ca"].shape[0] == args.frames, \
        f"轨迹 {TRAJ['ca'].shape[0]} 帧 != 请求的 {args.frames} 帧"

protein_objs = []
iface_pts = []
if TRAJ is not None:
    # ---- 轨迹模式:几何逐帧打关键帧 ----
    ca0 = TRAJ["ca"][0]
    for ci in range(3):
        tube = make_tube(f"helix_ch{ci}", [Vector(map(float, q)) for q in ca0[ci]], MAT_CHAIN[ci])
        protein_objs.append(tube)
        cu = tube.data
        sp = cu.splines[0]
        for f in range(args.frames):
            for i, q in enumerate(TRAJ["ca"][f, ci]):
                sp.points[i].co = (float(q[0]), float(q[1]), float(q[2]), 1.0)
                sp.points[i].keyframe_insert("co", frame=f + 1)
        for fc in cu.animation_data.action.fcurves:      # 线性:热运动不该有缓动
            for kp in fc.keyframe_points:
                kp.interpolation = "LINEAR"

    # 界面珠:轨迹模式下每颗单独成物体并打关键帧(顶点实例化没法逐帧变形)
    nb = TRAJ["bead"].shape[1]
    for b in range(nb):
        bpy.ops.mesh.primitive_ico_sphere_add(subdivisions=3, radius=0.10)
        ob = bpy.context.object
        ob.name = f"iface_{b:02d}"
        ob.data.materials.clear()
        ob.data.materials.append(MAT_IFACE)
        bpy.ops.object.shade_smooth()
        for f in range(args.frames):
            ob.location = tuple(float(x) for x in TRAJ["bead"][f, b])
            ob.keyframe_insert("location", frame=f + 1)
        for fc in ob.animation_data.action.fcurves:
            for kp in fc.keyframe_points:
                kp.interpolation = "LINEAR"
        iface_pts.append(Vector(map(float, TRAJ["bead"][0, b])))
    print(f"[geom] 轨迹模式:{len(protein_objs)} 条螺旋 + {nb} 颗界面珠,均已逐帧打点")
    PROT_H = float(TRAJ["ca"][:, :, :, 2].max() - TRAJ["ca"][:, :, :, 2].min())

for ci, seg in (() if TRAJ is not None else enumerate(("PROA", "PROB", "PROC"))):
    res = chains[seg]
    ordered = sorted(res)
    ca = [w(res[r]["CA"]) for r in ordered if "CA" in res[r]]
    # 主轴只用来把界面珠往外推,几何本身走 CA 轨迹的螺旋管
    import numpy as np
    _P = np.array([tuple(v) for v in ca])
    _cc = _P.mean(axis=0)
    _aa = np.linalg.svd(_P - _cc)[2][0]
    _c, _ax = Vector(_cc.tolist()), Vector(_aa.tolist())
    protein_objs.append(make_tube(f"helix_{seg}", ca, MAT_CHAIN[ci]))
    # 界面残基:侧链重原子质心(无侧链的 Gly 用 CA)
    for r in ordered:
        if r not in IFACE:
            continue
        heavy = [v for n, v in res[r].items()
                 if not n.startswith("H") and n not in ("N", "C", "O", "CA")]
        q = w(sum(heavy, Vector()) / len(heavy) if heavy else res[r]["CA"])
        # 侧链质心通常落在圆柱内部(圆柱半径 4.2 Å)。把珠子沿"离轴方向"推到柱面上,
        # 否则界面标记全被自己的圆柱吞掉。这是示意性处理,不改变它标记的是哪个残基。
        rel = q - _c
        radial = rel - _ax * rel.dot(_ax)
        if radial.length > 1e-6:
            q = q + radial.normalized() * max(0.0, CYL_R + 0.02 - radial.length)
        iface_pts.append(q)

# 界面残基小球(实例化) —— 只在静态模式用
if TRAJ is None:
  bpy.ops.mesh.primitive_ico_sphere_add(subdivisions=3, radius=0.10)
  iface_proto = bpy.context.object
  iface_proto.name = "iface_proto"
  iface_proto.data.materials.append(MAT_IFACE)
  bpy.ops.object.shade_smooth()

  me = bpy.data.meshes.new("iface_pts")
  me.from_pydata([tuple(p) for p in iface_pts], [], [])
  iface_parent = bpy.data.objects.new("iface_pts", me)
  scene.collection.objects.link(iface_parent)
  iface_proto.parent = iface_parent
  iface_parent.instance_type = "VERTS"
  iface_proto.location = (0, 0, 0)
  print(f"[geom] interface beads = {len(iface_pts)}")

# ---------------------------------------------------------------------------
# 几何:脂双层 —— 周期性铺展,让膜延伸出画幅 (plan.md §7.2)
# ---------------------------------------------------------------------------
TILE = 9
head_pts = []
for p in lipid_p:
    base = w(p)
    for i in range(-(TILE // 2), TILE // 2 + 1):
        for j in range(-(TILE // 2), TILE // 2 + 1):
            q = Vector((base.x + i * BOX.x, base.y + j * BOX.y, base.z))
            if math.hypot(q.x, q.y) <= MEMB_RADIUS:      # 裁成圆形膜片
                head_pts.append(q)

# 上下叶分开:俯视揭示界面时,把**上叶**淡出"掀开",这是解决遮挡的标准手法,
# 同时把"揭示"变成一个明确的叙事动作,而不只是转镜头。
MAT_HEAD_UP = MAT_HEAD
MAT_HEAD_LO = MAT_HEAD.copy()
MAT_HEAD_LO.name = "lipid_head_lower"

for tag, pts_sub, mat in ((("upper", [q for q in head_pts if q.z > 0], MAT_HEAD_UP),
                           ("lower", [q for q in head_pts if q.z <= 0], MAT_HEAD_LO))
                          if args.beads else ()):
    bpy.ops.mesh.primitive_ico_sphere_add(subdivisions=2, radius=0.072)
    proto = bpy.context.object
    proto.name = f"head_proto_{tag}"
    proto.data.materials.clear()
    proto.data.materials.append(mat)
    bpy.ops.object.shade_smooth()
    me = bpy.data.meshes.new(f"head_pts_{tag}")
    me.from_pydata([tuple(q) for q in pts_sub], [], [])
    parent = bpy.data.objects.new(f"head_pts_{tag}", me)
    scene.collection.objects.link(parent)
    proto.parent = parent
    parent.instance_type = "VERTS"
    proto.location = (0, 0, 0)
    print(f"[geom] {tag} leaflet beads = {len(pts_sub)}")
print(f"[geom] lipid head beads total = {len(head_pts)} ({TILE}x{TILE} periodic tiling)")

# 疏水核心 = 带 Fresnel 边缘的半透明圆板。
# 试过体积散射版本:15 BU 宽的体积挡在视线上会把整个中段糊成牛奶,弃用。
# 半透明板的额外好处:掠射角处自动变实 -> 膜的边缘被轮廓光勾出一道亮边,是"膜"这个概念最强的视觉线索。
# 膜 = **剖面板**,不是大圆盘。
# 关键认识:教科书里那条"膜带"其实是横截面。用一个向四面无限延伸的盘子,
# 从任何高于膜面的角度看都只会是"地面",永远读不成"带"。
# 所以做成:X 向很长(超出画幅)、Y 向只有 7 BU(进深有限 -> 正面是一个干净的切面)、
# Z 向 = 真实 P-P 厚度。之后再把它 parent 到相机 pivot 上,随方位角一起转,
# 保证任何角度都以切面示人 —— 膜是均质的,这个"作弊"在视觉上完全等价。
bpy.ops.mesh.primitive_cube_add(size=1)
core = bpy.context.object
core.name = "membrane_slab"
core.scale = (MEMB_RADIUS * 2, 7.0, MEMB_HALF * 2)
bpy.ops.object.transform_apply(scale=True)
bpy.ops.object.modifier_add(type="BEVEL")
core.modifiers[-1].width = 0.10
core.modifiers[-1].segments = 4
bpy.ops.object.shade_smooth()
bpy.ops.object.shade_auto_smooth() if hasattr(bpy.ops.object, "shade_auto_smooth") else None
vm = bpy.data.materials.new("core_slab")
vm.use_nodes = True
nt = vm.node_tree
b = nt.nodes["Principled BSDF"]
b.inputs["Base Color"].default_value = srgb(C_CORE)
b.inputs["Roughness"].default_value = 0.85    # 近全哑光:板只做剪影,不吃高光
if "Specular IOR Level" in b.inputs:
    b.inputs["Specular IOR Level"].default_value = 0.06
lw = nt.nodes.new("ShaderNodeLayerWeight")
lw.inputs["Blend"].default_value = 0.35
mr = nt.nodes.new("ShaderNodeMapRange")
mr.inputs["To Min"].default_value = 0.92      # 正面:基本不透明 -> 纯剪影
mr.inputs["To Max"].default_value = 1.0       # 边缘:全额 -> 掠射角处被轮廓光勾出亮边
nt.links.new(lw.outputs["Fresnel"], mr.inputs["Value"])
_amul = nt.nodes.new("ShaderNodeMath")
_amul.operation = "MULTIPLY"
_amul.inputs[1].default_value = 1.0          # 这个值被 anim_alpha 打关键帧驱动
nt.links.new(mr.outputs["Result"], _amul.inputs[0])
nt.links.new(_amul.outputs["Value"], b.inputs["Alpha"])
core.data.materials.append(vm)

# ---------------------------------------------------------------------------
# 背景微粒 / Depth motes  (用户明确允许特效;强度保持克制)
# ---------------------------------------------------------------------------
if args.motes > 0:
    import random
    rng = random.Random(7)
    pts = []
    for _ in range(args.motes):
        r = rng.uniform(2.2, 6.0)
        th = rng.uniform(0, 2 * math.pi)
        z = rng.uniform(-3.4, 3.4)
        if abs(z) < MEMB_HALF * 1.25:         # 不要落在膜里
            z += math.copysign(MEMB_HALF * 1.5, z)
        pts.append((r * math.cos(th), r * math.sin(th), z))
    bpy.ops.mesh.primitive_ico_sphere_add(subdivisions=1, radius=0.017)
    mote_proto = bpy.context.object
    mote_proto.name = "mote_proto"
    mote_proto.data.materials.append(MAT_MOTE)
    me = bpy.data.meshes.new("motes")
    me.from_pydata(pts, [], [])
    motes = bpy.data.objects.new("motes", me)
    scene.collection.objects.link(motes)
    mote_proto.parent = motes
    motes.instance_type = "VERTS"
    mote_proto.location = (0, 0, 0)
    # 整组极缓慢自转:一个循环恰好转完设定角度 -> 循环闭合
    motes.rotation_euler = (0, 0, 0)
    motes.keyframe_insert("rotation_euler", frame=1)
    motes.rotation_euler = (0, 0, math.radians(-18))
    motes.keyframe_insert("rotation_euler", frame=args.frames)
    for fc in motes.animation_data.action.fcurves:
        for kp in fc.keyframe_points:
            kp.interpolation = "LINEAR"

# ---------------------------------------------------------------------------
# 布光 / Three-point lighting  (plan.md §3.1)
# ---------------------------------------------------------------------------
def add_area(name, loc, energy, size, color="#FFFFFF", target=Vector((0, 0, 0))):
    d = bpy.data.lights.new(name, "AREA")
    d.energy = energy
    d.size = size
    d.color = srgb(color)[:3]
    ob = bpy.data.objects.new(name, d)
    ob.location = loc
    scene.collection.objects.link(ob)
    dirv = (target - Vector(loc))
    ob.rotation_euler = dirv.to_track_quat("-Z", "Y").to_euler()
    return ob


KEY = add_area("key", (-4.2, -3.4, 4.6), 420, 8.0, "#FFF6EC")
RIM = add_area("rim", (4.6, 4.2, 1.4), 260, 5.0, C_RIM)
FILL = add_area("fill", (3.2, -3.6, -5.2), 110, 9.0, "#DCE6EE")

# 世界:径向渐变 + 微弱环境光(不是纯色 —— plan.md §3.2)
world = bpy.data.worlds.new("world")
scene.world = world
world.use_nodes = True
wnt = world.node_tree
wnt.nodes.clear()
tc = wnt.nodes.new("ShaderNodeTexCoord")
mp = wnt.nodes.new("ShaderNodeMapping")
grad = wnt.nodes.new("ShaderNodeTexGradient")
grad.gradient_type = "SPHERICAL"
ramp = wnt.nodes.new("ShaderNodeValToRGB")
ramp.color_ramp.elements[0].position = 0.20
ramp.color_ramp.elements[0].color = srgb(C_BG_OUT)
ramp.color_ramp.elements[1].position = 0.95
ramp.color_ramp.elements[1].color = srgb(C_BG_IN)
bg = wnt.nodes.new("ShaderNodeBackground")
bg.inputs["Strength"].default_value = 1.9
wout = wnt.nodes.new("ShaderNodeOutputWorld")
wnt.links.new(tc.outputs["Window"], mp.inputs["Vector"])
wnt.links.new(mp.outputs["Vector"], grad.inputs["Vector"])
wnt.links.new(grad.outputs["Color"], ramp.inputs["Fac"])
wnt.links.new(ramp.outputs["Color"], bg.inputs["Color"])
wnt.links.new(bg.outputs["Background"], wout.inputs["Surface"])
mp.inputs["Location"].default_value = (-0.5, -0.5, 0)
mp.inputs["Scale"].default_value = (1.6, 1.6, 1.0)

# ⚠️ 这里**绝对不能**挂世界体积散射(VolumeScatter -> World 的 Volume 口)。
# 世界体积无限延伸 => 光线路径无限长 => 透射率归零 => 背景被完全吃掉,整幅渲成黑。
# 前几轮画面越调越暗的真正原因就是它。要空气透视只能用**有界的**体积物体。

# ---------------------------------------------------------------------------
# 相机与运镜 / Camera rig  (plan.md §3.3, §5, §6)
# ---------------------------------------------------------------------------
target = bpy.data.objects.new("cam_target", None)      # 看向蛋白中心
target.location = (0, 0, 0)
scene.collection.objects.link(target)

pivot = bpy.data.objects.new("cam_pivot", None)        # 绕膜法向的方位角
pivot.location = (0, 0, 0)
scene.collection.objects.link(pivot)

boom = bpy.data.objects.new("cam_boom", None)          # 仰角
boom.parent = pivot
scene.collection.objects.link(boom)

core.parent = pivot          # 膜剖面板跟着方位角转,永远以切面朝向相机
for _lt in (KEY, RIM, FILL):
    _lt.parent = pivot       # 灯也必须跟着转:否则相机转过 120° 后相对光照变了,首末帧明暗不同 -> 循环闭不上
# 剖切面正好过蛋白轴线:板只占相机远侧的一半(y: 0 -> +7),
# 于是蛋白完全露在切面前方,而膜带仍然在它身后横贯画面 —— 这正是教科书剖面图的做法。
core.location = (0, 7.0 / 2, 0)

# 长焦:压缩透视,让脂双层读成"两排整齐的头基"而不是散开的点阵
CAM_DIST = max(PROT_H * 8.0, 10.0) * CAM_DIST_MULT
cd = bpy.data.cameras.new("cam")
cd.lens = 110
cd.dof.use_dof = True
cd.dof.aperture_fstop = DOF_FSTOP
cd.shift_x = CAM_SHIFT_X
cam = bpy.data.objects.new("cam", cd)
cam.parent = boom
cam.location = (0, -CAM_DIST, 0)
scene.collection.objects.link(cam)
scene.camera = cam
MOTES_N = args.motes

trk = cam.constraints.new("TRACK_TO")
trk.target = target
trk.track_axis, trk.up_axis = "TRACK_NEGATIVE_Z", "UP_Y"

# 焦点空物体 = 界面质心
foc = bpy.data.objects.new("focus", None)
foc.location = sum(iface_pts, Vector()) / len(iface_pts)
scene.collection.objects.link(foc)
cd.dof.focus_object = foc

# --- 方位角:严格匀速 0 -> 120°,保证首尾帧完全一致 ---
pivot.rotation_euler = (0, 0, 0)
pivot.keyframe_insert("rotation_euler", frame=1)
pivot.rotation_euler = (0, 0, math.radians(AZIMUTH_TOTAL * (args.frames - 1) / args.frames))
pivot.keyframe_insert("rotation_euler", frame=args.frames)
for fc in pivot.animation_data.action.fcurves:
    for kp in fc.keyframe_points:
        kp.interpolation = "LINEAR"

# --- 仰角:ease-in-out,低 -> 高 -> 回到低 ---
elev_keys = [(beat(0), ELEV_LOW), (beat(1), ELEV_LOW), (beat(2), ELEV_LOW + (ELEV_HIGH - ELEV_LOW) * 0.78),
             (beat(3), ELEV_HIGH), (beat(4), ELEV_HIGH), (beat(5), ELEV_LOW)]
for f, e in elev_keys:
    boom.rotation_euler = (math.radians(-e), 0, 0)   # 负号:见上,否则相机沉到膜下方
    boom.keyframe_insert("rotation_euler", frame=f)
for fc in boom.animation_data.action.fcurves:
    for kp in fc.keyframe_points:
        kp.interpolation = "BEZIER"
        kp.handle_left_type = kp.handle_right_type = "AUTO_CLAMPED"

# --- 轻微 dolly:与仰角同步,补偿俯视下主体的视觉缩小(不是变焦,是位移)---
for f, m in [(beat(0), 1.0), (beat(1), 1.0), (beat(2), 1.0 - (1 - DOLLY_TOP) * 0.78),
             (beat(3), DOLLY_TOP), (beat(4), DOLLY_TOP), (beat(5), 1.0)]:
    cam.location.y = -CAM_DIST * m
    cam.keyframe_insert("location", index=1, frame=f)
for fc in cam.animation_data.action.fcurves:
    for kp in fc.keyframe_points:
        kp.interpolation = "BEZIER"
        kp.handle_left_type = kp.handle_right_type = "AUTO_CLAMPED"

# --- 相机微呼吸:整段恰好一个周期 -> 循环闭合 (plan.md §3.3) ---
breathe = cam.driver_add("location", 2).driver
breathe.type = "SCRIPTED"
v = breathe.variables.new()
v.name, v.type = "fr", "SINGLE_PROP"
v.targets[0].id_type = "SCENE"
v.targets[0].id = scene
v.targets[0].data_path = "frame_current"
breathe.expression = f"0.055*sin(2*pi*(fr-1)/{args.frames})"

# ---------------------------------------------------------------------------
# 高亮动画:界面自发光对称淡入淡出 / Symmetric emission fade (循环闭合)
# ---------------------------------------------------------------------------
emit_in = MAT_IFACE.node_tree.nodes["Principled BSDF"].inputs["Emission Strength"]
base_in = MAT_IFACE.node_tree.nodes["Principled BSDF"].inputs["Base Color"]
for f, e in [(beat(0), 0.0), (beat(1), 0.0), (beat(2), 0.45),
             (beat(3), 2.3), (beat(4), 2.3), (beat(5), 0.0)]:
    emit_in.default_value = e
    emit_in.keyframe_insert("default_value", frame=f)
for f, c in [(beat(1), C_IFACE_BASE), (beat(3), C_IFACE_HOT),
             (beat(4), C_IFACE_HOT), (beat(5), C_IFACE_BASE)]:
    base_in.default_value = srgb(c)
    base_in.keyframe_insert("default_value", frame=f)

# 3.8-5.0s 的呼吸式辉光(±8%,整段一个周期)
act = MAT_IFACE.node_tree.animation_data.action
for fc in act.fcurves:
    for kp in fc.keyframe_points:
        kp.interpolation = "BEZIER"
        kp.handle_left_type = kp.handle_right_type = "AUTO_CLAMPED"

# ---------------------------------------------------------------------------
# "掀开上叶"动画 / Peel away the upper leaflet during the reveal
# ---------------------------------------------------------------------------
def anim_alpha(mat, keys):
    inp = mat.node_tree.nodes["Principled BSDF"].inputs["Alpha"]
    for f, a in keys:
        inp.default_value = a
        inp.keyframe_insert("default_value", frame=f)
    for fc in mat.node_tree.animation_data.action.fcurves:
        for kp in fc.keyframe_points:
            kp.interpolation = "BEZIER"
            kp.handle_left_type = kp.handle_right_type = "AUTO_CLAMPED"


if args.beads:
    anim_alpha(MAT_HEAD_UP, [(beat(0), 1.0), (beat(1), 1.0), (beat(2), 0.30),
                             (beat(3), 0.06), (beat(4), 0.06), (beat(5), 1.0)])
_slab_amt = vm.node_tree.nodes["Math"].inputs[1]
for f, a in [(beat(0), 1.0), (beat(1), 1.0), (beat(2), 0.88),
             (beat(3), 0.18), (beat(4), 0.18), (beat(5), 1.0)]:
    _slab_amt.default_value = a
    _slab_amt.keyframe_insert("default_value", frame=f)
for fc in vm.node_tree.animation_data.action.fcurves:
    for kp in fc.keyframe_points:
        kp.interpolation = "BEZIER"
        kp.handle_left_type = kp.handle_right_type = "AUTO_CLAMPED"

# ---------------------------------------------------------------------------
# 渲染设置 / Render settings
# ---------------------------------------------------------------------------
scene.render.engine = "CYCLES"
scene.cycles.samples = args.samples if args.samples else (48 if args.preview else 112)
scene.cycles.use_denoising = True
scene.cycles.max_bounces = 8
scene.cycles.volume_bounces = 2
scene.cycles.transparent_max_bounces = 8
scene.cycles.film_exposure = 1.0
scene.view_settings.view_transform = "AgX"      # 关键:不是 Standard
for _look in ("AgX - Medium High Contrast", "AgX - Base Contrast", "None"):
    if _look in scene.view_settings.bl_rna.properties["look"].enum_items.keys():
        scene.view_settings.look = _look
        break

scene.render.resolution_x, scene.render.resolution_y = RES
scene.render.resolution_percentage = 50 if args.preview else 100
scene.render.image_settings.file_format = "PNG"
scene.render.image_settings.color_depth = "16"   # 高位深,后期与编码留余量
scene.render.image_settings.color_mode = "RGBA"
scene.render.film_transparent = False
scene.render.dither_intensity = 1.0
scene.render.filepath = str(OUT_DIR / "frame_")

# GPU(有就用,没有回落 CPU)
prefs = bpy.context.preferences.addons.get("cycles")
if prefs:
    cp = prefs.preferences
    for dev_type in ("OPTIX", "CUDA", "HIP", "NONE"):
        try:
            cp.compute_device_type = dev_type
        except TypeError:
            continue
        cp.get_devices()
        if dev_type != "NONE" and any(d.type == dev_type for d in cp.devices):
            for d in cp.devices:
                d.use = (d.type == dev_type)
            scene.cycles.device = "GPU"
            print(f"[render] GPU backend = {dev_type}")
            break
    else:
        scene.cycles.device = "CPU"
if scene.cycles.device != "GPU":
    print("[render] no GPU backend, using CPU")

# ---------------------------------------------------------------------------
# 合成后期 / Compositor: bloom -> vignette -> grain  (plan.md §3.4)
# ---------------------------------------------------------------------------
scene.use_nodes = True
cnt = scene.node_tree
cnt.nodes.clear()
rl = cnt.nodes.new("CompositorNodeRLayers")
glare = cnt.nodes.new("CompositorNodeGlare")
glare.glare_type = "BLOOM" if "BLOOM" in glare.bl_rna.properties["glare_type"].enum_items.keys() else "FOG_GLOW"
glare.quality = "HIGH"
glare.mix = -0.85          # 克制:只让最亮的自发光溢出
glare.threshold = 0.92
if hasattr(glare, "size"):
    glare.size = 7

# 暗角 / vignette
ell = cnt.nodes.new("CompositorNodeEllipseMask")
ell.width, ell.height = 0.96, 0.96
ell.mask_type = "ADD"
blur = cnt.nodes.new("CompositorNodeBlur")
blur.filter_type = "GAUSS"
blur.size_x = blur.size_y = 220
blur.use_relative = False
vmix = cnt.nodes.new("CompositorNodeMixRGB")
vmix.blend_type = "MULTIPLY"
vmix.inputs["Fac"].default_value = 0.10

# 胶片颗粒(打散深色渐变的色带 —— 技术必需,不只是风格)
tex = bpy.data.textures.new("grain", type="NOISE")
tnode = cnt.nodes.new("CompositorNodeTexture")
tnode.texture = tex
gmix = cnt.nodes.new("CompositorNodeMixRGB")
gmix.blend_type = "ADD"
gmix.inputs["Fac"].default_value = 0.018
comp = cnt.nodes.new("CompositorNodeComposite")

cnt.links.new(rl.outputs["Image"], glare.inputs["Image"])
cnt.links.new(glare.outputs["Image"], vmix.inputs[1])
cnt.links.new(ell.outputs["Mask"], blur.inputs["Image"])
cnt.links.new(blur.outputs["Image"], vmix.inputs[2])
cnt.links.new(vmix.outputs["Image"], gmix.inputs[1])
cnt.links.new(tnode.outputs["Value"], gmix.inputs[2])
cnt.links.new(gmix.outputs["Image"], comp.inputs["Image"])

# ---------------------------------------------------------------------------
if args.save_blend:
    bpy.ops.wm.save_as_mainfile(filepath=str(Path(args.save_blend).resolve()))
    print(f"[out] saved {args.save_blend}")

print(f"[scene] aspect={args.aspect} res={RES} frames={args.frames} "
      f"elev={ELEV_LOW}->{ELEV_HIGH} fstop={DOF_FSTOP} samples={scene.cycles.samples}")

if args.preview:
    scene.frame_set(args.preview_frame)
    scene.render.filepath = str(OUT_DIR / f"preview_f{args.preview_frame:04d}")
    scene.render.image_settings.color_depth = "8"
    bpy.ops.render.render(write_still=True)
    print(f"[out] {scene.render.filepath}.png")
