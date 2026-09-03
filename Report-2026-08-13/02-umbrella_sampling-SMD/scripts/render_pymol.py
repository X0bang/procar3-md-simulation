# PyMOL 3D render: T1 trimer cartoon + lateral pull arrow + umbrella windows.
# run: pymol -cq render_pymol.py
from pymol import cmd, cgo
import os, math

SP="/tmp/claude-6757/-vast-projects-callab-procar-boyue-proCAR3-v1-02-umbrella-sampling/b12d9aa3-1a81-4a7c-9245-5df5796e3227/scratchpad"
OUT="/vast/projects/callab_procar_boyue/proCAR3_v1/Report-2026-07-30/02-umbrella_sampling-SMD/images/fig0b_schematic_3d.png"

comA=comBC=udir=None; zmid=0.0; wins=[]
for l in open(os.path.join(SP,"coords.txt")):
    p=l.split()
    if p[0]=="comA": comA=[float(x) for x in p[1:4]]
    elif p[0]=="comBC": comBC=[float(x) for x in p[1:4]]
    elif p[0]=="udir": udir=[float(p[1]),float(p[2])]
    elif p[0]=="zmid": zmid=float(p[1])
    elif p[0]=="win": wins.append([float(x) for x in p[1:4]])
perp=[-udir[1],udir[0]]

cmd.load(os.path.join(SP,"protein_T1.pdb"),"prot")
cmd.hide("everything")
cmd.dss("prot")
cmd.show("cartoon","prot")
cmd.color("0x2878B5","chain A")
cmd.color("0xF8AC8C","chain B")
cmd.color("0x9AC9DB","chain C")
cmd.bg_color("white")
cmd.set("ray_opaque_background",1)
cmd.set("ray_shadows",0)
cmd.set("ambient",0.45)
cmd.set("cartoon_fancy_helices",1)
cmd.set("cartoon_transparency",0.0)

# ---- membrane leaflets: two translucent horizontal slabs (z = const) ----
ext=cmd.get_extent("prot")
xa=min(ext[0][0],comBC[0])-12; xb=max(ext[1][0],wins[-1][0])+12
ya=min(ext[0][1],comBC[1])-12; yb=max(ext[1][1],wins[-1][1])+12
for zoff in (18,-18):
    z=zmid+zoff
    plane=[cgo.BEGIN,cgo.TRIANGLE_STRIP,cgo.COLOR,0.80,0.82,0.85,
           cgo.VERTEX,xa,ya,z,cgo.VERTEX,xb,ya,z,cgo.VERTEX,xa,yb,z,cgo.VERTEX,xb,yb,z,cgo.END]
    nm=f"leaflet_{'up' if zoff>0 else 'lo'}"; cmd.load_cgo(plane,nm); cmd.set("cgo_transparency",0.55,nm)

# ---- umbrella windows: translucent blue spheres marching outward ----
obj=[]
for (x,y,z) in wins:
    obj += [cgo.COLOR,0.16,0.47,0.71, cgo.SPHERE,x,y,z,4.2]
cmd.load_cgo(obj,"windows"); cmd.set("cgo_transparency",0.30,"windows")

# ---- pull arrow: lifted above the sphere row (along perp) so the two read separately ----
off=24.0
dist=math.hypot(wins[-1][0]-comBC[0],wins[-1][1]-comBC[1])
s=[comBC[0]+udir[0]*8 +perp[0]*off, comBC[1]+udir[1]*8 +perp[1]*off, zmid]
e=[comBC[0]+udir[0]*(dist-6)+perp[0]*off, comBC[1]+udir[1]*(dist-6)+perp[1]*off, zmid]
tip=[e[0]+udir[0]*10, e[1]+udir[1]*10, zmid]
col=[0.78,0.14,0.14]
arrow=[cgo.CYLINDER,s[0],s[1],s[2],e[0],e[1],e[2],1.4,*col,*col,
       cgo.CONE,e[0],e[1],e[2],tip[0],tip[1],tip[2],3.6,0.0,*col,*col,1.0,1.0]
cmd.load_cgo(arrow,"pull")

# ---- text labels via pseudoatoms (placed in world coords) ----
def lbl(name,xyz,text,color):
    cmd.pseudoatom(name,pos=[float(xyz[0]),float(xyz[1]),float(xyz[2])],label=text)
    cmd.set("label_color",color,name); cmd.hide("nonbonded",name)
cmd.set("label_size",20); cmd.set("label_font_id",7)
mw=wins[len(wins)//2]
lbl("l_A",[comA[0]-udir[0]*6,comA[1]-udir[1]*6,zmid+48],"chain A, pulled","0x2878B5")
lbl("l_BC",[comBC[0]-udir[0]*4,comBC[1]-udir[1]*4,zmid-48],"B + C held dimer","0x7a5230")
lbl("l_pull",[mw[0]+perp[0]*off,mw[1]+perp[1]*off,zmid+16],"SMD pull direction","0xC82423")
lbl("l_win",[mw[0],mw[1],zmid-24],"29 umbrella windows","0x2878B5")

# ---- camera: pull axis -> screen horizontal, then tilt down onto bilayer ----
rotz=-math.degrees(math.atan2(udir[1],udir[0]))   # bring pull axis to world +x (screen right)
cmd.reset()
cmd.turn("z",rotz)
cmd.turn("x",-64)       # pitch down about the (now horizontal) pull axis; z -> vertical
cmd.zoom("all",9)
cmd.ray(2000,1400)
cmd.png(OUT,dpi=150)
print("rendered",OUT)
