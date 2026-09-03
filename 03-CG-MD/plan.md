# 粗粒化MD(CG-MD)自发组装模拟 — 现状与计划

## 背景

跟`umbrella_sampling/plan.md`是同一个问题的两种方法：proCAR的T1-T4四个跨膜三聚体变体，装配好之后MD显示packing大多没问题（T4例外），ΔG插入效率T2最差——但都没有直接测过"三条已经各自插入膜的螺旋，从分开状态自己组装到一起有多容易"这件事。

**跟伞形采样的关系**：**伞形采样是当前优先推荐、正在做的方法**（复用现有GROMACS原子级体系，零新增基础设施，结果能跟ΔG直接比较）。CG-MD是**补充/次优先**方法——不预设反应坐标，直接观测组装的动力学过程（能不能自发组装、多快），但需要搭一套目前项目里完全没用过的新工具链，且CG力场对精确堆积细节（比如T1的Gly-zipper）建模较粗。等伞形采样有了初步结果，或者需要动力学/概率信息时再启动这个。

## 方法：MARTINI粗粒化力场 + 自发组装模拟

1. 用`martinize2`（Python包`vermouth`提供）把每个体系的单体atomistic结构转成MARTINI CG表示：
   - 二级结构：对`infile/T{n}/monomer.pdb`跑DSSP，得到螺旋标注喂给`martinize2`（这段设计的短肽没有PDB数据库条目，必须手动提供二级结构）
   - **弹性网络只能加在单条链内部，绝对不能跨三条链加**——跨链加弹性网络等于人为把三条链焊死，组装与否就不是靠真实物理力算出来的了
   - 末端要加中性帽子（乙酰化/酰胺化），避免单独模拟这段短肽时N端/C端带上真实全长蛋白里不存在的+1/-1电荷
2. 用`insane.py`搭CG膜体系：把3个CG单体拷贝**摆得离得很远**(>5-6nm)放进一个足够大的CG脂双层里（面内尺寸建议15-20nm见方，需要留够周期性镜像间距），脂质种类要对应CHARMM-GUI原子级建模用的配方(`input.config.dat`里查)。
3. 跑CG-MD（复用现有的`gromacs/2024.2_CUDA12.4`，MARTINI只是力场参数，不需要专门编译的GROMACS）：每个体系多个独立重复（不同起始朝向/间距，比如5-10个重复），单次跑到几十微秒（CG比全原子快得多，同样GPU时间能跑出更长的有效时间尺度）。
4. 分析：逐帧算链间最短距离（跟`interface_contact_dynamics.py`思路一致），统计每个重复有没有在模拟时间内自发组装成三聚体、平均要多久(first-passage time)、组装概率；把CG自发组装出来的界面跟静态原子级模型（`static_interface_contacts.py`的结果）比对，看是否一致。

## 现在的目录结构（阶段式，已搭好骨架）

按**步骤**分目录：每个 `0N_` 步骤自包含（该步的脚本 + 四变体产物 + 该步日志都在里面），
取代了早期按类型切分的 `script/outfile/log/analysis`。变体 `T1–T4` 作为每步内部子目录横切，
重复 `rep01–rep05` 只在生产步出现。

```
CG-MD/
  infile/T{1..4}/          【只读输入】软链接，保持不动:
    monomer.pdb              → CHARMM-GUI proa.pdb，martinize2 的输入
    trimer_static.pdb        → 完整三聚体静态装配(界面验伪基准，跟静态界面分析同源)
  00_forcefield/           MARTINI 3 力场文件(itp/mapping)，后续各步共用，下载一次
  01_martinize/            步骤1: 单体 → CG(DSSP + 中性帽 + 链内弹性网络)
    run_martinize.sh, T{1..4}/{monomer_cg.pdb,monomer_cg.itp,dssp.out,martinize.log}
  02_build/                步骤2: 放3拷贝 + insane 建膜 + 周期镜像自检
    build_system.py, T{1..4}/{system.gro,topol.top,index.ndx,build_check.log}
  03_equilibration/        步骤3: 能量最小化 + 平衡
    mdp/{em,eq}.mdp, run_equil.sh, T{1..4}/
  04_production/           步骤4: 生产 MD(5重复 × 20µs)
    mdp/prod.mdp, submit.slurm, T{1..4}/rep{01..05}/{prod.tpr,xtc,cpt,gro}
  05_analysis/             步骤5: 组装分析
    assembly_analysis.py, lib/, T{1..4}/, summary/(跨变体汇总，与US并列)
```

## 已敲定的方法学决定（实施依据）

- **组装判据**：三条链**BB 骨架珠两两最短距离** + 阈值 + **持续时间**（连续维持才算稳定组装，
  排除偶然擦碰）。目标态**分级统计**：二聚体中间态 → 三聚体。
- **界面比对当验伪**：不止看"组装没组装"，必看自组装界面是否复现 `static_interface_contacts.py`
  的设计界面 —— 用来剔除 MARTINI 蛋白-蛋白"过黏"导致的非特异聚集假阳性。
- **膜**：对称双层，两叶均 POPC:POPE:POPS ≈ **45:38:16**（照搬原子级 `[ molecules ]` 的 25:21:9），
  无胆固醇，0.15 M NaCl。
- **远间距放置 + 周期镜像**：方形盒 **20×20 nm**，三拷贝等边三角形、质心居中、**边长 d=8 nm**
  （d < L/2=10 → 真实质心距即最小镜像距离，最近镜像 ≥12 nm）；螺旋表面间距 ≈6 nm。
  `build_system.py` 结尾**强制自检**两两最小镜像质心距 ≥7.5 nm 且近似相等，否则报错。
  5 个重复靠**变三条链绕膜法向的初始方位角**产生（几何不变，才是受控独立重复）。
- **弹性网络**：对**单条 monomer** martinize（从构造上保证 EN 只在链内、绝不跨链）；
  `-elastic -ef 500 -el 0.5 -eu 0.9`（比默认 700 略软，给界面 packing 自由度）；
  T1 平衡后看单链螺旋 RMSD 决定是否回调。
- **刚性键软化(必做)**：martinize2 把环/侧链刚性连接写成 k=1e6 *bond*(振动周期~30 fs)→ dt≥15 fs
  必炸。`01_martinize/fix_stiff_bonds.py` 把它们软化到 **k=1e5**(周期~90 fs,涨落~0.005 nm,实质仍刚
  性)。转成 constraints 反而把主链约束耦合搞崩,弃用。
- **生产步长 = 8 fs**(不是 10/20)。实测:20 fs ~20 ps 崩(主链约束)、15 fs ~150 ps 崩、10 fs 平衡没事
  但长生产里个别 replica 随机 LJ 硬碰撞崩、**8 fs 把最爱崩的构型跑干净**。10 fs 慢换来的可靠性不值。
- **生产规模(实际起步)**:先跑 **T2(ΔG 最差)+ T3(最好)两个极端,各 3 重复 × 先到 10 µs**——直接
  验伪"方法有没有区分力"。看到组装信号/长时稳定后再决定是否铺全量、是否续到 20 µs
  (`gmx convert-tpr -nsteps` 从检查点无缝续)。重复靠 `RandomState(seed=rep)` 的初始方位角(+随机初速)
  独立化。
- **算力/排队**:集群只有 A100(6)/A30(28)/P100(20),**无 H100**;卡型对速度几乎无影响(~2000–2870
  ns/day,小体系 CPU-update 受限),**一卡塞多条聚合不升反降**——一卡一条、靠多卡并行。GROMACS 用
  reaction-field 故 **不能 `-pme gpu`**,且必须 **`-update cpu`**(GPU-resident update 会死锁)。用
  **`--qos=bonus`** 突破 8 卡上限但会被抢占(REQUEUE);`04_production/run_prod.slurm` 用
  `--requeue`+`-cpt 3`+`-cpi`+自我续投(保留卡型)兜住抢占/墙钟/崩溃,A30 满由监控自动转 P100。

## 需要先装好的工具链（集群上目前没有，需要pip安装）

- `pip install vermouth`（提供`martinize2`，PyPI上有0.15.0版本，计算节点能联网装）
- `pip install insane`（PyPI上有1.2.0版本）
- MARTINI3官方力场参数文件（itp/mapping文件，从GitHub的Martini3官方仓库拉取，cgmartini.nl和github.com都能访问）
- 建议装进一个新的conda环境（或者加进现有的`md_env`），跟`static_interface_contacts.py`等脚本用的是同一个Python生态，方便复用MDAnalysis做后续分析

## 进度（截至当前）

- ✅ **工具链**：`martini_env`(vermouth 0.15 + insane 1.2 + MARTINI3 力场,`00_forcefield/`);分析仍用 `md_env`。
- ✅ **01_martinize**：四变体全转好(单螺旋、中性帽、链内 EN、`fix_stiff_bonds` 软化)。`run_martinize.sh` 可重跑。
- ✅ **02_build**：`build_system.py`(PCA 对齐 + 三角形放置 + insane `-center` + genion 中和 + 镜像自检)。
- ✅ **03_equilibration**：EM→5→10→10 fs 平衡阶梯,`run_equil.slurm`;产出 `eq3.{gro,cpt}`。
- 🔄 **04_production（进行中）**：T2/T3 × 3 重复,8 fs,目标先 10 µs,A30+bonus(`run_prod.slurm`,自动续跑
  +抢占重排+A30 满转 P100);`monitor.sh` + 定时任务每 2 h 巡检。
- ✅ **05_analysis（代码就位,生产未完先跑了首轮）**：核心库 `lib/cg_assembly.py`(链间 BB 珠最小镜像
  距离 → 阈值+持续时间判据 → dimer/trimer 分级 + first-passage;逐残基自组装界面占据率;镜像
  `static_interface_contacts.py` 的设计界面 + 验伪指标 recovery/precision/jaccard)。三个 notebook
  `T2/T3_assembly_analysis.ipynb` + `summary/assembly_summary.ipynb`(由 `_make_notebooks.py` 生成),
  外加无头 CLI `assembly_analysis.py`(cron 友好,与 notebook 同判据)。均在 `md_env` kernel 跑通。
  首轮(T2~93%/T3~78%)结果:**T2(最差 ΔG)2/3 组装成三聚体、界面 recovery 0.63/precision 0.92
  (复现设计界面、非过黏);T3(最好 ΔG)3/3 仍单体**——方法已显示区分力(注:T3 未到 10 µs,属初步)。
  待生产到点重跑,再定是否铺 T1/T4、续到 20 µs。结果汇总在 `05_analysis/summary/`,与 `umbrella_sampling` 并列。

> 更细的操作要点(硬件坑、mdrun 参数、bonus QOS 续跑机制)见 `CLAUDE.md`。

## 参考

- `umbrella_sampling/plan.md`——同一个问题的优先方法，两者的结果最终要放一起比较
- `analysis_common/analysis-method.md`、`analysis_common/results.md`——已完成分析的方法记录和结论
