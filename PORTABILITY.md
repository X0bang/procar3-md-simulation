# 项目可移植性约定 / Project Portability Convention

本项目不再在任何脚本/notebook里硬编码绝对路径。`proCAR3_v1/`这个文件夹可以被复制到任何位置，
下面的脚本/notebook都应该能不做任何修改直接运行。

This project no longer hardcodes absolute paths anywhere. The `proCAR3_v1/` folder can be copied to any
location, and everything under it should run unmodified.

## 机制：标记文件 + 向上逐级查找 / Mechanism: sentinel marker + walk-up-parents

项目根目录下有一个空文件`.procar3-root`。任何脚本/notebook，从自己所在的目录开始，一层层往上找，
第一个包含这个标记文件的目录，就是项目根目录`PROJECT_ROOT`。

## Python（脚本 + notebook 通用）

**脚本(.py)**，用`Path(__file__)`定位自己：
```python
from pathlib import Path

def _find_project_root(start: Path) -> Path:
    for p in [start, *start.parents]:
        if (p / ".procar3-root").exists():
            return p
    raise RuntimeError("Could not locate proCAR3_v1 project root (.procar3-root marker not found)")

PROJECT_ROOT = _find_project_root(Path(__file__).resolve().parent)
```

**notebook(.ipynb)**，用`Path.cwd()`定位自己（已经实测确认：`jupyter nbconvert --execute`执行时，
kernel的工作目录会被自动设成notebook文件自己所在的目录，不是发起命令时所在的目录，所以这个假设是可靠的）：
```python
from pathlib import Path

def _find_project_root(start: Path) -> Path:
    for p in [start, *start.parents]:
        if (p / ".procar3-root").exists():
            return p
    raise RuntimeError("Could not locate proCAR3_v1 project root (.procar3-root marker not found)")

PROJECT_ROOT = _find_project_root(Path.cwd().resolve())
```

拿到`PROJECT_ROOT`之后，所有路径都从这里往下拼，比如：
```python
TRIMER_DIR = PROJECT_ROOT / "01-md_stimulation" / "trimer1"
GMX_BIN = "/stornext/System/data/software/rhel/9/base/structbio/gromacs/2024.2_CUDA12.4/bin/gmx"  # 这个是集群软件安装路径,不是项目内路径,不用改
```
（注意：GROMACS/AlphaFold等**集群共享软件**的安装路径，比如`GMX_BIN`、`/vast/projects/alphafold/...`，
这些不属于本项目、不会跟着`proCAR3_v1`一起搬家，**保持绝对路径不变，不要往`PROJECT_ROOT`上改**——只处理
指向`proCAR3_v1`项目内部文件的路径。）

## Shell / SLURM 脚本

```bash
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
```

SLURM脚本里`#SBATCH -o/-e`这种日志路径，也要用`PROJECT_ROOT`拼，不能写死绝对路径。

## GROMACS拓扑文件(.top等)

已经是相对路径了（比如`#include "toppar/POPC.itp"`），不用改——GROMACS本身就是相对于文件自己所在目录解析
`#include`，只要`toppar/`跟`.top`文件放在一起，天然就是可移植的。

## 不要改的東西

- `/stornext/...`、`/vast/projects/alphafold/...`等**集群共享软件/数据库**路径——这些不是项目内容，不会跟着`proCAR3_v1`一起搬家，保持原样
- 其他Claude Code session自己的`.claude/`目录（比如`02-umbrella_sampling/.claude/`、`03-CG-MD/.claude/`）——不属于这次任务范围，不要动

## 老路径 → 新引用方式对照

| 老的硬编码绝对路径 | 现在应该写成 |
|---|---|
| `/vast/home/users/zhang.boy/project/proCAR3_v1/01-md_stimulation/...` | `PROJECT_ROOT / "01-md_stimulation" / ...` |
| `/vast/home/users/zhang.boy/project/proCAR3_v1/CHARRM-GUI-v2/...` | `PROJECT_ROOT / "CHARRM-GUI-v2" / ...` |
| `/vast/home/users/zhang.boy/project/proCAR3_v1/01-md_stimulation/umbrella_sampling/...` | `PROJECT_ROOT / "02-umbrella_sampling" / ...` （注意目录改名了） |
| `/vast/home/users/zhang.boy/project/proCAR3_v1/01-md_stimulation/CG-MD/...` | `PROJECT_ROOT / "03-CG-MD" / ...` （注意目录改名了） |
| `/vast/home/users/zhang.boy/project/proCAR3_v1/01-md_stimulation/umbrella_sampling-single-helix/...` | `PROJECT_ROOT / "04-umbrella_sampling-single-helix" / ...` （注意目录改名了） |
| `/vast/scratch/users/zhang.boy/umbrella_sampling/...` | `PROJECT_ROOT / "02-umbrella_sampling" / ...` |
| `/vast/scratch/users/zhang.boy/umbrella_sampling-single-helix/...` | `PROJECT_ROOT / "04-umbrella_sampling-single-helix" / ...` |
