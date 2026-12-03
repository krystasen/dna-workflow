# DNA Workflow Workbench (`dna-workflow`)

一个集成了 **AMBER OL21/OPC DNA 力场建模、修饰碱基拓扑库、GROMACS/WSL 自动化准备与核验、AI MCP 标准接口** 以及 **Gaussian/ORCA 二维态密度（2D-DoS）与 NEGF 输运分析** 的本地工作台。

- **给科研人员（Web GUI）**：浏览器可视化创建 1D/2D DNA、修饰碱基体系，本地一键编译 `.tpr`，导出超算 `mdrun` 并严格校验回传结果，支持 VMD 轨迹聚类与 Gaussian/ORCA 输入生成。
- **给 AI Agent（MCP Stdio）**：通过 [dna_workflow/mcp_server.py](../dna_workflow/mcp_server.py) 与人类 GUI 共用同一核心后端，支持 AI 批量序列建单、环境体检、推进至 `em.tpr` 以及状态巡检。

---

## 快速部署（Quick Start）

### 方式一：直接下载打包好的 Release（推荐）
1. 前往本仓库右侧 [**Releases**](https://github.com/krystasen/dna-workflow/releases) 页面，下载最新 `dna-workflow-v2.1.0-portable.zip` 并解压到本地目录（或执行 `git clone https://github.com/krystasen/dna-workflow.git`）。
2. 在 Windows PowerShell 中进入解压目录，执行一键安装脚本：
   ```powershell
   powershell -ExecutionPolicy Bypass -File .\install.ps1
   ```
   > 仅需建模与 MD 工作台（暂不需要本地 DoS 数值分析）可加参数 `-SkipDoS`。
   > 脚本会自动创建 `.venv`、安装 `openbabel-wheel`（以及可选的 `numpy`/`scipy`/`matplotlib`）、探测本机 WSL2 / GROMACS / VMD 路径写入 `dna_workflow/config.local.json`，并运行冒烟测试。

3. **在 WSL2（Ubuntu）中配置 GROMACS 与 AmberTools OL21 环境**（用于生成水合拓扑与 `.tpr`）：
   ```bash
   # 在 WSL Ubuntu 终端中进入同一项目目录（如 /mnt/d/path/to/dna-workflow）
   bash setup_wsl.sh
   ```
   然后重新运行一次 Windows 下的 `.\install.ps1`（或编辑 `dna_workflow/config.local.json`）让工作台识别 WSL 路径。

4. **启动工作台**：
   - **Web GUI**：双击 `dna_workflow/Start DNA Workflow.cmd`，或运行：
     ```powershell
     powershell -ExecutionPolicy Bypass -File .\dna_workflow\launch_gui.ps1
     ```
   - **AI MCP 客户端配置**（粘贴到支持 MCP stdio 的客户端配置中，`install.ps1` 会自动打印带真实路径的完整 JSON）：
     ```json
     {
       "mcpServers": {
         "dna-workflow": {
           "command": "<解压目录>\\.venv\\Scripts\\python.exe",
           "args": ["-u", "<解压目录>\\dna_workflow\\mcp_server.py"]
         }
       }
     }
     ```
     详细工具说明见 [dna_workflow/MCP_GUIDE.md](../dna_workflow/MCP_GUIDE.md)。

---

## 修饰 DNA 拓扑库（OL21 + OPC，v2026-12-03）

位于 `modified_base_library/`，所有条目均提供 `OL21` 兼容的四模板（内部 / 5′-OH / 3′-OH / 孤立核苷 `.lib` + `.frcmod`），并全部通过 AMBER vs GROMACS 单点能量一致（`< 0.1 kJ/mol`）、糖手性保真、OPC 水盒与 **9 组分全库零冲突共存验证**：

| 条目 ID | 化学名称 | 模板码 | 电荷（内部残基） | 状态 (`production_MD_approved`) | 参数说明 |
| :--- | :--- | :--- | :---: | :---: | :--- |
| `O6MeG` | O6-甲基鸟嘌呤 | `OG6/5/3/N` | `-1 e` | **`true`** | 2 构象 RESP + QM `O6` 扭转校准 + `χ` 审计 |
| `oxo8dG` | 8-氧代鸟嘌呤 | `XG6/5/3/N` | `-1 e` | **`true`** | 独立 `K8` 类型 + QM *anti/syn* `χ` 扭转校准 |
| `m6dA` | N6-甲基腺嘌呤 | `MA6/5/3/N` | `-1 e` | **`true`** | 2 构象 RESP + QM `N6-CH3` 扭转校准 + `dA` 对照 |
| `hm5dC` | 5-羟甲基胞嘧啶 | `HC6/5/3/N` | `-1 e` | **`true`** | 修复 `HM1/HM2` 等价 + QM `C5-CH2OH` 扭转校准 |
| `O6CMdG` | O6-羧甲基鸟嘌呤（羧酸根） | `CG6/5/3/N` | **`-2 e`** | **`true`** | 修复 `HM1/HM2` 等价 + 阴离子 ESP 审计 + QM `CA-OS-CT-C` 四阶校准 |
| `TH6` | 3′-硫醇己基接头（端基） | `TH6` | `-0.6921 e` | **`true`** | 2 构象真实 HF/6-31G(d) MK RESP（位于 `terminal_linkers`） |
| `m5dC` / `Cl5dC` / `dI` | 5-甲基 / 5-氯胞嘧啶 / 脱氧肌苷 | `MC*/LC*/DI*` | `-1 e` | `false` (`ready`) | 真实 RESP 与 OL21 技术验证通过，沿用母体环参数 |

---

## 环境变量与本地配置覆盖

所有硬件/软件路径均由 [dna_workflow/runtime_config.py](../dna_workflow/runtime_config.py) 统一解析，按优先级 **环境变量 > `dna_workflow/config.local.json` > 本地 `.venv` > 传统默认路径** 查找：

- `DNA_WORKFLOW_PYTHON`：主工作台 Python（需含 `openbabel-wheel`）
- `DNA_DOS_PYTHON`：2D-DoS 计算 Python（需含 `numpy`, `scipy`, `matplotlib`）
- `DNA_WORKFLOW_WSL_DISTRO`：WSL 发行版名称（默认 `Ubuntu-24.04`）
- `DNA_WORKFLOW_GMX`：WSL 内 `gmx` / `gmx_mpi` 路径
- `DNA_WORKFLOW_AMBER_ENV`：WSL 内 AmberTools/ParmEd Conda 环境路径（默认 `~/.local/share/dna-amber/env`）
- `DNA_WORKFLOW_VMD`：本地 VMD 可执行文件路径（可选，仅用于轨迹可视化与聚类）

---

## 仓库目录结构

```text
.
├── .github/README.md           # GitHub 首页与发行说明（打包时同步为根 README.md）
├── pyproject.toml              # PEP 621 项目元数据
├── requirements-workflow.txt   # 工作台基础依赖 (openbabel-wheel)
├── requirements-dos.txt        # DoS 分析依赖 (numpy, scipy, matplotlib)
├── install.ps1                 # Windows 一键部署脚本
├── setup_wsl.sh                # WSL2 Ubuntu AmberTools + GROMACS 环境脚本
├── package_release.py          # 便携压缩包与 SHA256 构建脚本
├── dna_workflow/               # Web GUI、MCP 服务端、OL21/OPC 与测试集
├── modified_base_library/      # 8 种修饰碱基 + TH6 接头拓扑与 QM 校准档案
├── dna_dos_v2.py               # Gaussian V2 局域化 2D-DoS 主流程
├── orca_dos_v2.py              # ORCA 6.0.1 V2 适配器
├── spurious30_v2.py            # SPURIOUS30 V2 伪态剔除与退相干透射核心
└── plot_dna_dos_v2.py          # 2D-DoS 与对比出图脚本
```
