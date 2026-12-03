# DNA Workflow MCP 接口使用指南

`dna_workflow` 同时支持**人类 Web 工作台**（[launch_gui.ps1](launch_gui.ps1) / `Start DNA Workflow.cmd`）与 **AI MCP（Model Context Protocol）标准 stdio 接口**（[mcp_server.py](mcp_server.py)）。两者底层共用同一套 `gui_server.App` 状态机、参数校验与 WSL `AmberTools / GROMACS 2025.4` 执行后端，保证人工建单与 AI 批量建单结果完全等价、格式 100% 互通（AI 建好的任务目录可直接用浏览器工作台打开查看和回传核验）。

---

## 1. 客户端接入配置（MCP JSON）

零第三方依赖，直接使用工作台 Python 运行时启动：

- **新部署用户（执行 `install.ps1` 后）**：

```json
{
  "mcpServers": {
    "dna-workflow": {
      "command": "<项目根目录>\\.venv\\Scripts\\python.exe",
      "args": [
        "-u",
        "<项目根目录>\\dna_workflow\\mcp_server.py"
      ]
    }
  }
}
```

- **本机历史环境兼容路径**（运行 `install.ps1` 时也会自动打印对应的本机完整 JSON）：

```json
{
  "mcpServers": {
    "dna-workflow": {
      "command": "D:\\data\\DNA DoS\\workflow_runtime\\Scripts\\python.exe",
      "args": [
        "-u",
        "D:\\data\\obsidian\\computation\\05 Code\\dna_workflow\\mcp_server.py"
      ]
    }
  }
}
```

---

## 2. 提供的 MCP 工具（Tools）与资源（Resources）

### 2.1 工具列表

| 工具名称 | 核心作用 | 典型用途 |
|---|---|---|
| `dna_list_modified_bases` | 查询已入库修饰碱基（8 种）、`terminal_linkers`（`TH6`）、力场/水模型与默认参数 | 启动建单前自动检索 `parent_base` 与 `production_MD_approved` 状态 |
| `dna_check_environment` | 校验 WSL 发行版、`gmx` 与 `AmberTools (tleap + ParmEd + OL21 + OPC)` | 批量建单前一次环境体检 |
| `dna_inspect_job` | 打开指定任务目录，读取 `stages`、`md_stages`、`artifacts` 与轨迹状态 | AI 自动巡检回传缺失文件或确认阶段状态 |
| `dna_create_job` | 创建单个 DNA 任务目录（默认 `ol21_opc` + `hmr_4fs` + `K+` + `0.15 M` + `300 K`） | 单序列建单 |
| `dna_run_stage` | 同步执行任意无头工作台动作（`topology`、`solvate`、`prepare_em/nvt/npt/md`、`verify_*`、`handoff`、`cluster`、`gaussian`、`orca`、`dos_*`） | 推进单步计算或自动核验超算回传结果 |
| `dna_prepare_until_em` | 幂等执行单条全流程：`create_job`（或打开已有任务）→ `topology` → `solvate` → `prepare_em`，产出 `em.tpr` | 单条一键准备上传超算 |
| `dna_batch_prepare_em` | 批量对多条序列依次执行 `dna_prepare_until_em`，并写出 `batch_manifest.json` 总清单 | 一次生成整批（如 12 条 9 bp）`em.tpr` 作业包 |

> 注：纯本地桌面弹窗动作（`open_folder`、`open_vmd`、`open_tk`、`dos_open`）在无头 MCP 模式下显式禁用，避免误弹出 GUI 窗口。

### 2.2 资源列表

- `dna://modified-bases`：修饰碱基库与 `terminal_linkers` 元数据 JSON
- `dna://defaults`：工作台默认模拟与环境参数 JSON

---

## 3. 批量调用示例（`dna_batch_prepare_em`）

```json
{
  "base_dir": "D:\\data\\DNA DoS\\computation\\DNA9bp_adducts_20261203",
  "defaults": {
    "mode": "duplex",
    "md_model": "ol21_opc",
    "md_integration": "hmr_4fs",
    "salt_cation": "K+",
    "temperature": 300.0,
    "salt": 0.15,
    "padding": 1.5,
    "box_type": "octahedron"
  },
  "jobs": [
    {"name": "01_WT-G-Isol", "sequence": "GCTTGAACG", "modifications": [], "seed": 2026120301},
    {
      "name": "04_M1-oxo8dG-C",
      "sequence": "GCTTGAACG",
      "modifications": [{"chain": "A", "position": 5, "base": "oxo8dG"}],
      "seed": 2026120304
    }
  ]
}
```
