"""Zero-dependency MCP (Model Context Protocol) stdio server for the DNA workflow.

Shares gui_server.App with the human Web GUI so AI agents and human users obey
the exact same validation rules, AmberTools/GROMACS gates, and file contracts.
"""
from __future__ import annotations

import json
from pathlib import Path
import sys
import time
from typing import Any, Callable

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from dna_workflow import MD_INTEGRATIONS, MD_MODELS  # noqa: E402
from gui_server import ALLOWED_ACTIONS, APIError, App, DEFAULTS  # noqa: E402
from modified_bases import available_bases, library_root  # noqa: E402

SUPPORTED_PROTOCOL_VERSIONS = ("2025-06-18", "2025-03-26", "2024-11-05")
DESKTOP_ONLY_ACTIONS = {"open_folder", "open_vmd", "open_tk", "dos_open"}
HEADLESS_ACTIONS = sorted(ALLOWED_ACTIONS - DESKTOP_ONLY_ACTIONS)

JOB_CREATE_DEFAULTS: dict[str, Any] = {
    "mode": "duplex",
    "md_model": "ol21_opc",
    "md_integration": "hmr_4fs",
    "salt_cation": "K+",
    "temperature": 300.0,
    "salt": 0.15,
    "nvt_ps": 100.0,
    "npt_ps": 1000.0,
    "md_ns": 100.0,
    "xtc_ps": 10.0,
    "padding": 1.5,
    "box_type": "octahedron",
    "seed": 20261203,
}

TOOL_DEFINITIONS: list[dict[str, Any]] = [
    {
        "name": "dna_list_modified_bases",
        "description": "List available modified DNA bases, terminal linkers (e.g. TH6), supported force-field/water models, integration modes, and workbench defaults.",
        "inputSchema": {
            "type": "object",
            "properties": {},
            "additionalProperties": False,
        },
    },
    {
        "name": "dna_check_environment",
        "description": "Verify WSL distribution, GROMACS executable, and (for OL21/OL24) AmberTools tleap + ParmEd OPC readiness.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "md_model": {"type": "string", "enum": list(MD_MODELS), "default": "ol21_opc"},
                "distribution": {"type": "string"},
                "gmx": {"type": "string"},
                "amber_python": {"type": "string"},
                "amber_tleap": {"type": "string"},
            },
            "additionalProperties": False,
        },
    },
    {
        "name": "dna_inspect_job",
        "description": "Open an existing DNA workflow job directory and inspect its config, stages, md_stages, artifacts, and trajectory state.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "job_path": {"type": "string", "description": "Directory containing workflow.json."},
            },
            "required": ["job_path"],
            "additionalProperties": False,
        },
    },
    {
        "name": "dna_create_job",
        "description": "Create a new DNA MD job directory using workbench validation and defaults (OL21 + OPC + HMR 4 fs + 0.15 M KCl at 300 K).",
        "inputSchema": {
            "type": "object",
            "properties": {
                "sequence": {"type": "string", "description": "Primary strand 5'->3' using canonical A/C/G/T letters."},
                "output": {"type": "string", "description": "New empty directory path for the job."},
                "mode": {"type": "string", "enum": ["single", "duplex", "partner"], "default": "duplex"},
                "partner": {"type": "string", "description": "Required when mode='partner' (5'->3' reverse complement)."},
                "md_model": {"type": "string", "enum": list(MD_MODELS), "default": "ol21_opc"},
                "md_integration": {"type": "string", "enum": list(MD_INTEGRATIONS), "default": "hmr_4fs"},
                "salt_cation": {"type": "string", "enum": ["Na+", "K+"], "default": "K+"},
                "modifications": {
                    "type": "array",
                    "items": {
                        "type": "object",
                        "properties": {
                            "chain": {"type": "string", "enum": ["A", "B"]},
                            "position": {"type": "integer", "minimum": 1},
                            "base": {"type": "string"},
                        },
                        "required": ["chain", "position", "base"],
                    },
                },
                "forcefield": {"type": "string", "description": "Required only when md_model='charmm36_tip3p'."},
                "temperature": {"type": "number", "default": 300.0},
                "salt": {"type": "number", "default": 0.15},
                "nvt_ps": {"type": "number", "default": 100.0},
                "npt_ps": {"type": "number", "default": 1000.0},
                "md_ns": {"type": "number", "default": 100.0},
                "xtc_ps": {"type": "number", "default": 10.0},
                "padding": {"type": "number", "default": 1.5},
                "box_type": {"type": "string", "enum": ["cubic", "dodecahedron", "octahedron", "triclinic"], "default": "octahedron"},
                "seed": {"type": "integer", "default": 20261203},
                "amber_python": {"type": "string"},
                "amber_tleap": {"type": "string"},
                "timeout_seconds": {"type": "number", "default": 600.0},
            },
            "required": ["sequence", "output"],
            "additionalProperties": False,
        },
    },
    {
        "name": "dna_run_stage",
        "description": "Execute a headless workbench action (topology, solvate, prepare_em/nvt/npt/md, verify_em/nvt/npt/md, handoff, cluster, prepare_relax/verify_relax, gaussian, orca, dos_*) on an existing job.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "job_path": {"type": "string", "description": "Job directory containing workflow.json."},
                "action": {"type": "string", "enum": HEADLESS_ACTIONS},
                "params": {"type": "object", "description": "Optional action-specific parameters (e.g. ntomp, output, frame, engine, source, results)."},
                "timeout_seconds": {"type": "number", "default": 1800.0},
            },
            "required": ["job_path", "action"],
            "additionalProperties": False,
        },
    },
    {
        "name": "dna_prepare_until_em",
        "description": "Idempotently create/open a DNA job and run topology -> solvate -> prepare_em until em.tpr is ready for HPC execution.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "sequence": {"type": "string"},
                "output": {"type": "string"},
                "mode": {"type": "string", "enum": ["single", "duplex", "partner"], "default": "duplex"},
                "partner": {"type": "string"},
                "md_model": {"type": "string", "enum": list(MD_MODELS), "default": "ol21_opc"},
                "md_integration": {"type": "string", "enum": list(MD_INTEGRATIONS), "default": "hmr_4fs"},
                "salt_cation": {"type": "string", "enum": ["Na+", "K+"], "default": "K+"},
                "modifications": {"type": "array"},
                "forcefield": {"type": "string"},
                "temperature": {"type": "number", "default": 300.0},
                "salt": {"type": "number", "default": 0.15},
                "nvt_ps": {"type": "number", "default": 100.0},
                "npt_ps": {"type": "number", "default": 1000.0},
                "md_ns": {"type": "number", "default": 100.0},
                "xtc_ps": {"type": "number", "default": 10.0},
                "padding": {"type": "number", "default": 1.5},
                "box_type": {"type": "string", "enum": ["cubic", "dodecahedron", "octahedron", "triclinic"], "default": "octahedron"},
                "seed": {"type": "integer", "default": 20261203},
                "ntomp": {"type": "integer", "minimum": 1},
                "distribution": {"type": "string"},
                "gmx": {"type": "string"},
                "amber_python": {"type": "string"},
                "amber_tleap": {"type": "string"},
                "timeout_seconds": {"type": "number", "default": 1800.0},
            },
            "required": ["sequence", "output"],
            "additionalProperties": False,
        },
    },
    {
        "name": "dna_batch_prepare_em",
        "description": "Batch-prepare multiple DNA MD jobs through build -> topology -> solvate -> prepare_em (producing em.tpr) and write batch_manifest.json.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "base_dir": {"type": "string", "description": "Optional root folder; used for job subdirs (from job.name) and batch_manifest.json."},
                "defaults": {"type": "object", "description": "Shared defaults merged before each job entry."},
                "jobs": {
                    "type": "array",
                    "minItems": 1,
                    "items": {
                        "type": "object",
                        "properties": {
                            "name": {"type": "string"},
                            "output": {"type": "string"},
                            "sequence": {"type": "string"},
                            "mode": {"type": "string", "enum": ["single", "duplex", "partner"]},
                            "partner": {"type": "string"},
                            "modifications": {"type": "array"},
                            "seed": {"type": "integer"},
                        },
                        "required": ["sequence"],
                    },
                },
                "stop_on_error": {"type": "boolean", "default": False},
                "timeout_seconds": {"type": "number", "default": 1800.0},
            },
            "required": ["jobs"],
            "additionalProperties": False,
        },
    },
]


def _read_catalog_linkers() -> dict[str, Any]:
    catalog_path = library_root() / "catalog.json"
    if not catalog_path.is_file():
        return {}
    catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
    return dict(catalog.get("terminal_linkers", {}))


def _execute_app_task(app: App, action_name: str, fn: Callable[[], None], timeout_s: float = 1800.0) -> dict[str, Any]:
    """Run an asynchronous gui_server.App method synchronously and return structured task state."""
    with app.lock:
        prev_task_id = app.task["id"] if app.task else None
    fn()
    with app.lock:
        task_id = app.task["id"] if app.task else None
    if task_id is None or task_id == prev_task_id:
        state = app.state()
        return {
            "ok": True,
            "action": action_name,
            "status": "completed_sync",
            "error": None,
            "log_tail": "",
            "job": state.get("job"),
        }
    deadline = time.monotonic() + float(timeout_s)
    while True:
        with app.lock:
            snap = dict(app.task) if app.task and app.task["id"] == task_id else None
        if snap is None or snap.get("status") != "running":
            break
        if time.monotonic() >= deadline:
            try:
                app.stop_task()
            except APIError:
                pass
            raise TimeoutError(f"Workbench task {action_name!r} timed out after {timeout_s}s.")
        time.sleep(0.05)
    log_text = (snap or {}).get("log", "")
    log_tail = "\n".join(log_text.splitlines()[-25:])
    state = app.state()
    status = (snap or {}).get("status", "unknown")
    return {
        "ok": status == "succeeded",
        "action": action_name,
        "status": status,
        "error": (snap or {}).get("error"),
        "result": (snap or {}).get("result"),
        "log_tail": log_tail,
        "job": state.get("job"),
    }


def _merge_create_payload(args: dict[str, Any]) -> dict[str, Any]:
    payload = dict(JOB_CREATE_DEFAULTS)
    for k, v in args.items():
        if v is not None and k not in {"timeout_seconds", "ntomp", "distribution", "gmx", "name"}:
            payload[k] = v
    return payload


def _extract_stage_params(args: dict[str, Any]) -> dict[str, Any]:
    params: dict[str, Any] = {}
    for key in ("ntomp", "distribution", "gmx"):
        if args.get(key) is not None:
            params[key] = args[key]
    return params


class DNAWorkflowMCPServer:
    """Standard JSON-RPC 2.0 MCP server backed by gui_server.App."""

    def __init__(self, app: App | None = None):
        self.app = app or App()

    def list_modified_bases(self) -> dict[str, Any]:
        return {
            "modified_bases": available_bases(),
            "terminal_linkers": _read_catalog_linkers(),
            "md_models": list(MD_MODELS),
            "md_integrations": list(MD_INTEGRATIONS),
            "defaults": {**DEFAULTS, **JOB_CREATE_DEFAULTS},
        }

    def check_environment(self, args: dict[str, Any]) -> dict[str, Any]:
        payload = {"md_model": args.get("md_model", "ol21_opc")}
        for key in ("distribution", "gmx", "amber_python", "amber_tleap"):
            if args.get(key):
                payload[key] = args[key]
        self.app.environment_check(payload)
        env = self.app.state()["environment"]
        return {"ok": env.get("status") == "ready", "environment": env}

    def inspect_job(self, args: dict[str, Any]) -> dict[str, Any]:
        job_path = str(args.get("job_path", "")).strip()
        if not job_path:
            raise APIError("Missing required field: job_path.")
        self.app.open_job({"path": job_path})
        return {"ok": True, "job": self.app.state()["job"]}

    def create_job(self, args: dict[str, Any]) -> dict[str, Any]:
        timeout_s = float(args.get("timeout_seconds", 600.0))
        payload = _merge_create_payload(args)
        res = _execute_app_task(self.app, "build", lambda: self.app.create_job(payload), timeout_s=timeout_s)
        if not res["ok"]:
            raise RuntimeError(res.get("error") or f"create_job failed:\n{res.get('log_tail', '')}")
        return res

    def run_stage(self, args: dict[str, Any]) -> dict[str, Any]:
        job_path = str(args.get("job_path", "")).strip()
        action = str(args.get("action", "")).strip()
        if not job_path:
            raise APIError("Missing required field: job_path.")
        if action in DESKTOP_ONLY_ACTIONS:
            raise APIError(f"Action {action!r} launches a local desktop UI and is disabled in headless MCP mode.")
        if action not in ALLOWED_ACTIONS:
            raise APIError(f"Unsupported action: {action}.")
        timeout_s = float(args.get("timeout_seconds", 1800.0))
        extra = args.get("params") or {}
        if not isinstance(extra, dict):
            raise APIError("params must be an object.")
        self.app.open_job({"path": job_path})
        payload = {**extra, "action": action}
        res = _execute_app_task(self.app, action, lambda: self.app.action(payload), timeout_s=timeout_s)
        if not res["ok"]:
            raise RuntimeError(res.get("error") or f"action {action!r} failed:\n{res.get('log_tail', '')}")
        return res

    def prepare_until_em(self, args: dict[str, Any]) -> dict[str, Any]:
        output_raw = str(args.get("output", "")).strip()
        if not output_raw:
            raise APIError("Missing required field: output.")
        output = Path(output_raw).expanduser().resolve()
        timeout_s = float(args.get("timeout_seconds", 1800.0))
        steps_run: list[str] = []

        if output.exists():
            if not (output / "workflow.json").is_file():
                raise APIError(f"output already exists without workflow.json: {output}")
            self.app.open_job({"path": str(output)})
        else:
            payload = _merge_create_payload(args)
            payload["output"] = str(output)
            res = _execute_app_task(self.app, "build", lambda: self.app.create_job(payload), timeout_s=timeout_s)
            if not res["ok"]:
                raise RuntimeError(res.get("error") or f"build failed:\n{res.get('log_tail', '')}")
            steps_run.append("build")

        stage_params = _extract_stage_params(args)
        for stage in ("topology", "solvate", "prepare_em"):
            job_state = self.app.state()["job"] or {}
            stages = job_state.get("stages", {})
            if stages.get(stage) == "complete":
                continue
            res = _execute_app_task(
                self.app,
                stage,
                lambda s=stage: self.app.action({**stage_params, "action": s}),
                timeout_s=timeout_s,
            )
            if not res["ok"]:
                raise RuntimeError(res.get("error") or f"{stage} failed:\n{res.get('log_tail', '')}")
            steps_run.append(stage)

        job_state = self.app.state()["job"] or {}
        em_tpr = output / "em.tpr"
        if not em_tpr.is_file() or em_tpr.stat().st_size <= 0:
            raise RuntimeError(f"em.tpr was not generated or is empty in {output}")
        manifest_path = output / "dna_manifest.json"
        charge_e = None
        if manifest_path.is_file():
            charge_e = json.loads(manifest_path.read_text(encoding="utf-8")).get("charge")
        return {
            "ok": True,
            "output": str(output),
            "em_tpr": str(em_tpr),
            "em_tpr_bytes": em_tpr.stat().st_size,
            "charge_e": charge_e,
            "steps_run": steps_run,
            "stages": job_state.get("stages"),
            "md_stages": job_state.get("md_stages"),
            "hpc_command": "gmx mdrun -deffnm em",
            "error": None,
        }

    def batch_prepare_em(self, args: dict[str, Any]) -> dict[str, Any]:
        jobs = args.get("jobs")
        if not isinstance(jobs, list) or not jobs:
            raise APIError("jobs must be a non-empty list.")
        defaults = args.get("defaults") or {}
        if not isinstance(defaults, dict):
            raise APIError("defaults must be an object.")
        base_dir_raw = args.get("base_dir")
        base_dir = Path(base_dir_raw).expanduser().resolve() if base_dir_raw else None
        if base_dir is not None:
            base_dir.mkdir(parents=True, exist_ok=True)
        stop_on_error = bool(args.get("stop_on_error", False))
        timeout_s = float(args.get("timeout_seconds", 1800.0))

        results: list[dict[str, Any]] = []
        succeeded = 0
        failed = 0
        for idx, spec in enumerate(jobs):
            if not isinstance(spec, dict):
                raise APIError(f"jobs[{idx}] must be an object.")
            merged = {**defaults, **spec}
            merged.setdefault("timeout_seconds", timeout_s)
            name = merged.get("name") or f"job_{idx + 1:02d}"
            if not merged.get("output"):
                if base_dir is None:
                    raise APIError(f"jobs[{idx}] ({name}) requires 'output' when 'base_dir' is omitted.")
                merged["output"] = str(base_dir / str(name))
            try:
                res = self.prepare_until_em(merged)
                res["name"] = name
                res["sequence"] = merged.get("sequence")
                res["modifications"] = merged.get("modifications", [])
                results.append(res)
                succeeded += 1
            except Exception as exc:
                failed += 1
                results.append({
                    "ok": False,
                    "name": name,
                    "output": merged.get("output"),
                    "sequence": merged.get("sequence"),
                    "modifications": merged.get("modifications", []),
                    "error": str(exc),
                })
                if stop_on_error:
                    break

        manifest_path = None
        summary = {
            "ok": failed == 0,
            "total": len(jobs),
            "succeeded": succeeded,
            "failed": failed,
            "results": results,
        }
        if base_dir is not None:
            manifest = base_dir / "batch_manifest.json"
            manifest.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
            manifest_path = str(manifest)
        summary["manifest_path"] = manifest_path
        return summary

    def call_tool(self, name: str, arguments: dict[str, Any] | None) -> tuple[dict[str, Any], bool]:
        args = arguments or {}
        if not isinstance(args, dict):
            return {"ok": False, "error": "Tool arguments must be an object."}, True
        try:
            if name == "dna_list_modified_bases":
                return self.list_modified_bases(), False
            if name == "dna_check_environment":
                return self.check_environment(args), False
            if name == "dna_inspect_job":
                return self.inspect_job(args), False
            if name == "dna_create_job":
                return self.create_job(args), False
            if name == "dna_run_stage":
                return self.run_stage(args), False
            if name == "dna_prepare_until_em":
                return self.prepare_until_em(args), False
            if name == "dna_batch_prepare_em":
                out = self.batch_prepare_em(args)
                return out, (not out["ok"])
            return {"ok": False, "error": f"Unknown tool: {name}"}, True
        except Exception as exc:
            return {"ok": False, "error": str(exc)}, True

    def list_resources(self) -> list[dict[str, str]]:
        return [
            {
                "uri": "dna://modified-bases",
                "name": "Modified DNA Base & Linker Catalog",
                "description": "All catalogued OL21 modified bases and 3'-terminal linkers.",
                "mimeType": "application/json",
            },
            {
                "uri": "dna://defaults",
                "name": "DNA Workflow Defaults",
                "description": "Default workbench parameters, MD models, and integration options.",
                "mimeType": "application/json",
            },
        ]

    def read_resource(self, uri: str) -> dict[str, Any]:
        if uri == "dna://modified-bases":
            data = {"modified_bases": available_bases(), "terminal_linkers": _read_catalog_linkers()}
        elif uri == "dna://defaults":
            data = {"defaults": {**DEFAULTS, **JOB_CREATE_DEFAULTS}, "md_models": list(MD_MODELS), "md_integrations": list(MD_INTEGRATIONS)}
        else:
            raise APIError(f"Unknown resource URI: {uri}", 404)
        return {
            "contents": [
                {
                    "uri": uri,
                    "mimeType": "application/json",
                    "text": json.dumps(data, ensure_ascii=False, indent=2),
                }
            ]
        }

    def handle_message(self, message: dict[str, Any]) -> dict[str, Any] | None:
        if not isinstance(message, dict):
            return {"jsonrpc": "2.0", "id": None, "error": {"code": -32600, "message": "Invalid Request"}}
        msg_id = message.get("id")
        method = message.get("method")
        params = message.get("params") or {}
        if not isinstance(method, str):
            return {"jsonrpc": "2.0", "id": msg_id, "error": {"code": -32600, "message": "Invalid Request"}}

        if method.startswith("notifications/"):
            return None

        try:
            if method == "initialize":
                requested = params.get("protocolVersion") if isinstance(params, dict) else None
                version = requested if requested in SUPPORTED_PROTOCOL_VERSIONS else "2024-11-05"
                result = {
                    "protocolVersion": version,
                    "capabilities": {
                        "tools": {"listChanged": False},
                        "resources": {"subscribe": False, "listChanged": False},
                    },
                    "serverInfo": {"name": "dna-workflow-mcp", "version": "1.0.0"},
                    "instructions": (
                        "Use dna_list_modified_bases to inspect supported modified DNA residues and OL21 defaults, "
                        "dna_prepare_until_em for single jobs, and dna_batch_prepare_em for batch EM preparation."
                    ),
                }
            elif method == "ping":
                result = {}
            elif method == "tools/list":
                result = {"tools": TOOL_DEFINITIONS}
            elif method == "tools/call":
                if not isinstance(params, dict) or not isinstance(params.get("name"), str):
                    return {"jsonrpc": "2.0", "id": msg_id, "error": {"code": -32602, "message": "Invalid params"}}
                payload, is_error = self.call_tool(params["name"], params.get("arguments"))
                result = {
                    "content": [{"type": "text", "text": json.dumps(payload, ensure_ascii=False, indent=2)}],
                    "structuredContent": payload,
                    "isError": is_error,
                }
            elif method == "resources/list":
                result = {"resources": self.list_resources()}
            elif method == "resources/read":
                if not isinstance(params, dict) or not isinstance(params.get("uri"), str):
                    return {"jsonrpc": "2.0", "id": msg_id, "error": {"code": -32602, "message": "Invalid params"}}
                result = self.read_resource(params["uri"])
            else:
                if msg_id is None:
                    return None
                return {"jsonrpc": "2.0", "id": msg_id, "error": {"code": -32601, "message": f"Method not found: {method}"}}
        except Exception as exc:
            if msg_id is None:
                return None
            return {"jsonrpc": "2.0", "id": msg_id, "error": {"code": -32602 if isinstance(exc, APIError) else -32603, "message": str(exc)}}

        if msg_id is None:
            return None
        return {"jsonrpc": "2.0", "id": msg_id, "result": result}


def serve_stdio(server: DNAWorkflowMCPServer | None = None, stdin=None, stdout=None) -> None:
    mcp = server or DNAWorkflowMCPServer()
    in_stream = stdin or sys.stdin
    out_stream = stdout or sys.stdout
    for raw_line in in_stream:
        line = raw_line.strip()
        if not line:
            continue
        try:
            message = json.loads(line)
        except json.JSONDecodeError as exc:
            response = {"jsonrpc": "2.0", "id": None, "error": {"code": -32700, "message": f"Parse error: {exc}"}}
        else:
            response = mcp.handle_message(message)
        if response is not None:
            out_stream.write(json.dumps(response, ensure_ascii=False) + "\n")
            out_stream.flush()


def main() -> None:
    if hasattr(sys.stdin, "reconfigure"):
        sys.stdin.reconfigure(encoding="utf-8")
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    serve_stdio()


if __name__ == "__main__":
    main()
