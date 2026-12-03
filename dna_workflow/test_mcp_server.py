"""Unit and real-stdio protocol tests for the DNA workflow MCP server."""
from __future__ import annotations

import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import gui_server as gui
import mcp_server as mcp_mod


class McpServerTests(unittest.TestCase):
    def setUp(self) -> None:
        self.app = gui.App()
        self.server = mcp_mod.DNAWorkflowMCPServer(self.app)

    def test_initialize_ping_and_resources(self):
        init_res = self.server.handle_message({"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {"protocolVersion": "2025-03-26"}})
        assert init_res is not None
        self.assertEqual(init_res["result"]["protocolVersion"], "2025-03-26")
        self.assertEqual(init_res["result"]["serverInfo"]["name"], "dna-workflow-mcp")

        self.assertIsNone(self.server.handle_message({"jsonrpc": "2.0", "method": "notifications/initialized"}))
        self.assertEqual(self.server.handle_message({"jsonrpc": "2.0", "id": 2, "method": "ping"})["result"], {})

        tools = self.server.handle_message({"jsonrpc": "2.0", "id": 3, "method": "tools/list"})["result"]["tools"]
        tool_names = {t["name"] for t in tools}
        self.assertTrue({"dna_list_modified_bases", "dna_prepare_until_em", "dna_batch_prepare_em", "dna_run_stage"}.issubset(tool_names))

        res_list = self.server.handle_message({"jsonrpc": "2.0", "id": 4, "method": "resources/list"})["result"]["resources"]
        self.assertEqual({r["uri"] for r in res_list}, {"dna://modified-bases", "dna://defaults"})
        res_bases = self.server.handle_message({"jsonrpc": "2.0", "id": 5, "method": "resources/read", "params": {"uri": "dna://modified-bases"}})
        parsed = json.loads(res_bases["result"]["contents"][0]["text"])
        self.assertEqual(len(parsed["modified_bases"]), 8)
        self.assertIn("TH6", parsed["terminal_linkers"])

    def test_list_modified_bases_and_reject_desktop_action(self):
        call = self.server.handle_message({"jsonrpc": "2.0", "id": 10, "method": "tools/call", "params": {"name": "dna_list_modified_bases", "arguments": {}}})
        structured = call["result"]["structuredContent"]
        self.assertFalse(call["result"]["isError"])
        self.assertEqual(len(structured["modified_bases"]), 8)
        self.assertIn("TH6", structured["terminal_linkers"])
        self.assertEqual(structured["defaults"]["md_model"], "ol21_opc")

        with tempfile.TemporaryDirectory() as tmp:
            job = Path(tmp) / "j"
            job.mkdir()
            (job / "workflow.json").write_text('{"strands_5to3":["AGC"]}', encoding="utf-8")
            bad = self.server.handle_message({
                "jsonrpc": "2.0", "id": 11, "method": "tools/call",
                "params": {"name": "dna_run_stage", "arguments": {"job_path": str(job), "action": "open_vmd"}},
            })
            self.assertTrue(bad["result"]["isError"])
            self.assertIn("disabled in headless MCP mode", bad["result"]["structuredContent"]["error"])

    def test_prepare_until_em_idempotent_and_batch(self):
        def fake_run(task_id, argv, cwd=gui.HERE):
            if "build" in argv:
                out = Path(argv[argv.index("--output") + 1])
                out.mkdir(parents=True, exist_ok=True)
                (out / "workflow.json").write_text(json.dumps({"strands_5to3": ["GCTTGAACG", "CGTTCAAGC"], "md_model": "ol21_opc"}), encoding="utf-8")
                (out / "dna_input.pdb").write_text("END\n", encoding="utf-8")
                return
            stage = argv[argv.index(str(self.app.defaults["wsl_python"])) + 3] if "-u" in argv else ""
            # Match wsl_argv shape: wsl -d dist --exec python -u script stage --job path ...
            job_dir = Path(self.app.job)
            if stage == "topology":
                (job_dir / "dna_manifest.json").write_text(json.dumps({"charge": -16}), encoding="utf-8")
                (job_dir / "topol.top").write_text("; topol\n", encoding="utf-8")
                (job_dir / "topology.complete.json").write_text('{"stage":"topology"}', encoding="utf-8")
            elif stage == "solvate":
                (job_dir / "solv_ions.gro").write_text("gro\n", encoding="utf-8")
                (job_dir / "solvate.complete.json").write_text('{"stage":"solvate"}', encoding="utf-8")
            elif stage == "prepare_em":
                (job_dir / "em.mdp").write_text("nsteps=100\n", encoding="utf-8")
                (job_dir / "em.tpr").write_bytes(b"TPRDATA")

        with tempfile.TemporaryDirectory() as tmp, \
             patch.object(self.app, "_wsl_path", side_effect=lambda dist, p: str(p)), \
             patch.object(self.app, "_run", side_effect=fake_run):
            base = Path(tmp) / "batch"
            batch_res = self.server.batch_prepare_em({
                "base_dir": str(base),
                "jobs": [
                    {"name": "j1", "sequence": "GCTTGAACG", "modifications": []},
                    {"name": "j2", "sequence": "INVALID_SEQ"},
                    {"name": "j3", "sequence": "GCTTGAACG", "modifications": [{"chain": "A", "position": 5, "base": "oxo8dG"}]},
                ],
            })
            self.assertFalse(batch_res["ok"])
            self.assertEqual((batch_res["total"], batch_res["succeeded"], batch_res["failed"]), (3, 2, 1))
            self.assertTrue((base / "batch_manifest.json").is_file())
            self.assertEqual(batch_res["results"][0]["steps_run"], ["build", "topology", "solvate", "prepare_em"])
            self.assertEqual(batch_res["results"][0]["charge_e"], -16)

            # Re-running on completed j1 must be a clean no-op
            rerun = self.server.prepare_until_em({"sequence": "GCTTGAACG", "output": str(base / "j1")})
            self.assertTrue(rerun["ok"])
            self.assertEqual(rerun["steps_run"], [])

    def test_stdio_stream_and_subprocess_roundtrip(self):
        in_buf = io.StringIO(
            "\n"
            + json.dumps({"jsonrpc": "2.0", "id": 1, "method": "initialize"}) + "\n"
            + json.dumps({"jsonrpc": "2.0", "method": "notifications/initialized"}) + "\n"
            + "{not json\n"
            + json.dumps({"jsonrpc": "2.0", "id": 2, "method": "unknown/method"}) + "\n"
        )
        out_buf = io.StringIO()
        mcp_mod.serve_stdio(self.server, stdin=in_buf, stdout=out_buf)
        lines = [json.loads(l) for l in out_buf.getvalue().splitlines() if l.strip()]
        self.assertEqual(len(lines), 3)
        self.assertEqual(lines[0]["id"], 1)
        self.assertEqual(lines[1]["error"]["code"], -32700)
        self.assertEqual(lines[2]["error"]["code"], -32601)

        # Real subprocess smoke test on workflow_runtime Python
        req = "\n".join([
            json.dumps({"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {"protocolVersion": "2024-11-05"}}),
            json.dumps({"jsonrpc": "2.0", "id": 2, "method": "tools/call", "params": {"name": "dna_list_modified_bases", "arguments": {}}}),
        ]) + "\n"
        proc = subprocess.run(
            [sys.executable, "-u", str(Path(mcp_mod.__file__))],
            input=req, text=True, encoding="utf-8", stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=30,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        out_msgs = [json.loads(l) for l in proc.stdout.splitlines() if l.strip()]
        self.assertEqual(len(out_msgs), 2)
        self.assertEqual(len(out_msgs[1]["result"]["structuredContent"]["modified_bases"]), 8)


if __name__ == "__main__":
    unittest.main()
