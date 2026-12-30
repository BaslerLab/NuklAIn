"""Full-stack live localhost HTTP+WebSocket E2E tests for NuklAIn UI and Fred.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import asyncio
import json
import os
import shutil
import socket
import subprocess
import threading
import time
import urllib.error
import urllib.request
from collections.abc import AsyncIterator
from pathlib import Path
from typing import Any

import httpx2
import openai
import pytest
import uvicorn
from nuklain.agent.fred import FredAgent, load_llm_profile
from nuklain.daemon.server import create_daemon_app
from nuklain.history.dag import record_operation
from nuklain.identity import find_repo_root
from nuklain.io.nkl_json import load_nkl, save_nkl
from nuklain.model.sequence import Feature, SequenceRecord
from nuklain.registry.recorder import resolve_log_store


def _resolve_node_bin(repo_root: Path) -> str:
    which_node = shutil.which("node")
    if which_node:
        return which_node
    pixi_node = repo_root / ".pixi" / "envs" / "default" / "bin" / "node"
    if pixi_node.is_file():
        return str(pixi_node)
    raise RuntimeError("Unable to locate `node` binary.")


def _latest_mtime(paths: list[Path]) -> float:
    latest = 0.0
    for root in paths:
        if root.is_file():
            latest = max(latest, root.stat().st_mtime)
        elif root.is_dir():
            for child in root.rglob("*"):
                if child.is_file():
                    latest = max(latest, child.stat().st_mtime)
    return latest


def _ensure_fresh_ui_dist(repo_root: Path, node_bin: str) -> Path:
    dist_dir = repo_root / "packages" / "ui" / "dist"
    index_html = dist_dir / "index.html"
    app_js = dist_dir / "assets" / "app.js"
    styles_css = dist_dir / "assets" / "styles.css"
    build_script = repo_root / "packages" / "ui" / "scripts" / "build_dist.ts"

    src_mtime = _latest_mtime(
        [
            repo_root / "packages" / "ui" / "src",
            repo_root / "packages" / "ui" / "index.html",
            build_script,
        ]
    )
    needs_build = (
        not index_html.is_file()
        or not app_js.is_file()
        or not styles_css.is_file()
        or index_html.stat().st_mtime < src_mtime
    )
    if needs_build:
        env = os.environ.copy()
        env["NUKLAIN_UI_DIST"] = str(dist_dir)
        subprocess.run(
            [node_bin, "--no-warnings", "--experimental-strip-types", str(build_script)],
            cwd=str(repo_root),
            env=env,
            check=True,
            capture_output=True,
            text=True,
        )
    return dist_dir


def _sse_bytes(*payloads: dict[str, Any]) -> bytes:
    lines = [f"data: {json.dumps(p)}\n\n" for p in payloads]
    lines.append("data: [DONE]\n\n")
    return "".join(lines).encode("utf-8")


class _SlowSseByteStream(httpx2.AsyncByteStream):
    """Async SSE byte stream yielding bounded chunks with small delays for WS stop testing."""

    def __init__(self, chunks: list[bytes], delay_s: float = 0.04) -> None:
        self._chunks = chunks
        self._delay_s = delay_s
        self._closed = False

    async def __aiter__(self) -> AsyncIterator[bytes]:
        for chunk in self._chunks:
            if self._closed:
                break
            await asyncio.sleep(self._delay_s)
            if self._closed:
                break
            yield chunk

    async def aclose(self) -> None:
        self._closed = True


def _make_e2e_mock_openai_http_client(
    captured_requests: list[dict[str, Any]],
    *,
    target_nkl_rel_path: str,
) -> Any:
    """Create `DefaultAsyncHttpxClient` supporting `seq_edit` tool turns and slow SSE streaming."""

    def handler(request: httpx2.Request) -> httpx2.Response:
        body = json.loads(request.content.decode("utf-8"))
        captured_requests.append(body)
        messages: list[dict[str, Any]] = body.get("messages", [])
        last_msg = messages[-1] if messages else {}
        last_role = str(last_msg.get("role", ""))

        latest_user_text = ""
        for msg in reversed(messages):
            if msg.get("role") == "user":
                latest_user_text = str(msg.get("content", ""))
                break

        if "slow_cancel_test" in latest_user_text:
            chunks = [
                (
                    "data: "
                    + json.dumps(
                        {
                            "id": "chatcmpl-slow-1",
                            "object": "chat.completion.chunk",
                            "created": 10,
                            "model": "gpt-4o-mini",
                            "choices": [
                                {
                                    "index": 0,
                                    "delta": {"reasoning_content": "Chunk 1: inspecting construct... "},
                                    "finish_reason": None,
                                }
                            ],
                        }
                    )
                    + "\n\n"
                ).encode("utf-8"),
                *[
                    (
                        "data: "
                        + json.dumps(
                            {
                                "id": "chatcmpl-slow-1",
                                "object": "chat.completion.chunk",
                                "created": 10 + idx,
                                "model": "gpt-4o-mini",
                                "choices": [
                                    {
                                        "index": 0,
                                        "delta": {"content": f"chunk {idx} "},
                                        "finish_reason": None,
                                    }
                                ],
                            }
                        )
                        + "\n\n"
                    ).encode("utf-8")
                    for idx in range(2, 6)
                ],
                (
                    "data: "
                    + json.dumps(
                        {
                            "id": "chatcmpl-slow-1",
                            "object": "chat.completion.chunk",
                            "created": 16,
                            "model": "gpt-4o-mini",
                            "choices": [
                                {
                                    "index": 0,
                                    "delta": {"content": "done."},
                                    "finish_reason": "stop",
                                }
                            ],
                        }
                    )
                    + "\n\ndata: [DONE]\n\n"
                ).encode("utf-8"),
            ]
            return httpx2.Response(
                200,
                stream=_SlowSseByteStream(chunks, delay_s=0.04),
                headers={"content-type": "text/event-stream"},
            )

        if last_role == "tool":
            payload = _sse_bytes(
                {
                    "id": "chatcmpl-e2e-2",
                    "object": "chat.completion.chunk",
                    "created": 2,
                    "model": "gpt-4o-mini",
                    "choices": [
                        {
                            "index": 0,
                            "delta": {
                                "content": "Inserted GAATTC at position 10 of nkl_syn_plasmid_edit."
                            },
                            "finish_reason": "stop",
                        }
                    ],
                }
            )
            return httpx2.Response(
                200,
                content=payload,
                headers={"content-type": "text/event-stream"},
            )

        args_str = json.dumps(
            {
                "input": {
                    "input_path": target_nkl_rel_path,
                    "output_path": target_nkl_rel_path,
                    "operation": "insert",
                    "position": 10,
                    "sequence": "GAATTC",
                    "actor": "agent",
                }
            }
        )
        split_at = len(args_str) // 2
        payload = _sse_bytes(
            {
                "id": "chatcmpl-e2e-1",
                "object": "chat.completion.chunk",
                "created": 1,
                "model": "gpt-4o-mini",
                "choices": [
                    {
                        "index": 0,
                        "delta": {
                            "reasoning_content": (
                                "Planning EcoRI insertion at bp 10 in nkl_syn_plasmid_edit... "
                            )
                        },
                        "finish_reason": None,
                    }
                ],
            },
            {
                "id": "chatcmpl-e2e-1",
                "object": "chat.completion.chunk",
                "created": 1,
                "model": "gpt-4o-mini",
                "choices": [
                    {
                        "index": 0,
                        "delta": {
                            "tool_calls": [
                                {
                                    "index": 0,
                                    "id": "call_seq_edit_e2e_1",
                                    "type": "function",
                                    "function": {
                                        "name": "seq_edit",
                                        "arguments": args_str[:split_at],
                                    },
                                }
                            ]
                        },
                        "finish_reason": None,
                    }
                ],
            },
            {
                "id": "chatcmpl-e2e-1",
                "object": "chat.completion.chunk",
                "created": 1,
                "model": "gpt-4o-mini",
                "choices": [
                    {
                        "index": 0,
                        "delta": {
                            "tool_calls": [
                                {
                                    "index": 0,
                                    "function": {"arguments": args_str[split_at:]},
                                }
                            ]
                        },
                        "finish_reason": "tool_calls",
                    }
                ],
            },
        )
        return httpx2.Response(
            200,
            content=payload,
            headers={"content-type": "text/event-stream"},
        )

    return openai.DefaultAsyncHttpxClient(transport=httpx2.MockTransport(handler))


def _poll_health_until_ready(base_url: str, timeout_s: float = 10.0) -> None:
    deadline = time.monotonic() + timeout_s
    last_error = "timeout"
    while time.monotonic() < deadline:
        req = urllib.request.Request(
            f"{base_url}/api/health",
            headers={"Connection": "close"},
            method="GET",
        )
        try:
            with urllib.request.urlopen(req, timeout=1.0) as resp:
                if resp.status == 200:
                    payload = json.loads(resp.read().decode("utf-8"))
                    if payload.get("status") == "ok":
                        return
        except (OSError, urllib.error.URLError, json.JSONDecodeError) as exc:
            last_error = str(exc)
        time.sleep(0.02)
    raise TimeoutError(f"Daemon `/api/health` did not become ready within {timeout_s}s: {last_error}")


_NODE_E2E_SCRIPT_TEMPLATE = r"""// Live localhost Node TypeScript E2E driver for NuklAIn daemon + UI modules.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import assert from "node:assert/strict";
import fs from "node:fs";

import {
  DaemonClient,
  type FredWsController,
} from "__UI_SRC_URI__/api/client.ts";
import {
  ATTRIBUTION,
  type FeatureTS,
  type FredStreamEventTS,
  type PrimerTS,
  type SequenceRecordTS,
} from "__UI_SRC_URI__/generated/schemas.ts";
import { WorkbenchStore } from "__UI_SRC_URI__/state/store.ts";
import { buildCircularLayoutGeometry } from "__UI_SRC_URI__/viewers/circular_map.ts";
import { buildVirtualGelLanes } from "__UI_SRC_URI__/viewers/gel_viewer.ts";
import { buildHistoryDagLayout } from "__UI_SRC_URI__/viewers/history_dag.ts";
import { buildLinearLayoutGeometry } from "__UI_SRC_URI__/viewers/linear_map.ts";
import {
  dnaPosToResidue,
  residueToDnaCodon,
} from "__UI_SRC_URI__/viewers/molstar_viewer.ts";
import { buildSequenceRows } from "__UI_SRC_URI__/viewers/sequence_editor.ts";

function requireEnv(name: string): string {
  const val = process.env[name];
  if (!val) {
    throw new Error(`Missing required env var ${name}`);
  }
  return val;
}

const baseUrl = requireEnv("NKL_BASE_URL");
const expectedToken = requireEnv("NKL_TOKEN");
const wsRelPath = requireEnv("NKL_WS_REL_PATH");
const wsAbsPath = requireEnv("NKL_WS_ABS_PATH");
const prePromptSeq = requireEnv("NKL_PRE_SEQ");
const prePromptSha = requireEnv("NKL_PRE_SHA");
const prePromptHeadOp = process.env.NKL_PRE_HEAD_OP || null;

function waitForWsOpen(ws: FredWsController, timeoutMs = 5000): Promise<void> {
  if (ws.isOpen()) {
    return Promise.resolve();
  }
  return new Promise((resolve, reject) => {
    const timer = setTimeout(() => {
      off();
      reject(new Error("Timed out waiting for Fred WebSocket open."));
    }, timeoutMs);
    const off = ws.onStatusChange((st) => {
      if (st === "open") {
        clearTimeout(timer);
        off();
        resolve();
      } else if (st === "error" || st === "closed") {
        clearTimeout(timer);
        off();
        reject(new Error(`Fred WebSocket entered ${st} before opening.`));
      }
    });
  });
}

function closeWsCleanly(ws: FredWsController, timeoutMs = 2000): Promise<void> {
  if (ws.getStatus() === "closed") {
    return Promise.resolve();
  }
  return new Promise((resolve) => {
    const timer = setTimeout(() => {
      off();
      resolve();
    }, timeoutMs);
    const off = ws.onStatusChange((st) => {
      if (st === "closed" || st === "error") {
        clearTimeout(timer);
        off();
        resolve();
      }
    });
    ws.close(1000, "e2e_complete");
  });
}

function waitForEvent(
  ws: FredWsController,
  predicate: (ev: FredStreamEventTS) => boolean,
  timeoutMs = 8000,
): Promise<FredStreamEventTS> {
  return new Promise((resolve, reject) => {
    const timer = setTimeout(() => {
      off();
      reject(new Error("Timed out waiting for Fred WS event."));
    }, timeoutMs);
    const off = ws.onEvent((ev) => {
      if (ev.type === "error") {
        clearTimeout(timer);
        off();
        reject(new Error(`Unexpected Fred WS error: ${ev.detail}`));
        return;
      }
      if (predicate(ev)) {
        clearTimeout(timer);
        off();
        resolve(ev);
      }
    });
  });
}

function makeSyntheticSequence(length: number): string {
  const motif = "ATGCCGTAGCTGATCGATCGTAGCATCG";
  const parts: string[] = [];
  let acc = 0;
  let offset = 0;
  while (acc < length) {
    const chunk = motif.slice(offset % motif.length) + motif;
    parts.push(chunk);
    acc += chunk.length;
    offset += 7;
  }
  return parts.join("").slice(0, length);
}

function chunkSequence80(seq: string): string[] {
  const chunks: string[] = [];
  for (let i = 0; i < seq.length; i += 80) {
    chunks.push(seq.slice(i, i + 80));
  }
  return chunks;
}

async function run(): Promise<void> {
  // (a) Verify GET /, GET /assets/app.js, and GET /assets/styles.css
  const indexRes = await fetch(`${baseUrl}/`);
  assert.equal(indexRes.status, 200);
  assert.ok((indexRes.headers.get("content-type") ?? "").includes("text/html"));
  const indexHtml = await indexRes.text();
  assert.ok(indexHtml.includes(ATTRIBUTION), "GET / HTML must contain ATTRIBUTION");
  assert.ok(
    indexHtml.includes("window.__NUKLAIN_BOOTSTRAP__"),
    "GET / HTML must inject window.__NUKLAIN_BOOTSTRAP__",
  );
  const bootMatch = indexHtml.match(/window\.__NUKLAIN_BOOTSTRAP__\s*=\s*(\{.*?\});/s);
  assert.ok(bootMatch, "Bootstrap JSON script payload must be parseable");
  const bootPayload = JSON.parse(bootMatch[1]) as { token: string; attribution: string };
  assert.equal(bootPayload.token, expectedToken);
  assert.equal(bootPayload.attribution, ATTRIBUTION);

  const appJsRes = await fetch(`${baseUrl}/assets/app.js`);
  assert.equal(appJsRes.status, 200);
  assert.ok((appJsRes.headers.get("content-type") ?? "").includes("javascript"));
  const appJsText = await appJsRes.text();
  assert.ok(appJsText.includes(ATTRIBUTION));
  assert.ok(appJsText.includes("mountWorkbench"));

  const cssRes = await fetch(`${baseUrl}/assets/styles.css`);
  assert.equal(cssRes.status, 200);
  assert.ok((cssRes.headers.get("content-type") ?? "").includes("text/css"));
  const cssText = await cssRes.text();
  assert.ok(cssText.length > 100);

  // (b) Instantiate DaemonClient + WorkbenchStore and open /api/sequences/demo
  const client = new DaemonClient({ baseUrl, token: expectedToken });
  const store = new WorkbenchStore();

  const health = await client.health();
  assert.equal(health.status, "ok");
  assert.equal(health.attribution, ATTRIBUTION);

  const toolsList = await client.listTools();
  assert.ok(toolsList.tools.some((t) => t.tool_id === "digest"));
  assert.ok(toolsList.tools.some((t) => t.tool_id === "seq_edit"));

  const wsFiles = await client.listWorkspaceFiles();
  assert.ok(wsFiles.files.some((f) => f.path === wsRelPath));

  const demo = await client.openDemoSequence();
  store.openConstruct(demo.record, {
    path: null,
    residues3d: demo.residues_3d,
    activate: true,
  });

  const demoRec = store.getActiveConstruct();
  assert.ok(demoRec);
  assert.equal(demoRec.id, "nkl_syn_workbench");
  assert.equal(demoRec.topology, "circular");
  assert.equal(demoRec.current.length, 5400);
  const originFeat = demoRec.current.features.find((f) => f.id === "syn_reg_origin");
  assert.ok(originFeat);
  assert.equal(originFeat.start, 5150);
  assert.equal(originFeat.end, 180);
  assert.ok(originFeat.start > originFeat.end, "origin-spanning feature expected");
  assert.equal(demoRec.current.structures_3d.length, 1);
  assert.equal(store.getActiveResidues3d().length, 240);
  assert.equal(demoRec.history.length, 2);
  assert.equal(demoRec.head_op, "op_0002");

  // Exercise UI geometry builders on the live demo construct
  const demoCirc = buildCircularLayoutGeometry(demoRec, { width: 640, height: 640 });
  assert.equal(demoCirc.arcs.length, 7);
  assert.ok(demoCirc.arcs.some((a) => a.wraps_origin));
  const demoLin = buildLinearLayoutGeometry(demoRec, 0, 5400, 900, 300);
  assert.ok(demoLin.arrows.length >= 7);
  const demoSeqWin = buildSequenceRows(demoRec, 7, 4, 80, { frames: [1, 2, 3] });
  assert.equal(demoSeqWin.rows.length, 4);
  const demoDag = buildHistoryDagLayout(demoRec);
  assert.equal(demoDag.nodes.length, 3);

  // (c) Live POST /api/tools/digest (EcoRI, BamHI) + buildVirtualGelLanes + fast checkout
  const digestRes = await client.invokeTool(
    "digest",
    { record: demoRec, enzymes: ["EcoRI", "BamHI"] },
    { gel_percent: 1.0, ladder: "1kb_plus" },
  );
  assert.equal(digestRes.status, "ok");
  const fragments = digestRes.output.fragments as Array<{ length: number }>;
  assert.ok(Array.isArray(fragments) && fragments.length >= 2);
  const fragSizes = fragments.map((f) => Number(f.length));
  assert.equal(
    fragSizes.reduce((acc, n) => acc + n, 0),
    5400,
  );

  const gel = buildVirtualGelLanes(
    [{ id: "ecori_bamhi", name: "EcoRI + BamHI", fragmentSizesBp: fragSizes }],
    "1kb_plus",
    { gelPercent: 1.0 },
  );
  assert.equal(gel.lanes.length, 2);
  assert.equal(gel.lanes[0].is_ladder, true);
  assert.equal(gel.lanes[1].bands.length, fragSizes.length);
  for (let i = 0; i < gel.lanes[1].bands.length; i++) {
    const b = gel.lanes[1].bands[i];
    assert.ok(b.relative_mobility >= 0.04 && b.relative_mobility <= 0.96);
    if (i > 0) {
      assert.ok(gel.lanes[1].bands[i - 1].size_bp >= b.size_bp);
      assert.ok(gel.lanes[1].bands[i - 1].y <= b.y);
    }
  }

  // Warmup once and measure live POST /api/history/checkout latency (< 5 ms)
  const warmCheckout = await client.historyCheckout(demoRec, "op_0001");
  assert.equal(warmCheckout.record.head_op, "op_0001");
  let checkoutMs = Number.POSITIVE_INFINITY;
  let checkedOut = warmCheckout;
  for (let sampleIdx = 0; sampleIdx < 3; sampleIdx++) {
    const tCheckout0 = performance.now();
    checkedOut = await client.historyCheckout(demoRec, "op_0001");
    const sampleMs = performance.now() - tCheckout0;
    if (sampleMs < checkoutMs) {
      checkoutMs = sampleMs;
    }
  }
  assert.equal(checkedOut.record.head_op, "op_0001");
  assert.ok(
    !checkedOut.record.current.features.some((f) => f.id === "syn_tag_n"),
    "op_0001 must not contain op_0002 feature syn_tag_n",
  );
  assert.ok(
    checkoutMs < 5.0,
    `Expected POST /api/history/checkout < 5 ms, got ${checkoutMs.toFixed(3)} ms`,
  );

  // (d) Bidirectional 1D <-> 3D mapping on live demo construct
  const codon42 = residueToDnaCodon(demoRec, "A", 42);
  assert.ok(codon42);
  assert.equal(codon42.start, 723);
  assert.equal(codon42.end, 726);
  const res724 = dnaPosToResidue(demoRec, 724);
  assert.ok(res724);
  assert.equal(res724.chain, "A");
  assert.equal(res724.resSeq, 42);
  assert.equal(res724.key, "A:42");
  store.highlightResidues([res724.key], [codon42.start, codon42.end]);
  assert.deepEqual(store.getState().highlightedResidues, ["A:42"]);
  assert.deepEqual(store.getState().selection, [723, 726]);

  // (e) Open saved workspace .nkl construct, stream Fred over /ws/fred, mutate on disk & store
  const opened = await client.openSequence({ path: wsRelPath });
  assert.equal(opened.path, wsRelPath);
  assert.equal(opened.record.current.seq.join(""), prePromptSeq);
  assert.equal(opened.record.head_op ?? null, prePromptHeadOp);
  store.openConstruct(opened.record, { path: opened.path, activate: true });
  store.setConfirmDestructive(false);

  const ws = client.connectFredWs();
  await waitForWsOpen(ws);
  ws.onStatusChange((st) => store.setFredWsStatus(st));
  store.setFredWsStatus(ws.getStatus());

  const turnEvents: FredStreamEventTS[] = [];
  const offEvents = ws.onEvent((ev) => {
    turnEvents.push(ev);
    store.applyFredEvent(ev);
  });

  ws.ping();
  await waitForEvent(ws, (ev) => ev.type === "pong");

  turnEvents.length = 0;
  const editPrompt = "Insert EcoRI site GAATTC at position 10 in nkl_syn_plasmid_edit";
  const prep = store.prepareFredPrompt(editPrompt);
  assert.equal(prep.dispatchPrompt, editPrompt);

  const donePromise = waitForEvent(ws, (ev) => ev.type === "assistant_done");
  ws.sendPrompt(editPrompt, {
    context: store.toWorkspaceContext(),
    auto_checkpoint: true,
    records: [opened.record],
  });
  const doneEv = await donePromise;
  assert.equal(doneEv.type, "assistant_done");
  const checkpointId = doneEv.checkpoint_id ?? null;
  assert.ok(typeof checkpointId === "string" && checkpointId.startsWith("cp_"));

  assert.ok(turnEvents.some((ev) => ev.type === "thinking_delta"));
  const startedEv = turnEvents.find((ev) => ev.type === "tool_call_started");
  assert.ok(startedEv && startedEv.type === "tool_call_started");
  assert.equal(startedEv.tool_id, "seq_edit");
  const finishedEv = turnEvents.find((ev) => ev.type === "tool_call_finished");
  assert.ok(finishedEv && finishedEv.type === "tool_call_finished");
  assert.equal(finishedEv.tool_id, "seq_edit");
  assert.equal(finishedEv.status, "ok");
  assert.ok(finishedEv.duration_ms >= 0);

  const expectedMutatedSeq = `${prePromptSeq.slice(0, 10)}GAATTC${prePromptSeq.slice(10)}`;
  const diskAfterEdit = JSON.parse(fs.readFileSync(wsAbsPath, "utf-8")) as SequenceRecordTS;
  assert.equal(diskAfterEdit.current.seq.join(""), expectedMutatedSeq);
  assert.notEqual(diskAfterEdit.head_op ?? null, prePromptHeadOp);

  const storeAfterEdit = store.getActiveConstruct();
  assert.ok(storeAfterEdit);
  assert.equal(storeAfterEdit.current.seq.join(""), expectedMutatedSeq);
  assert.equal(storeAfterEdit.head_op ?? null, diskAfterEdit.head_op ?? null);

  // (f) Mid-run ws.stop() over /ws/fred and verify stopped acknowledgement
  turnEvents.length = 0;
  const slowPrompt = "slow_cancel_test: analyze nkl_syn_plasmid_edit";
  const firstDeltaPromise = waitForEvent(ws, (ev) => ev.type === "thinking_delta");
  const stoppedPromise = waitForEvent(ws, (ev) => ev.type === "stopped");
  ws.sendPrompt(slowPrompt, {
    context: store.toWorkspaceContext(),
    auto_checkpoint: false,
  });
  await firstDeltaPromise;
  ws.stop();
  const stoppedEv = await stoppedPromise;
  assert.equal(stoppedEv.type, "stopped");
  // Drain the trailing assistant_done if still arriving before closing/reverting
  if (!turnEvents.some((ev) => ev.type === "assistant_done")) {
    await waitForEvent(ws, (ev) => ev.type === "assistant_done").catch(() => undefined);
  }
  offEvents();

  // (g) One-Click Revert via client.revertFred(checkpointId) -> disk & UI store match bit-for-bit
  const revertRes = await client.revertFred(checkpointId);
  store.applyFredEvent({
    type: "reverted",
    checkpoint_id: checkpointId,
    restored: revertRes.restored,
  });

  const diskAfterRevert = JSON.parse(fs.readFileSync(wsAbsPath, "utf-8")) as SequenceRecordTS;
  assert.equal(diskAfterRevert.current.seq.join(""), prePromptSeq);
  assert.equal(diskAfterRevert.current.sha256, prePromptSha);
  assert.equal(diskAfterRevert.head_op ?? null, prePromptHeadOp);

  const storeAfterRevert = store.getActiveConstruct();
  assert.ok(storeAfterRevert);
  assert.equal(storeAfterRevert.current.seq.join(""), prePromptSeq);
  assert.equal(storeAfterRevert.current.sha256, prePromptSha);
  assert.equal(storeAfterRevert.head_op ?? null, prePromptHeadOp);

  // (h) Gate 7 < 8 ms/frame 50,000 bp / 60-feature plasmid pan/zoom benchmark across 100 frames
  const benchLen = 50_000;
  const benchSeq = makeSyntheticSequence(benchLen);
  const benchFeatures: FeatureTS[] = [];
  const featTypes = ["CDS", "promoter", "terminator", "rep_origin", "rbs"];
  for (let i = 0; i < 59; i++) {
    const start = (i * 820 + 120) % (benchLen - 600);
    const featLen = 380 + (i % 5) * 140;
    benchFeatures.push({
      id: `nkl_syn_bfeat_${i}`,
      start,
      end: start + featLen,
      strand: i % 3 === 0 ? -1 : 1,
      type: featTypes[i % featTypes.length],
      label: `BFeat_${i}`,
      qualifiers: {},
    });
  }
  benchFeatures.push({
    id: "nkl_syn_bfeat_origin",
    start: 49_500,
    end: 420,
    strand: 1,
    type: "rep_origin",
    label: "Ori_Wrap",
    qualifiers: {},
  });
  const benchPrimers: PrimerTS[] = [
    { id: "nkl_syn_bp1", name: "Fwd_1", sequence: benchSeq.slice(400, 424), start: 400, end: 424, strand: 1, tail_len: 0, tm: 61.2 },
    { id: "nkl_syn_bp2", name: "Rev_1", sequence: benchSeq.slice(1850, 1874), start: 1850, end: 1874, strand: -1, tail_len: 4, tm: 62.0 },
  ];
  const cutSites = Array.from({ length: 80 }, (_, idx) => ({
    enzyme: `Enz_${idx % 16}`,
    cut_bp: Math.floor((idx * benchLen) / 80),
    cut_count: idx % 16 === 0 ? 1 : 5,
    is_unique: idx % 16 === 0,
  }));
  const benchRecord: SequenceRecordTS = {
    schema: "nkl/1.0",
    id: "nkl_syn_bench_50kb",
    name: "nkl_syn_bench_50kb",
    molecule: "DNA",
    topology: "circular",
    head_op: null,
    current: {
      length: benchLen,
      sha256: `sha256:${"0".repeat(64)}`,
      seq: chunkSequence80(benchSeq),
      features: benchFeatures,
      primers: benchPrimers,
      structures_3d: [],
      methylation: {},
      notes: null,
    },
    ancestors: {},
    history: [],
  };

  for (let w = 0; w < 5; w++) {
    buildCircularLayoutGeometry(benchRecord, {
      width: 820,
      height: 680,
      zoom: 1.0 + w * 0.02,
      rotationDeg: w * 4,
      selection: [1200, 3400],
      cutSites,
    });
    buildLinearLayoutGeometry(benchRecord, 0, 12000, 1100, 320, { selection: [1200, 3400], cutSites });
    buildSequenceRows(benchRecord, w * 10, 28, 80, { frames: [1, 2, 3, -1, -2, -3], selection: [1200, 3400] });
  }

  const frameTimesMs: number[] = [];
  for (let f = 0; f < 100; f++) {
    const viewSpan = Math.max(1200, 20000 - f * 150);
    const viewStart = (f * 370) % (benchLen - viewSpan);
    const viewEnd = viewStart + viewSpan;
    const startRow = Math.floor(viewStart / 80);

    const t0 = performance.now();
    const circ = buildCircularLayoutGeometry(benchRecord, {
      width: 820,
      height: 680,
      zoom: 1.0 + (f % 10) * 0.05,
      rotationDeg: (f * 3.6) % 360,
      selection: [viewStart, (viewStart + 1800) % benchLen],
      cutSites,
    });
    const lin = buildLinearLayoutGeometry(benchRecord, viewStart, viewEnd, 1100, 320, {
      selection: [viewStart + 100, viewStart + 900],
      cutSites,
    });
    const seqWin = buildSequenceRows(benchRecord, startRow, 28, 80, {
      frames: [1, 2, 3, -1, -2, -3],
      selection: [viewStart + 100, viewStart + 900],
    });
    const dt = performance.now() - t0;

    assert.equal(circ.arcs.length, 60);
    assert.ok(lin.arrows.length > 0);
    assert.equal(seqWin.rows.length, 28);
    frameTimesMs.push(dt);
  }

  const sorted = [...frameTimesMs].sort((a, b) => a - b);
  const meanMs = frameTimesMs.reduce((a, b) => a + b, 0) / frameTimesMs.length;
  const p95Ms = sorted[Math.min(sorted.length - 1, Math.floor(sorted.length * 0.95))];
  const maxMs = sorted[sorted.length - 1];
  assert.ok(meanMs < 8.0, `Expected meanMs < 8.0, got ${meanMs.toFixed(3)}`);
  assert.ok(p95Ms < 8.0, `Expected p95Ms < 8.0, got ${p95Ms.toFixed(3)}`);

  // (i) Close WS connection cleanly before exiting Node
  await closeWsCleanly(ws);
  assert.equal(ws.getStatus(), "closed");

  console.log(
    "E2E_RESULT:" +
      JSON.stringify({
        checkoutMs: Number(checkoutMs.toFixed(3)),
        meanMs: Number(meanMs.toFixed(3)),
        p95Ms: Number(p95Ms.toFixed(3)),
        maxMs: Number(maxMs.toFixed(3)),
        checkpointId,
        digestFragments: fragSizes,
        toolDurationMs: finishedEv.duration_ms,
      }),
  );
}

run().catch((err) => {
  console.error(err);
  process.exit(1);
});
"""


def test_live_daemon_ui_and_fred_e2e(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Live localhost HTTP+WS E2E test driving actual UI TypeScript modules against `uvicorn.Server`."""
    repo_root = find_repo_root()
    assert repo_root is not None
    node_bin = _resolve_node_bin(repo_root)
    monkeypatch.delenv("NUKLAIN_UI_DIST", raising=False)
    _ensure_fresh_ui_dist(repo_root, node_bin)

    # Seed a workspace .nkl construct with an existing History DAG operation
    base_seq = "ATGCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATC"
    base_rec = SequenceRecord.from_sequence(
        base_seq,
        id="nkl_syn_plasmid_edit",
        name="nkl_syn_plasmid_edit",
        topology="circular",
        features=[
            Feature(
                id="syn_promoter_e2e",
                start=20,
                end=60,
                strand=1,
                type="promoter",
                label="syn_promoter_e2e",
            )
        ],
    )
    seeded_rec = record_operation(
        base_rec,
        tool="seq_edit",
        actor="user",
        timestamp_utc="2026-11-14T12:00:00Z",
        params={"operation": "annotate", "feature_id": "syn_tag_e2e"},
        fwd=[
            {
                "feat_add": {
                    "id": "syn_tag_e2e",
                    "start": 70,
                    "end": 100,
                    "strand": 1,
                    "type": "misc_feature",
                    "label": "syn_tag_e2e",
                }
            }
        ],
    )
    nkl_rel_path = "constructs/nkl_syn_plasmid_edit.nkl"
    nkl_abs_path = save_nkl(seeded_rec, tmp_path / nkl_rel_path)

    captured_requests: list[dict[str, Any]] = []
    mock_http_client = _make_e2e_mock_openai_http_client(
        captured_requests,
        target_nkl_rel_path=nkl_rel_path,
    )

    def _fred_factory(**kwargs: Any) -> FredAgent:
        return FredAgent(
            profile=load_llm_profile("openai", workspace_root=repo_root),
            http_client=mock_http_client,
            api_key="sk-e2e-mock-key",
            **kwargs,
        )

    app = create_daemon_app(
        workspace_root=tmp_path,
        bootstrap_browser_token=True,
        fred_agent_factory=_fred_factory,
    )
    token = str(app.state.session_token)

    sock = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    sock.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
    sock.bind(("127.0.0.1", 0))
    sock.listen(128)
    port = int(sock.getsockname()[1])
    base_url = f"http://127.0.0.1:{port}"

    config = uvicorn.Config(
        app=app,
        host="127.0.0.1",
        port=port,
        log_level="warning",
        access_log=False,
    )
    server = uvicorn.Server(config=config)
    server_errors: list[BaseException] = []

    def _run_server() -> None:
        try:
            server.run(sockets=[sock])
        except BaseException as exc:  # pragma: no cover - surfaced in test assertion
            server_errors.append(exc)

    thread = threading.Thread(
        target=_run_server,
        name="nuklain-e2e-uvicorn",
        daemon=False,
    )
    thread.start()

    try:
        _poll_health_until_ready(base_url, timeout_s=10.0)
        assert not server_errors, f"Daemon thread raised startup error: {server_errors}"

        ui_src_uri = (repo_root / "packages" / "ui" / "src").resolve().as_uri()
        driver_path = tmp_path / "e2e_driver.ts"
        driver_path.write_text(
            _NODE_E2E_SCRIPT_TEMPLATE.replace("__UI_SRC_URI__", ui_src_uri),
            encoding="utf-8",
        )

        env = os.environ.copy()
        env.update(
            {
                "NKL_BASE_URL": base_url,
                "NKL_TOKEN": token,
                "NKL_WS_REL_PATH": nkl_rel_path,
                "NKL_WS_ABS_PATH": str(nkl_abs_path),
                "NKL_PRE_SEQ": seeded_rec.sequence_str(),
                "NKL_PRE_SHA": seeded_rec.current.sha256,
                "NKL_PRE_HEAD_OP": seeded_rec.head_op or "",
            }
        )
        proc = subprocess.run(
            [node_bin, "--no-warnings", "--experimental-strip-types", str(driver_path)],
            cwd=str(repo_root),
            env=env,
            capture_output=True,
            text=True,
            timeout=60,
            check=False,
        )
        assert proc.returncode == 0, (
            f"Node E2E driver failed (exit={proc.returncode}):\n"
            f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )

        result_lines = [
            line for line in proc.stdout.splitlines() if line.startswith("E2E_RESULT:")
        ]
        assert len(result_lines) == 1, f"Missing E2E_RESULT line in stdout:\n{proc.stdout}"
        print(result_lines[0])
        metrics = json.loads(result_lines[0].removeprefix("E2E_RESULT:"))
        assert metrics["checkoutMs"] < 5.0
        assert metrics["meanMs"] < 8.0
        assert metrics["p95Ms"] < 8.0
        assert metrics["toolDurationMs"] >= 0.0
        assert str(metrics["checkpointId"]).startswith("cp_")

        # Confirm OpenAI mock saw multi-step tool call + slow cancel prompt
        assert len(captured_requests) >= 3
        # Confirm disk .nkl file matches exact pre-prompt sequence, sha256, and head_op
        restored_disk = load_nkl(nkl_abs_path)
        assert restored_disk.sequence_str() == seeded_rec.sequence_str()
        assert restored_disk.current.sha256 == seeded_rec.current.sha256
        assert restored_disk.head_op == seeded_rec.head_op

        # Confirm ExecutionRecorder logged both GUI digest and Fred seq_edit runs
        log_store = resolve_log_store(tmp_path)
        digest_logs = log_store.query(tool_id="digest", limit=10)
        assert any(entry.surface == "gui" and entry.status == "ok" for entry in digest_logs)
        fred_logs = log_store.query(tool_id="seq_edit", limit=10)
        assert any(entry.surface == "fred" and entry.status == "ok" for entry in fred_logs)
    finally:
        server.should_exit = True
        thread.join(timeout=10.0)
        sock.close()
        asyncio.run(mock_http_client.aclose())
        assert not thread.is_alive(), "uvicorn background thread did not terminate cleanly"
        assert not server_errors, f"Daemon thread errors: {server_errors}"
