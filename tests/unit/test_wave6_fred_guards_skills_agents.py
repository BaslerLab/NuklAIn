"""Wave 6 verification tests: Fred skills, calibrated guards, Qwen profiles, external agents, and Streamable HTTP /mcp.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import asyncio
import base64
import json
import os
import stat
import struct
import subprocess
import sys
import time
import types
from pathlib import Path
from typing import Any

import pytest
from fastapi.testclient import TestClient
from nuklain.agent.fred import (
    FredAgent,
    LLMProfile,
    ReasoningDeltaEvent,
    ThinkingDeltaEvent,
    ToolCallFinishedEvent,
    ToolCallStartedEvent,
    build_system_message,
    hydrate_workspace_context,
    load_fred_system_prompt,
    load_llm_profile,
)
from nuklain.agent.guards import (
    ReasoningLoopGuard,
    ToolCycleGuard,
    build_compact_agent_tools,
    compact_tool_result_for_llm,
)
from nuklain.agent.skills import SkillRegistry
from nuklain.agents import (
    AgentAuthRequired,
    AgentDefinition,
    AgentManifest,
    CliAgentRunner,
    build_opencode_config_content,
    diagnose_agent,
    has_agy_credentials,
    parse_cli_ndjson_line,
    strip_ansi_and_tui,
)
from nuklain.daemon.construct_resolver import resolve_construct_inputs
from nuklain.daemon.server import create_daemon_app
from nuklain.identity import ATTRIBUTION, find_repo_root
from nuklain.io.abif import build_synthetic_abif_bytes
from nuklain.model import Feature, Primer, SequenceRecord
from nuklain.registry.loader import ToolRegistry
from nuklain.ui_config import load_ui_config

REQUIRED_SKILLS: tuple[str, ...] = (
    "soe_and_gibson_design",
    "multistage_cloning",
    "restriction_end_hacks",
    "diagnostic_digest_and_controls",
    "wetlab_protocol_writer",
    "homolog_blast_to_clone",
    "sanger_and_nanopore_qc",
    "primer_qc_and_mutagenesis",
)


def _chunk_text(text: str, step: int = 80) -> list[str]:
    return [text[i : i + step] for i in range(0, len(text), step)]


def _make_mock_stream_chunk(
    *,
    reasoning: str | None = None,
    content: str | None = None,
    tool_calls: list[Any] | None = None,
) -> Any:
    return types.SimpleNamespace(
        choices=[
            types.SimpleNamespace(
                delta=types.SimpleNamespace(
                    reasoning_content=reasoning,
                    content=content,
                    tool_calls=tool_calls,
                ),
                message=None,
            )
        ]
    )


def _make_tc_delta(idx: int, call_id: str, name: str, args_json: str) -> Any:
    return types.SimpleNamespace(
        index=idx,
        id=call_id,
        function=types.SimpleNamespace(name=name, arguments=args_json),
    )


def _build_minimal_scf_v3_bytes(seq: str = "ATGCATGC") -> bytes:
    """Construct a minimal valid Staden SCF v3 binary record for upload sniffing tests."""
    n = len(seq)
    samples = 4
    header_size = 128
    samples_offset = header_size
    bases_offset = samples_offset + samples * 8
    comments_offset = bases_offset + n * 12
    header = struct.pack(
        ">4sIIIIIIII4sIIII",
        b".scf",
        samples,
        samples_offset,
        n,
        0,
        0,
        bases_offset,
        0,
        comments_offset,
        b"3.00",
        2,
        0,
        0,
        0,
    ).ljust(header_size, b"\x00")
    sample_block = b"\x00" * (samples * 8)
    peaks_bytes = b"".join(struct.pack(">I", i) for i in range(n))
    pa = bytes([35 if b == "A" else 1 for b in seq])
    pc = bytes([35 if b == "C" else 1 for b in seq])
    pg = bytes([35 if b == "G" else 1 for b in seq])
    pt = bytes([35 if b == "T" else 1 for b in seq])
    base_bytes = seq.encode("ascii")
    spare_bytes = b"\x00" * (n * 3)
    return header + sample_block + peaks_bytes + pa + pc + pg + pt + base_bytes + spare_bytes


def test_guard_calibration_10_benign_long_traces_zero_false_positives() -> None:
    """10 distinct 25,000-char realistic cloning `<think>` traces incur 0 false-positive loop breaks."""
    enzymes = ["BsaI", "BsmBI", "EcoRI", "BamHI", "BglII", "NdeI", "NotI", "XhoI", "SpeI", "SalI"]
    vectors = ["pET28a", "pUC19", "pBAD18", "pGEX-6P-1", "pTwist-Kan", "pACYCDuet", "pRSFDuet", "pCDFDuet", "pBluescript", "pEGFP-N1"]
    genes = ["sfGFP", "mCherry", "lacZ", "cas9", "recA", "bla", "kanR", "oriP", "t7_term", "his6_tag", "mbp", "sumo"]
    tags = ["GGGGS3", "TEV", "3xFLAG", "TwinStrep", "His8", "GS_linker", "SUMO_tag", "HA_tag", "V5_tag"]
    buffers = ["rCutSmart", "NEBuffer r3.1", "NEBuffer r2.1", "T4 DNA Ligase Buffer", "Q5 High-Fidelity 2X MM"]
    overhangs = ["AATG", "GCTT", "TCCA", "CGGA", "AGGT", "CTAC", "TGGA", "GATC", "AATT", "CCGG", "GGCC", "ACGT"]
    polymerases = ["Q5", "Phusion Plus", "Platinum II Taq", "KOD One", "DreamTaq", "PrimeSTAR"]
    scenarios = [
        "SOE-PCR 4-fragment sfGFP-GGGGS3 fusion",
        "2-stage BsaI Entry Vector Golden Gate campaign",
        "Diagnostic triple digest separating orientation isomers",
        "Compatible BamHI+BglII hybrid scar + rSAP/PNK check",
        "Silent CDS BsaI domestication in bacterial ortholog",
        "Nanopore rotated whole-plasmid transposon QC",
        "Sanger .ab1 heterozygous double-peak triage",
        "Q5 mutagenesis introducing HindIII silent watermark",
        "NCBI homolog mining -> codon-check -> terminal clamp primers",
        "Wet-lab PCR + Gibson thermocycling pipetting mix verification",
    ]
    traces: list[str] = []
    hosts = ("E. coli DH5alpha", "E. coli BL21(DE3)", "B. subtilis 168", "P. aeruginosa PAO1", "S. cerevisiae BY4741")
    modalities = ("qPCR assay", "colony PCR screen", "MinION whole-plasmid QC", "Sanger forward+reverse verification", "gel shift confirmation")
    for idx in range(10):
        vec = vectors[idx]
        parts: list[str] = [f"Beginning {scenarios[idx]} campaign for vector `{vec}`.\n"]
        step_num = 1
        while sum(len(p) for p in parts) < 25_500:
            enz_a = enzymes[(idx + step_num) % len(enzymes)]
            enz_b = enzymes[(idx + step_num * 3 + 1) % len(enzymes)]
            gene = genes[(idx * 3 + step_num) % len(genes)]
            tag = tags[(idx + step_num * 2) % len(tags)]
            buf = buffers[(idx + step_num) % len(buffers)]
            ov = overhangs[(idx + step_num * 5) % len(overhangs)]
            pol = polymerases[(idx + step_num) % len(polymerases)]
            host = hosts[(idx + step_num * 2) % len(hosts)]
            mod = modalities[(idx + step_num * 3) % len(modalities)]
            coord_a = 120 + step_num * 37 + idx * 11
            coord_b = coord_a + 18 + (step_num % 7)
            tm_val = 58.2 + ((step_num * 3 + idx) % 14) * 0.4
            frag_len = 240 + step_num * 19
            phase = step_num % 11
            alt_notes = ("check", "verify", "confirm", "audit", "validate", "review", "screen")
            verb = alt_notes[(step_num + idx) % len(alt_notes)]
            if phase == 0:
                parts.append(
                    f"Eval #{step_num}: `{vec}` + `{gene}` + `{tag}` at "
                    f"{coord_a}..{coord_b} bp ({frag_len} bp); `{enz_a}`/`{enz_b}` stay outside ORF ({verb}). "
                )
            elif phase == 1:
                parts.append(
                    f"Sticky-end [{step_num}]: `{ov}` via `{enz_a}` in `{buf}` ({verb} >= {3 + step_num % 4} bp "
                    f"flank, {(75 + (step_num % 2) * 5)}C stop for {15 + (step_num % 3) * 5} min). "
                )
            elif phase == 2:
                parts.append(
                    f"Primer P{step_num}F/R ({pol}): {verb} Ta={tm_val:.1f}C on `{gene}`, "
                    f"GC={(42 + step_num % 17)}%, 3' dG=-6.{step_num % 9} kcal/mol ({21 + step_num % 38} nt). "
                )
            elif phase == 3:
                parts.append(
                    f"Gel check {step_num}: +construct gives [{frag_len + 910}, {coord_a + 320}] bp "
                    f"vs `{vec}` parental [{frag_len + 1540}, {coord_b + 110}] bp ({(0.8 + (step_num % 3) * 0.2):.1f}% TAE). "
                )
            elif phase == 4:
                parts.append(
                    f"Trace #{step_num}: `{vec}` pos {coord_a} (Q={32 + step_num % 18}) -> {verb} "
                    f"secondary ratio {(8 + step_num % 10)}% at codon {(step_num % 85) + 1} (`{tag}`). "
                )
            elif phase == 5:
                parts.append(
                    f"Mix #{step_num}: {(25.0 + step_num * 0.3):.1f} ng `{vec}` + "
                    f"{(1.5 + (step_num % 4) * 0.5):.1f}x `{gene}` insert in `{buf}` ({10 + (step_num % 3) * 10} uL). "
                )
            elif phase == 6:
                parts.append(
                    f"Domestication #{step_num}: mutate `{enz_b}` at {coord_b} bp inside `{gene}` "
                    f"for `{host}` without altering `{tag}` frame ({verb}). "
                )
            elif phase == 7:
                parts.append(
                    f"Cost check #{step_num}: `{gene}` + `{tag}` oligo tail is {28 + (step_num % 45)} nt; "
                    f"standard synthesis tier fits below 60 nt threshold before `{enz_a}` digest. "
                )
            elif phase == 8:
                parts.append(
                    f"QC plan #{step_num}: schedule `{mod}` on `{vec}` transformants in `{host}`, "
                    f"comparing `{enz_a}` single cut ({frag_len} bp) against uncut circular supercoiled band. "
                )
            elif phase == 9:
                parts.append(
                    f"Frame audit #{step_num}: reading frame across `{ov}` scar joins `{gene}` to `{tag}` "
                    f"at codon {12 + step_num % 70} with zero premature stop codons under `{pol}` fidelity. "
                )
            else:
                parts.append(
                    f"Control note #{step_num}: include parental `{vec}`, wrong-orientation clone, and no-template "
                    f"blank alongside `{mod}` sample #{step_num} ({buf}, {tm_val:.1f}C). "
                )
            step_num += 1
        trace_txt = "".join(parts)
        assert len(trace_txt) >= 25_000
        traces.append(trace_txt)

    false_positives = 0
    for trace in traces:
        guard = ReasoningLoopGuard()
        for delta in _chunk_text(trace, step=120):
            if guard.feed(delta) is not None:
                false_positives += 1
                break
        assert guard.tripped is False
    assert false_positives == 0


def test_reasoning_loop_guard_ngram_and_jaccard_triggers() -> None:
    """ReasoningLoopGuard catches exact >=48-char repeats and paraphrased 3-sentence Jaccard loops."""
    ngram_guard = ReasoningLoopGuard()
    block = "Re-examining the exact BsaI overhang junction at residue 1245 to confirm frame alignment; "
    tripped_reason: str | None = None
    for _ in range(5):
        res = ngram_guard.feed(block)
        if res is not None:
            tripped_reason = res
            break
    assert tripped_reason is not None
    assert "window" in tripped_reason

    jaccard_guard = ReasoningLoopGuard(ngram_len=120)
    paraphrased = [
        "Wait, let me verify the BsaI overhang junction frame orientation on plasmid pET28a carefully right now. ",
        "Wait, let me verify the BsaI overhang junction frame orientation on plasmid pET28a carefully again now. ",
        "Wait, let me verify the BsaI overhang junction frame orientation on plasmid pET28a carefully twice now. ",
    ]
    j_reason: str | None = None
    for sent in paraphrased:
        res = jaccard_guard.feed(sent)
        if res is not None:
            j_reason = res
            break
    assert j_reason is not None
    assert "Jaccard" in j_reason


async def test_fred_loop_guards_all_three_streams_and_stall_timeout(tmp_path: Path) -> None:
    """FredAgent enforces ReasoningLoopGuard on prose & synthesis, ToolCycleGuard on A<->B, and stall timeout."""
    rec = SequenceRecord.from_sequence("ATGGCTAGC" * 12, id="pTest", name="pTest", topology="circular")
    ctx = hydrate_workspace_context(workspace_root=tmp_path, open_records=[rec], active_construct_id="pTest")

    # 1) Looping visible prose stream -> aborts stream, closes response, falls back cleanly
    closed_prose = {"closed": False}

    class _LoopingProseStream:
        def __init__(self) -> None:
            self._idx = 0

        def __aiter__(self) -> _LoopingProseStream:
            return self

        async def __anext__(self) -> Any:
            if self._idx >= 8:
                raise StopAsyncIteration
            self._idx += 1
            return _make_mock_stream_chunk(
                content="Checking the same enzyme flank rule inside pTest over and over again! "
            )

        async def aclose(self) -> None:
            closed_prose["closed"] = True

    prose_client = types.SimpleNamespace(
        chat=types.SimpleNamespace(
            completions=types.SimpleNamespace(
                create=lambda **_kw: asyncio.sleep(0, result=_LoopingProseStream())
                if len(prose_calls) == 0
                else asyncio.sleep(0, result=_LoopingProseStream())
            )
        )
    )
    prose_calls: list[dict[str, Any]] = []

    class _ProseCompletions:
        async def create(self, **kwargs: Any) -> Any:
            prose_calls.append(kwargs)
            if len(prose_calls) == 1:
                return _LoopingProseStream()
            return types.SimpleNamespace(
                choices=[types.SimpleNamespace(message=types.SimpleNamespace(reasoning_content=None, content="Clean synthesis after prose loop abort.", tool_calls=None), delta=None)]
            )

    prose_client = types.SimpleNamespace(chat=types.SimpleNamespace(completions=_ProseCompletions()))
    agent_prose = FredAgent(workspace_root=tmp_path, client=prose_client)
    done_prose, events_prose = await agent_prose.run("check pTest", context=ctx)
    assert closed_prose["closed"] is True
    assert "Clean synthesis after prose loop abort." in done_prose.content
    assert any(isinstance(e, ThinkingDeltaEvent) for e in events_prose)

    # 2) Looping synthesis stream -> aborts synthesis, closes response, emits safe fallback
    synth_closed = {"closed": False}

    class _LoopingSynthStream:
        def __init__(self) -> None:
            self._idx = 0

        def __aiter__(self) -> _LoopingSynthStream:
            return self

        async def __anext__(self) -> Any:
            if self._idx >= 8:
                raise StopAsyncIteration
            self._idx += 1
            return _make_mock_stream_chunk(
                reasoning="Synthesizing repeated identical codon analysis over and over again without stopping! "
            )

        async def aclose(self) -> None:
            synth_closed["closed"] = True

    synth_calls = 0

    class _SynthLoopCompletions:
        async def create(self, **_kwargs: Any) -> Any:
            nonlocal synth_calls
            synth_calls += 1
            if synth_calls == 1:
                return types.SimpleNamespace(
                    choices=[
                        types.SimpleNamespace(
                            message=types.SimpleNamespace(
                                reasoning_content=None,
                                content=None,
                                tool_calls=[_make_tc_delta(0, "c1", "seq_inspect", '{"action":"overview"}')],
                            ),
                            delta=None,
                        )
                    ]
                )
            return _LoopingSynthStream()

    agent_synth = FredAgent(
        workspace_root=tmp_path,
        client=types.SimpleNamespace(chat=types.SimpleNamespace(completions=_SynthLoopCompletions())),
    )
    done_synth, _ = await agent_synth.run("inspect", context=ctx, max_steps=1)
    assert synth_closed["closed"] is True
    assert "ReasoningLoopGuard" in done_synth.content or "Tool" in done_synth.content

    # 3) ToolCycleGuard: unit check + FredAgent A <-> B oscillation breaks well before max_steps=12
    cguard = ToolCycleGuard()
    assert cguard.record_call("seq_inspect", {"action": "overview"})[0] == "ok"
    assert cguard.record_call("digest", {"enzymes": ["EcoRI"]})[0] == "ok"
    act_hint, hint_msg = cguard.record_call("seq_inspect", {"action": "overview"})
    assert act_hint == "hint" and hint_msg and "read_tool_docs" in hint_msg
    act_brk, brk_msg = cguard.record_call("digest", {"enzymes": ["EcoRI"]})
    assert act_brk == "break" and brk_msg and cguard.tripped is True

    osc_messages_seen: list[list[dict[str, Any]]] = []
    step_num = 0

    class _OscillatingCompletions:
        async def create(self, **kwargs: Any) -> Any:
            nonlocal step_num
            step_num += 1
            osc_messages_seen.append(list(kwargs["messages"]))
            if kwargs.get("tools") is None:
                return types.SimpleNamespace(
                    choices=[
                        types.SimpleNamespace(
                            message=types.SimpleNamespace(
                                reasoning_content=None,
                                content="Stopped oscillating cleanly before step limit.",
                                tool_calls=None,
                            ),
                            delta=None,
                        )
                    ]
                )
            if step_num % 2 == 1:
                tc = _make_tc_delta(0, f"call_{step_num}", "seq_inspect", '{"action":"overview"}')
            else:
                tc = _make_tc_delta(0, f"call_{step_num}", "digest", '{"enzymes":["EcoRI"]}')
            return types.SimpleNamespace(
                choices=[
                    types.SimpleNamespace(
                        message=types.SimpleNamespace(reasoning_content=None, content=None, tool_calls=[tc]),
                        delta=None,
                    )
                ]
            )

    agent_osc = FredAgent(
        workspace_root=tmp_path,
        client=types.SimpleNamespace(chat=types.SimpleNamespace(completions=_OscillatingCompletions())),
    )
    done_osc, _ = await agent_osc.run("loop tools", context=ctx, max_steps=12)
    assert done_osc.steps < 12
    assert "Stopped oscillating cleanly" in done_osc.content
    tool_msgs = [
        m["content"]
        for m in osc_messages_seen[-1]
        if m.get("role") == "tool" and "guard_hint" in str(m.get("content", ""))
    ]
    assert tool_msgs

    # 4) Hung inference stream -> chunk_stall_timeout_s aborts promptly and closes iterator
    stalled_closed = {"closed": False}

    class _StallingStream:
        def __aiter__(self) -> _StallingStream:
            return self

        async def __anext__(self) -> Any:
            await asyncio.sleep(5.0)
            return _make_mock_stream_chunk(content="never")

        async def aclose(self) -> None:
            stalled_closed["closed"] = True

    stall_calls = 0

    class _StallCompletions:
        async def create(self, **_kwargs: Any) -> Any:
            nonlocal stall_calls
            stall_calls += 1
            if stall_calls == 1:
                return _StallingStream()
            return types.SimpleNamespace(
                choices=[
                    types.SimpleNamespace(
                        message=types.SimpleNamespace(
                            reasoning_content=None,
                            content="Recovered after inference chunk timeout.",
                            tool_calls=None,
                        ),
                        delta=None,
                    )
                ]
            )

    agent_stall = FredAgent(
        workspace_root=tmp_path,
        client=types.SimpleNamespace(chat=types.SimpleNamespace(completions=_StallCompletions())),
        chunk_stall_timeout_s=0.05,
    )
    t0 = time.monotonic()
    done_stall, _ = await agent_stall.run("check stall", context=ctx)
    elapsed = time.monotonic() - t0
    assert elapsed < 1.5
    assert stalled_closed["closed"] is True
    assert "Recovered after inference chunk timeout." in done_stall.content


async def test_qwen_sampling_profiles_and_skill_progressive_disclosure(tmp_path: Path) -> None:
    """Qwen presets forward sampling extra_body selectively; prompt stays lean while load_skill hydrates full playbooks."""
    repo_root = find_repo_root(Path(__file__))
    assert repo_root is not None

    # UI config guard sync check
    cfg = load_ui_config(repo_root)
    assert cfg.sequence_view.bases_per_row_mode == "auto_fit_10"
    assert cfg.fred_guards.max_thinking_chars == 32_000
    assert cfg.fred_guards.chunk_stall_timeout_s == 45.0

    # Lean prompt + 8 curated skills
    base_prompt = load_fred_system_prompt(repo_root)
    assert ATTRIBUTION in base_prompt
    assert len(base_prompt.split()) < 800

    sreg = SkillRegistry.discover(workspace_root=repo_root)
    assert set(REQUIRED_SKILLS) <= set(sreg.list_ids())
    for sid in REQUIRED_SKILLS:
        spec = sreg.get(sid)
        assert ATTRIBUTION in spec.body
        assert spec.path is not None and spec.path.with_suffix(".html").is_file()

    # Compact tools stay cleanly under 36,000 char budget with domain properties intact
    compact_tools = build_compact_agent_tools(ToolRegistry.discover())
    assert len(json.dumps(compact_tools)) < 36_000

    # Check Qwen profiles in configs/llm_profiles.toml
    local_qwen = load_llm_profile("local_openai_compat", workspace_root=repo_root)
    assert local_qwen.temperature == 0.6
    assert local_qwen.top_p == 0.95
    assert local_qwen.presence_penalty == 0.0
    assert local_qwen.extra_body["top_k"] == 20
    assert local_qwen.extra_body["min_p"] == 0.0
    assert local_qwen.extra_body["repetition_penalty"] == 1.0

    scicore = load_llm_profile("scicore_openai_compat", workspace_root=repo_root)
    assert scicore.temperature == 0.6
    assert scicore.top_p == 0.95
    assert scicore.extra_body["top_k"] == 20

    fast_qwen = load_llm_profile("local_qwen_fast_tools", workspace_root=repo_root)
    assert fast_qwen.temperature == 0.2
    assert fast_qwen.top_p == 0.85
    assert fast_qwen.extra_body["chat_template_kwargs"]["enable_thinking"] is False

    # Inspect OpenAI kwargs passed by FredAgent for scicore Qwen profile AND clean OpenAI hosted profile
    captured_kwargs: list[dict[str, Any]] = []
    call_idx = 0

    class _SkillAndKwargCompletions:
        async def create(self, **kwargs: Any) -> Any:
            nonlocal call_idx
            call_idx += 1
            captured_kwargs.append(kwargs)
            if call_idx == 1:
                tc = _make_tc_delta(0, "sk1", "load_skill", '{"skill_id":"multistage_cloning"}')
                return types.SimpleNamespace(
                    choices=[
                        types.SimpleNamespace(
                            message=types.SimpleNamespace(reasoning_content=None, content=None, tool_calls=[tc]),
                            delta=None,
                        )
                    ]
                )
            return types.SimpleNamespace(
                choices=[
                    types.SimpleNamespace(
                        message=types.SimpleNamespace(reasoning_content=None, content="Loaded multistage_cloning skill.", tool_calls=None),
                        delta=None,
                    )
                ]
            )

    agent = FredAgent(
        workspace_root=repo_root,
        profile=scicore,
        client=types.SimpleNamespace(chat=types.SimpleNamespace(completions=_SkillAndKwargCompletions())),
    )
    rec = SequenceRecord.from_sequence("ATGGTGAGCAAGGGCGAGGAG" * 5, id="pGFP", name="pGFP")
    ctx = hydrate_workspace_context(workspace_root=repo_root, open_records=[rec], active_construct_id="pGFP")
    sys_msg = build_system_message(base_prompt, ctx, [t.manifest.id for t in ToolRegistry.discover().list_tools()])
    assert "multistage_cloning" in sys_msg

    done, events = await agent.run("Plan 6 variants", context=ctx)
    assert done.tool_calls_count == 1
    assert captured_kwargs[0]["temperature"] == 0.6
    assert captured_kwargs[0]["top_p"] == 0.95
    assert captured_kwargs[0]["presence_penalty"] == 0.0
    assert captured_kwargs[0]["extra_body"]["top_k"] == 20

    finished = [e for e in events if isinstance(e, ToolCallFinishedEvent)]
    assert len(finished) == 1 and finished[0].tool_id == "load_skill"
    assert finished[0].result is not None
    assert "Entry-Vector" in finished[0].result["instructions"] or "cloning_strategy" in finished[0].result["instructions"]
    compacted_skill = compact_tool_result_for_llm("load_skill", finished[0].result)
    assert "instructions" in compacted_skill and len(compacted_skill["instructions"]) > 200

    # Verify hosted OpenAI URL does not emit vLLM-only extra_body
    captured_hosted: list[dict[str, Any]] = []

    class _HostedCompletions:
        async def create(self, **kwargs: Any) -> Any:
            captured_hosted.append(kwargs)
            return types.SimpleNamespace(
                choices=[
                    types.SimpleNamespace(
                        message=types.SimpleNamespace(reasoning_content=None, content="ok", tool_calls=None),
                        delta=None,
                    )
                ]
            )

    hosted_profile = LLMProfile(
        name="openai_gpt",
        base_url="https://api.openai.com/v1",
        model="gpt-5-mini",
        temperature=0.2,
        extra_body={"top_k": 20},
    )
    agent_hosted = FredAgent(
        workspace_root=repo_root,
        profile=hosted_profile,
        client=types.SimpleNamespace(chat=types.SimpleNamespace(completions=_HostedCompletions())),
    )
    await agent_hosted.run("hi", context=ctx)
    assert "extra_body" not in captured_hosted[0]


def test_workspace_selection_enrichment_inspect_selection_and_resolver(tmp_path: Path) -> None:
    """Selection hydration, auto-injected `seq_inspect(inspect_selection)`, and `construct_resolver` work together."""
    dna = "AAATGAATTCGGATCCATGGTGTCCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCTAA"  # contains EcoRI + BamHI
    rec = SequenceRecord.from_sequence(
        dna,
        id="pSel",
        name="pSel",
        topology="circular",
        features=[Feature(id="f_cds", label="GFP_N", type="CDS", start=16, end=len(dna), strand=1)],
        primers=[Primer(id="p1", name="fwd_sel", sequence="GAATTCGGATCCATGGTGTCC", start=4, end=25, strand=1)],
    )
    ctx = hydrate_workspace_context(
        workspace_root=tmp_path,
        open_records=[rec],
        active_construct_id="pSel",
        selection=(4, 28),
        selection_strand=-1,
    )
    assert ctx.selection_strand == -1
    assert ctx.selection_summary is not None
    assert ctx.selection_summary["start_1based"] == 5
    assert ctx.selection_summary["end_1based"] == 28
    assert ctx.selection_summary["length_bp"] == 24
    assert ctx.selection_summary["aa_count"] == 8
    assert ctx.selection_summary["tm_c"] is not None
    assert len(ctx.selection_summary["dna_preview"]) == 24
    assert any(f["id"] == "f_cds" for f in ctx.selection_summary["overlapping_features"])

    fred = FredAgent(workspace_root=tmp_path)
    status, payload, err = fred._dispatch_tool(
        "seq_inspect",
        {"action": "inspect_selection"},
        parent_run_id="t_sel",
        active_context=ctx,
    )
    assert status == "ok" and err is None and payload is not None
    sel_out = payload["output"]["selection"]
    assert sel_out["start_0based"] == 4 and sel_out["end_0based"] == 28
    assert sel_out["strand"] == -1
    assert any(c["enzyme"] == "EcoRI" for c in sel_out["cut_sites"])

    # construct_resolver handles soe_pcr, align (reference, query, sequences, reads), and enzyme_info
    open_map = {rec.id: rec.model_dump(mode="json", by_alias=True)}
    soe_inp, _ = resolve_construct_inputs("soe_pcr", {"record_ids": ["pSel", "pSel"]}, open_map)
    assert len(soe_inp["records"]) == 2

    align_inp, _ = resolve_construct_inputs(
        "align",
        {"action": "verify_plasmid", "reads": ["pSel"]},
        open_map,
        active_construct_id="pSel",
    )
    assert isinstance(align_inp.get("reference"), dict) and align_inp["reference"]["id"] == "pSel"
    assert isinstance(align_inp.get("reads"), list) and isinstance(align_inp["reads"][0], dict)

    enz_inp, _ = resolve_construct_inputs("enzyme_info", {"action": "lookup", "enzymes": ["BsaI"]}, open_map)
    assert enz_inp == {"action": "lookup", "enzymes": ["BsaI"]}

    # construct_resolver resolves open constructs and "active" in primer_design background_construct_ids
    rec_bg = SequenceRecord.from_sequence("ATGGTGAGCAAGGGCGAGGAG" * 4, id="pHostBg", name="pHostBg")
    open_multi = {**open_map, "pHostBg": rec_bg.model_dump(mode="json", by_alias=True)}
    pd_inp, pd_notes = resolve_construct_inputs(
        "primer_design",
        {"construct_id": "active", "background_construct_ids": ["active", "pHostBg", "pUC19"]},
        open_multi,
        active_construct_id="pSel",
    )
    assert pd_inp["background_construct_ids"] == ["pUC19"]
    assert len(pd_inp["background_sequences"]) == 1
    assert any("pHostBg" in n for n in pd_notes)

    # Fred system prompt includes workspace-first search reminder
    repo_root = find_repo_root(Path(__file__))
    prompt_text = load_fred_system_prompt(repo_root)
    assert "workspace_ops.list_files" in prompt_text
    assert "vector_library" in prompt_text
    sys_msg = build_system_message("Custom base", ctx, ["workspace_ops", "connectors"])
    assert "workspace_ops.list_files" in sys_msg
    assert "vector_library" in sys_msg


def test_daemon_mcp_streamable_http_enzymes_and_trace_uploads(tmp_path: Path) -> None:
    """Verify `/mcp` SSE + `Mcp-Session-Id`, `/api/enzymes`, and `.ab1`/`.scf`/`.fastq` uploads."""
    app = create_daemon_app(token="w6-tok", workspace_root=tmp_path)
    client = TestClient(app)
    hdrs = {"Authorization": "Bearer w6-tok"}

    # Streamable HTTP /mcp initialize -> returns Mcp-Session-Id header
    init = client.post(
        "/mcp",
        headers=hdrs,
        json={
            "jsonrpc": "2.0",
            "id": 1,
            "method": "initialize",
            "params": {"protocolVersion": "2025-03-26"},
        },
    )
    assert init.status_code == 200
    sess_id = init.headers.get("Mcp-Session-Id")
    assert sess_id and sess_id.startswith("nkl-mcp-")
    assert init.json()["result"]["protocolVersion"] == "2025-03-26"

    # Notification returns 202 with session header
    notif = client.post(
        "/mcp/",
        headers={**hdrs, "Mcp-Session-Id": sess_id},
        json={"jsonrpc": "2.0", "method": "notifications/initialized"},
    )
    assert notif.status_code == 202
    assert notif.headers.get("Mcp-Session-Id") == sess_id

    # GET /mcp with Accept: text/event-stream returns SSE stream + Mcp-Session-Id
    sse_get = client.get(
        "/mcp",
        headers={**hdrs, "Mcp-Session-Id": sess_id, "Accept": "text/event-stream"},
    )
    assert sse_get.status_code == 200
    assert "text/event-stream" in sse_get.headers.get("content-type", "")
    assert sse_get.headers.get("Mcp-Session-Id") == sess_id
    assert ": ping" in sse_get.text

    # Wave 5 plain GET /mcp backwards compatibility still 200 JSON
    plain_get = client.get("/mcp?token=w6-tok")
    assert plain_get.status_code == 200
    assert plain_get.json()["status"] == "ok"

    # DELETE /mcp terminates session
    del_resp = client.delete("/mcp", headers={**hdrs, "Mcp-Session-Id": sess_id})
    assert del_resp.status_code == 200
    assert del_resp.json()["terminated_session_id"] == sess_id

    # /api/enzymes presets
    enz_common = client.get("/api/enzymes?preset=common", headers=hdrs)
    assert enz_common.status_code == 200
    common_names = {e["name"] for e in enz_common.json()["enzymes"]}
    assert {"EcoRI", "BamHI", "BsaI", "NdeI"} <= common_names

    enz_iis = client.get("/api/enzymes?preset=type_iis", headers=hdrs)
    assert enz_iis.status_code == 200
    iis_names = {e["name"] for e in enz_iis.json()["enzymes"]}
    assert {"BsaI", "BsmBI"} <= iis_names
    assert "EcoRI" not in iis_names

    enz_all = client.get("/api/enzymes?preset=all", headers=hdrs)
    assert enz_all.status_code == 200 and enz_all.json()["count"] >= 500
    assert client.get("/api/enzymes?preset=bogus_preset", headers=hdrs).status_code == 400

    # Uploads: .fastq, .ab1, .scf via /api/sequences/open
    fastq_payload = "@read1\nATGGCTAGCGAATTC\n+\nIIIIIIIIIIIIIII\n"
    fq_res = client.post(
        "/api/sequences/open",
        headers=hdrs,
        json={"filename": "sample.fastq", "content_base64": base64.b64encode(fastq_payload.encode()).decode()},
    )
    assert fq_res.status_code == 200
    assert fq_res.json()["record"]["current"]["length"] == 15

    ab1_raw = build_synthetic_abif_bytes("ATGGCTAGCGAATTC")
    ab1_res = client.post(
        "/api/sequences/open",
        headers=hdrs,
        json={"filename": "clone1.ab1", "content_base64": base64.b64encode(ab1_raw).decode()},
    )
    assert ab1_res.status_code == 200
    assert ab1_res.json()["record"]["current"]["length"] == 15

    scf_raw = _build_minimal_scf_v3_bytes("ATGGCTAG")
    scf_res = client.post(
        "/api/sequences/open",
        headers=hdrs,
        json={"filename": "clone1.scf", "content_base64": base64.b64encode(scf_raw).decode()},
    )
    assert scf_res.status_code == 200
    assert scf_res.json()["record"]["current"]["length"] == 8


async def test_opencode_config_ndjson_parsers_auth_abort_and_bwrap_scripts(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Verify OpenCode permissions, NDJSON -> FredEvent conversion, plain stdout compat, <1s auth abort, and bwrap wrappers."""
    # 1) OPENCODE_CONFIG_CONTENT named-agent permissions + stdio option
    cfg_http = json.loads(
        build_opencode_config_content(
            "http://127.0.0.1:8765/mcp",
            daemon_token="tok-1",
            agent_arg="opencode-scicore",
        )
    )
    assert cfg_http["mcp"]["nuklain"]["type"] == "remote"
    assert cfg_http["mcp"]["nuklain"]["timeout"] == 15000
    assert cfg_http["permission"]["nuklain*"] == "allow"
    assert cfg_http["agent"]["opencode-scicore"]["permission"]["nuklain*"] == "allow"
    assert cfg_http["agent"]["opencode-scicore"]["tools"]["nuklain*"] is True

    cfg_stdio = json.loads(
        build_opencode_config_content(
            stdio_command=["nkl", "mcp", "--attach-ui", "--workspace", str(tmp_path)],
            agent_arg="opencode-local",
        )
    )
    assert cfg_stdio["mcp"]["nuklain"]["type"] == "local"
    assert cfg_stdio["mcp"]["nuklain"]["command"][:3] == ["nkl", "mcp", "--attach-ui"]

    # 2) NDJSON parser + plain-text preservation
    assert parse_cli_ndjson_line("plain stdout message") is None
    assert parse_cli_ndjson_line('{"daemon": "http://127.0.0.1:8765", "mcp": "http://127.0.0.1:8765/mcp"}') is None
    assert strip_ansi_and_tui("\x1b[32m╭──\n│ Hello \x1b[1mWorld\x1b[0m\n╰──") == "Hello World"

    ndjson_script = tmp_path / "mock_cli_ndjson.py"
    ndjson_script.write_text(
        "import json\n"
        "events = [\n"
        "  {'type': 'step_start', 'timestamp': 1},\n"
        "  {'type': 'reasoning', 'part': {'text': 'Checking EcoRI sites'}},\n"
        "  {'type': 'tool_use', 'part': {'callID': 'c1', 'tool': 'nuklain_seq_inspect', 'state': {'status': 'completed', 'input': {'action': 'overview'}, 'output': {'length': 4200}}}},\n"
        "  {'type': 'text', 'part': {'text': '\\x1b[36mConstruct length is 4200 bp.\\x1b[0m'}},\n"
        "  {'type': 'content_block_delta', 'delta': {'type': 'text_delta', 'text': 'Done.'}},\n"
        "]\n"
        "for e in events:\n"
        "    print(json.dumps(e), flush=True)\n",
        encoding="utf-8",
    )
    agents_dir = tmp_path / ".nuklain" / "agents"
    agents_dir.mkdir(parents=True)
    (agents_dir / "mock-ndjson.md").write_text(
        "---\n"
        "name: mock-ndjson\n"
        "title: Mock NDJSON\n"
        "description: Mock OpenCode/agy NDJSON CLI\n"
        "driver: cli_agent\n"
        "sandbox: direct\n"
        f"binary: {sys.executable}\n"
        f"agent_arg: {ndjson_script}\n"
        "attach_mcp: false\n"
        "---\n\n"
        f"{ATTRIBUTION}\n",
        encoding="utf-8",
    )
    fred = FredAgent(workspace_root=tmp_path)
    done_nd, evs_nd = await fred.run("inspect", agent_name="mock-ndjson")
    assert any(isinstance(e, ReasoningDeltaEvent) and "EcoRI" in e.text for e in evs_nd)
    assert any(isinstance(e, ToolCallStartedEvent) and e.tool_id == "nuklain_seq_inspect" for e in evs_nd)
    assert any(isinstance(e, ToolCallFinishedEvent) and e.status == "ok" for e in evs_nd)
    assert "Construct length is 4200 bp." in done_nd.content
    assert "\x1b[" not in done_nd.content

    # 3) Auth prompt early-abort in < 1.0 s (without trailing newline, hanging afterward)
    auth_script = tmp_path / "mock_auth_hang.py"
    auth_script.write_text(
        "import sys, time\n"
        "sys.stdout.write('Please login at https://accounts.google.com/o/oauth2/auth')\n"
        "sys.stdout.flush()\n"
        "time.sleep(15)\n",
        encoding="utf-8",
    )
    auth_defn = AgentDefinition(
        manifest=AgentManifest(
            name="agy-auth-test",
            title="Agy Auth Test",
            description="Test immediate auth abort",
            driver="cli_agent",
            sandbox="direct",
            binary=sys.executable,
            agent_arg=str(auth_script),
            timeout_s=15.0,
        )
    )
    runner = CliAgentRunner()
    t0 = time.monotonic()
    with pytest.raises(AgentAuthRequired):
        async for _item in runner.stream(auth_defn, "hello", workspace_root=tmp_path):
            pass
    assert (time.monotonic() - t0) < 1.5

    # 4) nkl-agy-bwrap.sh & nkl-opencode-bwrap.sh dry-run & host MCP merge non-mutation check
    repo_root = find_repo_root(Path(__file__))
    assert repo_root is not None
    fake_home = tmp_path / "fake_home"
    (fake_home / ".gemini" / "config").mkdir(parents=True)
    host_mcp = fake_home / ".gemini" / "config" / "mcp_config.json"
    host_original = json.dumps({"mcpServers": {"user_custom": {"url": "http://localhost:9999/mcp"}}})
    host_mcp.write_text(host_original, encoding="utf-8")
    (fake_home / ".gemini" / "antigravity-cli").mkdir(parents=True)
    (fake_home / ".gemini" / "antigravity-cli" / "antigravity-oauth-token").write_text("tok", encoding="utf-8")

    target_dir = tmp_path / ".nuklain" / "agent_work"
    dry_env = dict(os.environ)
    dry_env.update(
        {
            "HOME": str(fake_home),
            "NUKLAIN_WORKSPACE_ROOT": str(tmp_path),
            "NUKLAIN_TARGET_DIR": str(target_dir),
            "NUKLAIN_BWRAP_DRY_RUN": "1",
            "NUKLAIN_AGENT_BINARY": sys.executable,
            "NUKLAIN_AGENT_ARG": "antigravity-flash",
            "NUKLAIN_MCP_URL": "http://127.0.0.1:8765/mcp",
            "NUKLAIN_DAEMON_TOKEN": "tok-bwrap",
            "NUKLAIN_ALLOW_DBUS_KEYRING": "1",
            "DBUS_SESSION_BUS_ADDRESS": "unix:path=/tmp/fake-dbus",
            "GEMINI_API_KEY": "gm-secret-xyz",
        }
    )
    agy_dry = subprocess.run(
        [str(repo_root / "scripts" / "agents" / "nkl-agy-bwrap.sh"), "check"],
        env=dry_env,
        capture_output=True,
        text=True,
        check=True,
    )
    agy_lines = agy_dry.stdout.splitlines()
    assert f"{fake_home}/.gemini/config/mcp_config.json" in agy_lines
    assert "/tmp/.nkl-agy-host-ro/antigravity-cli/antigravity-oauth-token" in agy_lines
    assert "--output-format" in agy_lines and "stream-json" in agy_lines
    assert "DBUS_SESSION_BUS_ADDRESS" in agy_lines
    assert "GEMINI_API_KEY" in agy_lines
    assert host_mcp.read_text(encoding="utf-8") == host_original

    oc_dry = subprocess.run(
        [str(repo_root / "scripts" / "agents" / "nkl-opencode-bwrap.sh"), "check"],
        env=dry_env,
        capture_output=True,
        text=True,
        check=True,
    )
    oc_lines = oc_dry.stdout.splitlines()
    assert "--format" in oc_lines and "json" in oc_lines


async def test_agent_doctor_cli_and_daemon_routes_missing_vs_ready(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """`nkl agent doctor --json` and `/api/agents/*/doctor` accurately distinguish missing vs ready setups."""
    fake_home = tmp_path / "doctor_home"
    fake_home.mkdir(parents=True)
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: fake_home))
    monkeypatch.setenv("HOME", str(fake_home))
    monkeypatch.setenv("PATH", "/usr/bin:/bin")
    for k in ("GEMINI_API_KEY", "GOOGLE_API_KEY", "LLM_PLATFORM_API_KEY"):
        monkeypatch.delenv(k, raising=False)
    monkeypatch.setattr("nuklain.agents.schema.keyring.get_password", lambda *_a: None)

    # 1) Missing setup: no agy binary, no GEMINI_API_KEY/OAuth
    report_missing = await diagnose_agent("agy-flash", workspace_root=tmp_path)
    assert report_missing.ready is False
    assert report_missing.binary_found is False
    assert report_missing.credentials_ok is False
    assert report_missing.login_commands

    # 2) Ready setup: fake agy in ~/.local/bin, GEMINI_API_KEY, fake bwrap if needed, live daemon probe
    bin_dir = fake_home / ".local" / "bin"
    bin_dir.mkdir(parents=True)
    fake_agy = bin_dir / "agy"
    fake_agy.write_text("#!/bin/sh\necho ok\n", encoding="utf-8")
    fake_agy.chmod(stat.S_IRWXU)

    monkeypatch.setenv("GEMINI_API_KEY", "gm-never-leak-token")
    if subprocess.run(["which", "bwrap"], capture_output=True, check=False).returncode != 0:
        fake_bwrap = bin_dir / "bwrap"
        fake_bwrap.write_text("#!/bin/sh\necho ok\n", encoding="utf-8")
        fake_bwrap.chmod(stat.S_IRWXU)
        monkeypatch.setenv("PATH", f"{bin_dir}:/usr/bin:/bin")

    app = create_daemon_app(token="doc-tok", workspace_root=tmp_path)
    client = TestClient(app)
    hdrs = {"Authorization": "Bearer doc-tok"}

    doc_post = client.post("/api/agents/agy-flash/doctor", headers=hdrs)
    assert doc_post.status_code == 200
    payload = doc_post.json()
    assert payload["binary_found"] is True
    assert payload["credentials_ok"] is True
    assert payload["mcp_ok"] is True
    assert payload["ready"] is True
    assert "gm-never-leak-token" not in json.dumps(payload)

    doc_all = client.get("/api/agents/doctor", headers=hdrs)
    assert doc_all.status_code == 200 and doc_all.json()["count"] >= 6

    ok_cred, _ = has_agy_credentials()
    assert ok_cred is True

    # CLI `nkl agent doctor agy-flash --json`
    nkl_bin = str(Path(sys.executable).with_name("nkl"))
    cli_proc = subprocess.run(
        [nkl_bin, "agent", "doctor", "agy-flash", "--workspace", str(tmp_path), "--json"],
        env={**os.environ, "HOME": str(fake_home), "GEMINI_API_KEY": "gm-never-leak-token"},
        capture_output=True,
        text=True,
        check=True,
    )
    cli_json = json.loads(cli_proc.stdout)
    assert cli_json["agent"] == "agy-flash"
    assert cli_json["binary_found"] is True
    assert cli_json["credentials_ok"] is True
    assert "gm-never-leak-token" not in cli_proc.stdout


def test_agy_stream_json_and_bwrap_sandbox_defaults_and_opencode_project_mcp(
    tmp_path: Path,
) -> None:
    """Verify `agy --output-format stream-json` events, default `bwrap` hostname/no-DBus, and OpenCode v2 `opencode.json` staging."""
    # 1) agy stream-json event schema
    assert parse_cli_ndjson_line('{"event":"init","conversation_id":"c1"}') == [{"kind": "ignore"}]
    step_txt = parse_cli_ndjson_line(
        json.dumps(
            {
                "event": "step_update",
                "step_update": {
                    "step_index": 1,
                    "state": "ACTIVE",
                    "step_type": "agent_response",
                    "thinking_delta": "Planning",
                    "text_delta": "OK",
                },
            }
        )
    )
    assert step_txt == [
        {"kind": "reasoning", "text": "Planning"},
        {"kind": "text", "delta": "OK"},
    ]
    tool_done = parse_cli_ndjson_line(
        json.dumps(
            {
                "event": "step_update",
                "step_update": {
                    "step_index": 2,
                    "call_id": "mc1",
                    "state": "DONE",
                    "step_type": "call_mcp_tool",
                    "tool_name": "nuklain_ui_control",
                    "duration_seconds": 0.125,
                    "output": {"status": "ok"},
                },
            }
        )
    )
    assert tool_done is not None and tool_done[0]["kind"] == "tool_end"
    assert tool_done[0]["duration_ms"] == pytest.approx(125.0)
    assert parse_cli_ndjson_line(
        '{"event":"result","result":{"status":"SUCCESS","response":"Done\\n"}}'
    ) == [{"kind": "result_text", "text": "Done\n"}]
    auth_res = parse_cli_ndjson_line(
        '{"event":"result","result":{"status":"ERROR","error":"authentication failed or timed out","finished_reason":"error"}}'
    )
    assert auth_res is not None and auth_res[0]["kind"] == "auth_required"

    # 2) nkl-agy-bwrap.sh default identity matches standalone `agy-bwrap` (no DBus, --hostname sandbox, ?token=)
    repo_root = find_repo_root(Path(__file__))
    assert repo_root is not None
    fake_home = tmp_path / "agy_home"
    (fake_home / ".gemini" / "config").mkdir(parents=True)
    target_dir = tmp_path / ".nuklain" / "agent_work"
    env_agy = {
        "PATH": os.environ.get("PATH", "/usr/bin:/bin"),
        "HOME": str(fake_home),
        "NUKLAIN_WORKSPACE_ROOT": str(tmp_path),
        "NUKLAIN_TARGET_DIR": str(target_dir),
        "NUKLAIN_BWRAP_DRY_RUN": "1",
        "NUKLAIN_AGENT_BINARY": sys.executable,
        "NUKLAIN_AGENT_ARG": "antigravity-pro",
        "NUKLAIN_MCP_URL": "http://127.0.0.1:8765/mcp",
        "NUKLAIN_DAEMON_TOKEN": "tok-agy",
        "DBUS_SESSION_BUS_ADDRESS": "unix:path=/tmp/should-not-forward",
    }
    agy_proc = subprocess.run(
        [str(repo_root / "scripts" / "agents" / "nkl-agy-bwrap.sh"), "check"],
        env=env_agy,
        capture_output=True,
        text=True,
        check=True,
    )
    agy_lines = agy_proc.stdout.splitlines()
    assert "--unshare-all" in agy_lines
    assert "--share-net" in agy_lines
    assert "--hostname" in agy_lines and "sandbox" in agy_lines
    assert "DBUS_SESSION_BUS_ADDRESS" not in agy_lines
    assert "/etc" not in agy_lines

    # Non-dry run using stub `bwrap` verifies staged `?token=` URL inside mcp_config.json
    stub_bwrap = tmp_path / "stub_bwrap.py"
    stub_bwrap.write_text("#!/usr/bin/env python3\nimport os, sys\nprint(os.environ.get('OPENCODE_CONFIG_CONTENT', ''))\n", encoding="utf-8")
    stub_bwrap.chmod(stat.S_IRWXU)
    env_agy_stage = {**env_agy, "NUKLAIN_BWRAP_DRY_RUN": "0", "NUKLAIN_BWRAP_BIN": str(stub_bwrap)}
    subprocess.run(
        [str(repo_root / "scripts" / "agents" / "nkl-agy-bwrap.sh"), "check"],
        env=env_agy_stage,
        capture_output=True,
        text=True,
        check=True,
    )
    staged_agy_mcp = json.loads((target_dir / ".agents" / "mcp_config.json").read_text(encoding="utf-8"))
    assert staged_agy_mcp["mcpServers"]["nuklain"]["url"] == "http://127.0.0.1:8765/mcp?token=tok-agy"

    # 3) nkl-opencode-bwrap.sh stages clean OpenCode v2 `<target>/opencode.json` & resets v1 OPENCODE_CONFIG_CONTENT
    oc_env = {
        "PATH": os.environ.get("PATH", "/usr/bin:/bin"),
        "HOME": str(fake_home),
        "NUKLAIN_WORKSPACE_ROOT": str(tmp_path),
        "NUKLAIN_TARGET_DIR": str(target_dir),
        "NUKLAIN_BWRAP_DRY_RUN": "0",
        "NUKLAIN_BWRAP_BIN": str(stub_bwrap),
        "NUKLAIN_AGENT_BINARY": sys.executable,
        "NUKLAIN_AGENT_ARG": "opencode-local",
        "NUKLAIN_MCP_URL": "http://127.0.0.1:8765/mcp",
        "NUKLAIN_DAEMON_TOKEN": "tok-oc",
        "OPENCODE_CONFIG_CONTENT": '{"agent":{"opencode-local":{"tools":{"nuklain*":true}}}}',
    }
    oc_proc = subprocess.run(
        [str(repo_root / "scripts" / "agents" / "nkl-opencode-bwrap.sh"), "check"],
        env=oc_env,
        capture_output=True,
        text=True,
        check=True,
    )
    assert oc_proc.stdout.strip() == '{"snapshot":false}'
    staged_oc = json.loads((target_dir / "opencode.json").read_text(encoding="utf-8"))
    assert staged_oc["mcp"]["nuklain"]["type"] == "remote"
    assert staged_oc["mcp"]["nuklain"]["url"] == "http://127.0.0.1:8765/mcp?token=tok-oc"
    assert staged_oc["mcp"]["nuklain"]["headers"]["Authorization"] == "Bearer tok-oc"
    assert staged_oc["mcp"]["nuklain"]["enabled"] is True


def test_ui_control_open_construct_content_sniff_and_live_ws_broadcast(tmp_path: Path) -> None:
    """`ui_control(open_construct)` sniffs misnamed `.fasta` `.nkl` JSON and broadcasts live WS state from `/mcp` and `/api/tools/*`."""
    rec_first = SequenceRecord.from_sequence("ATGGCTAGC" * 6, id="pFirst", name="pFirst", topology="circular")
    rec_pbad = SequenceRecord.from_sequence("ATGACCATGATTACGCCAAGC" * 8, id="ligated_product", name="pBAD24_Hcp2_only", topology="circular")
    (tmp_path / "pFirst.nkl").write_text(rec_first.model_dump_json(indent=2), encoding="utf-8")
    # Misnamed `.fasta` containing valid `.nkl/1.0` JSON
    (tmp_path / "pBAD24_Hcp2_only.fasta").write_text(rec_pbad.model_dump_json(indent=2), encoding="utf-8")

    app = create_daemon_app(token="ws-tok", workspace_root=tmp_path)
    client = TestClient(app)
    hdrs = {"Authorization": "Bearer ws-tok"}

    with client.websocket_connect("/ws/fred?token=ws-tok") as ws:
        # 1) Open pFirst via POST /api/tools/ui_control
        r1 = client.post(
            "/api/tools/ui_control",
            headers=hdrs,
            json={"input": {"action": "open_construct", "path": "pFirst.nkl"}, "surface": "mcp"},
        )
        assert r1.status_code == 200
        ev1_rec = ws.receive_json()
        ev1_cmd = ws.receive_json()
        assert ev1_rec["type"] == "construct_updated"
        assert ev1_rec["record"]["id"] == "pFirst"
        assert ev1_cmd["type"] == "ui_command"
        assert ev1_cmd["command"]["construct_id"] == "pFirst"

        # 2) Open misnamed `pBAD24_Hcp2_only.fasta` via prefix `"pBAD24"` on Streamable HTTP POST /mcp
        r2 = client.post(
            "/mcp",
            headers=hdrs,
            json={
                "jsonrpc": "2.0",
                "id": 99,
                "method": "tools/call",
                "params": {
                    "name": "ui_control",
                    "arguments": {"action": "open_construct", "path": "pBAD24"},
                },
            },
        )
        assert r2.status_code == 200
        mcp_payload = json.loads(r2.json()["result"]["content"][0]["text"])
        assert mcp_payload["output"]["resolved_path"] == "pBAD24_Hcp2_only.fasta"
        ev2_rec = ws.receive_json()
        ev2_cmd = ws.receive_json()
        assert ev2_rec["type"] == "construct_updated"
        assert ev2_rec["record"]["id"] == "ligated_product"
        assert ev2_cmd["type"] == "ui_command"
        assert ev2_cmd["command"]["construct_id"] == "ligated_product"

    ui_st = client.get("/api/ui/state", headers=hdrs).json()
    assert ui_st["active_construct_id"] == "ligated_product"
    assert {c["id"] for c in ui_st["open_constructs"]} == {"pFirst", "ligated_product"}
