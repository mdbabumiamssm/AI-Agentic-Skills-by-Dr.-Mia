<!--
# COPYRIGHT NOTICE
# This file is part of the "Universal AI Agentic Skills" project.
# Copyright (c) 2026 MD BABU MIA, PhD <md.babu.mia@mssm.edu>
# All Rights Reserved.
#
# This code is proprietary and confidential.
# Unauthorized copying of this file, via any medium is strictly prohibited.
#
# Provenance: Authenticated by MD BABU MIA
-->



<!-- AUTHOR_SIGNATURE: 9a7f3c2e-MD-BABU-MIA-2026-MSSM-SECURE -->

---
name: 'amphionlive-full-duplex-voice-agents'
description: 'Set up and validate AmphionLive voice agents that combine continuous spoken interaction with asynchronous backend tasks, interruptions, and typed corrections.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# AmphionLive Full-Duplex Voice Agents

## Overview

Use this skill to configure and validate AmphionLive, whose always-on spoken frontend coordinates with an asynchronous backend agent while users speak, interrupt, or supply text. The supplied finding describes Thinker-Talker models, EmiliaDuplex training data, and a released harness; this workflow focuses on connecting that harness and checking observable interaction behavior. Its reported 80 ms decision cadence is a model framing interval, not an end-to-end response latency guarantee.

## When to Use This Skill

- Add AmphionLive voice interaction to Codex CLI, Claude Code, Pi, or DeepSeek Harness.
- Connect a browser voice client or an existing AmphionLive model server.
- Diagnose missed interruptions, delayed spoken progress, or corrections lost during backend work.
- Verify that pasted code and exact identifiers survive spoken delegation.
- Measure conversational latency and backend coordination in a reproducible smoke test.

## Core Capabilities

1. **Verify the released interface.** Read the repository README and the selected host guide at the checkout revision. Record the commit, host version, model identity, voice provider, and configuration source before changing the setup; evolving repository documentation can differ from paper v1.
2. **Connect frontend and backend.** Configure the voice endpoint separately from the coding agent's model and account. Check that the backend answers a typed request before testing voice delegation, and keep speech responsive while backend work runs.
3. **Handle interruptions and corrections.** Test interruption of audible speech separately from cancellation of backend work. Preserve exact typed text and check that a mid-task correction changes the active request without presenting an obsolete result as current.
4. **Inspect concurrent task progress.** Observe delegation, progress, completion, cancellation, and failure using the selected host's documented diagnostics. Treat a spoken acknowledgment as receipt of a request, not proof of tool completion.
5. **Evaluate observed latency.** Measure audible response and interruption delays alongside backend completion time. Keep these local observations separate from published benchmark claims and avoid extrapolating model rankings from a short run.

### Supported interfaces

The [release README](https://github.com/AmphionTeam/AmphionLive/blob/main/README.md) documents the following interfaces. Recheck the installed revision before executing them.

| Surface | Documented entry point | Validation focus |
| --- | --- | --- |
| Codex CLI | Install host `codex`; run `amphionlive-codex doctor --test`; use `$live` inside Codex | Required hooks, voice session, backend delegation |
| Claude Code | Install host `claude`; use `/live` inside Claude Code | Plugin loading and speech/task coordination |
| Pi | Install host `pi`; restart Pi; use `/live` or Ctrl+Shift+L | Session activation and delegation |
| DeepSeek Harness | Install host `dsh`; reopen the app; use its microphone, pet, or `/live` | Plugin activation and in-session voice |
| Browser | Run `amphionlive` and start a conversation on the page | Microphone access and voice connectivity |

The README distinguishes `amphionlive-1` for delegation from `amphionlive-1-qa` for voice-only Q&A. It also documents this voice configuration shape:

```json
{"frontend":{"provider":"amphionlive-1","websocketUrl":"ws://127.0.0.1:8765"}}
```

The loopback URL is an example for a locally reachable server. Use the actual documented endpoint or tunnel, and discover the configuration file location from the host guide rather than inventing one. Explicitly select AmphionLive: the documented plugin default can use a different voice provider.

### Workflow and completion criteria

1. **Establish readiness, minutes 0–3.** Determine host, platform, checkout revision, server availability, microphone access, and backend readiness. The README lists Linux x64 or macOS arm64, Windows terminal agents through WSL 2 with WSLg, and Node.js 22.19+ or 24+; manual builds additionally require pnpm 9+ and Rust. Verify current requirements and model memory needs from the selected serving guide. Use an existing server when available; model downloads, training, and full provisioning are outside this 15-minute smoke-test budget.

2. **Configure the chosen path, minutes 3–6.** For an authorized installation, reuse or clone the official checkout and read its installation guide. Preview the installer for the selected host, then apply the setup if it fits the requested scope. For example, from the checkout, the documented options support:

   ```bash
   ./scripts/install.sh --host codex --voice amphionlive-1 --dry-run
   ./scripts/install.sh --host codex --voice amphionlive-1
   amphionlive-codex doctor --test
   ```

   Substitute only a documented host value when using another host. Follow that host's activation and hook instructions. Reuse its configured backend account; do not put credentials in reports. For browser-only Q&A, omit backend setup. Read the GPU or Mac serving guide before starting a model server; do not infer GPU requirements from parameter count alone.

3. **Exercise a short call, minutes 6–11.** Use a harmless task, such as summarizing supplied text. Test each scenario below and record pass, fail, or not tested with supporting observations:

   - Ask a direct spoken question and verify an audible, relevant response.
   - Request a backend summary and continue speaking while it runs; verify listening remains available and any progress report matches observed task state.
   - Interrupt an audible response with a substantive correction; check that playback stops and the next response incorporates the correction.
   - Paste an exact token such as `invoice_total_v2` and ask the backend to retain it; compare the resulting text byte-for-byte.
   - Correct the task while it is running; verify the final answer follows the updated request and does not silently reuse a stale result.
   - Request cancellation of a harmless running task; verify backend state separately from the stopping of audio. Mark cancellation unverified if the host exposes no evidence.

4. **Measure and report, minutes 11–15.** Use a common monotonic clock or synchronized audio/event trace when available. Record user speech end to first audible response, interruption onset to playback stop, delegation start to first progress event, and delegation start to backend completion. Report milliseconds, sample count, model/server configuration, network conditions, and measurement method. If only manual observation is available, label timings approximate; if there is no trace, mark timings unavailable rather than fabricating them.

Successful completion requires a working voice session, evidence for the requested scenarios, and a concise results record. Delegation workflows additionally require a verified backend result and handling of a correction during work. If dependencies prevent execution within the time budget, return a blocked readiness report with the failing prerequisite and next step; do not label it a successful live test. Do not retry side-effecting tasks merely because their audio acknowledgment was lost.

## Inputs / Outputs

**Inputs**

- Requested host and task scope: setup, connection, diagnosis, or validation.
- Existing checkout or release revision; chosen model and reachable serving endpoint.
- Platform/runtime information, audio devices, and configured backend account when delegation is required.
- Harmless test task, exact text sample, intended correction, and optional user-defined latency targets.

**Outputs**

- Verified interface record: revision, host, provider, endpoint with secrets omitted, model, and setup actions.
- Scenario results with observations, final task state, and exact-text preservation result.
- Timing observations with units, sample counts, measurement limitations, and comparison only to explicitly supplied targets.
- Final status of passed, failed, or blocked, including unresolved prerequisites and a concrete next step.

## References

- [AmphionLive: An Open-Source Full-Duplex Voice Interaction Agent, arXiv v1](http://arxiv.org/abs/2612.13684v1) — supplied finding; architecture, data, and reported evaluation scope.
- [AmphionLive repository and release README](https://github.com/AmphionTeam/AmphionLive) — supported hosts, installer, voice configuration, and model options.
- [Source installation guide](https://github.com/AmphionTeam/AmphionLive/blob/main/docs/get-started/from-source.md) — consult for the selected checkout before installation.
- [Codex CLI host guide](https://github.com/AmphionTeam/AmphionLive/blob/main/docs/get-started/hosts/codex-cli.md) — host-specific setup and diagnostics.
- [GPU serving guide](https://github.com/AmphionTeam/AmphionLive/blob/main/model_serving/README.md) and [Mac serving guide](https://github.com/AmphionTeam/AmphionLive/blob/main/mac/README.md) — deployment prerequisites and supported serving paths.
- [Project demo page](https://amphionlive.github.io) — demonstration entry point supplied with the finding; availability is independent of local setup.
