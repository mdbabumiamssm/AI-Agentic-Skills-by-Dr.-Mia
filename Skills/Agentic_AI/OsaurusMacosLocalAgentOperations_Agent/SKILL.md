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
name: 'osaurus-macos-local-agent-operations'
description: 'Configure and verify Osaurus agents on macOS with compatible local models, explicit cloud routing, scoped persistent memory, limited tool permissions, and resource limits for autonomous tasks.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Osaurus macOS Local Agent Operations

## Overview

Use this skill to configure an Osaurus agent on an Apple Silicon Mac and test its behavior before unattended execution. Verify inference, memory, and tool access separately because a local model can still invoke remote services or retain sensitive inputs.

## When to Use This Skill

- Determine whether a Mac can run a requested MLX model or Apple Foundation Models.
- Set up local inference, diagnose loading failures, or restrict an agent to approved providers.
- Review what an agent remembers and which files, apps, or MCP services it can access.
- Validate a workflow before enabling a schedule or folder trigger.

## Core Capabilities

1. **Check compatibility and available resources.** On the target Mac, run `sw_vers -productVersion`, `sysctl -n hw.optional.arm64`, and `sysctl -n hw.memsize`. Confirm Apple Silicon and macOS 15.5 or later against the installed release. The sandbox VM and Apple Foundation Models require macOS 26 or later. For `foundation`, also confirm Apple Intelligence is enabled and the model is available. Check free space with `df -h` on the model volume and current memory pressure in Activity Monitor. Allow room for the OS, other apps, model weights, and context cache.

2. **Configure and test local inference.** Check `osaurus help`, `osaurus status`, and `osaurus list`. If the CLI is missing, inspect the app's Server settings for the Command Line Tool installer. For MLX, check the configured model directory (`~/MLXModels` by default, overridable with `OSU_MODELS_DIR`). Choose a supported quantization that fits the budget and verify tool support if required. Obtain missing weights only within the download policy. If a server is needed and stopped, use `osaurus serve --no-expose` and verify the listener stays on loopback. Run `osaurus run <model>` with the selected identifier and ask it to return a unique synthetic token. Verify the response and loaded model. If memory pressure exceeds the limit, stop the run and try a shorter context or smaller approved model.

3. **Constrain routing before supplying real data.** Inspect the agent's model, runtime, delegated agents, memory processing, and remote tools. For local-only work, select explicit on-device models and exclude cloud fallbacks, external sync, and network tools. Test with outbound access blocked for the test environment when strict isolation is required. If isolation cannot be established, report it as unverified and withhold private inputs. For approved cloud use, check the destination, permitted data classes, recalled context, tool results, and spend limit before sending anything. Keep credentials out of prompts and reports.

4. **Verify memory scope and retention.** Check existing memory and shared knowledge access before switching providers. Use a separate test agent for persistence checks. When retention is allowed, save a harmless unique fact, start a fresh conversation with the same agent, and check recall. Inspect the stored entry, remove only the test fact, and verify removal in the memory view and a new conversation. Failed recall alone cannot establish deletion. For ephemeral work, verify that memory writes and any disallowed history retention are disabled before processing inputs.

5. **Limit tool permissions.** Set the working folder to the approved path and enable only the required tools. Check macOS app permissions and each MCP provider separately. Inspect imported skills for additional tool or network requirements. Require confirmation for actions outside the unattended scope. Test an allowed read and a denied operation using harmless fixtures. Verify the denial in the execution record and confirm the fixture remained unchanged.

6. **Prove the task works unattended.** Keep recurring triggers off during testing. Run the intended agent once with the same permissions and limits as the automation. For example, have it count rows in an approved synthetic file and compare its result with an independent count. Inspect the run record for model selection, tool calls, approval prompts, elapsed time, resource use, and side effects. Stop on a budget breach, unexpected destination, or unauthorized action. Check for partial changes before retrying. Enable an authorized trigger only after the expected result and constraints are verified. On failure, restore changed settings and stop only services started for the test.

## Inputs / Outputs

**Inputs**

- Target Mac, Osaurus release, agent or workflow, model preference, and available local weights.
- Task, expected result, trigger, permitted paths and actions, cloud destinations, data handling rules, and retention policy.
- Time, memory, storage, download, retry, and cost limits. Resolve missing limits that affect safety or authorization before unattended execution.

**Outputs**

- A compatibility decision with the selected model, runtime, routing, memory scope, and effective permissions.
- A redacted run report comparing expected and observed results, measured usage against limits, and any changes or cleanup. Mark each check as passed, failed, or unverified.
- The final trigger state and any blocker. If the target Mac is unavailable or setup exceeds the time budget, identify the outstanding checks and leave unattended execution disabled for the new task.

## References

- [Osaurus repository and operating instructions](https://github.com/osaurus-ai/osaurus)
- [Osaurus releases and installation packages](https://github.com/osaurus-ai/osaurus/releases)
