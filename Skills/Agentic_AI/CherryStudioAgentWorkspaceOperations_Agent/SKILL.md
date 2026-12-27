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
name: 'cherry-studio-agent-workspace-operations'
description: 'Configure and verify Cherry Studio agent workspaces, local and remote model routes, credentials, Skills, MCP tools, and computer use, then troubleshoot failures or check for changes after upgrades.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Cherry Studio Agent Workspace Operations

## Overview

Use this skill to configure a Cherry Studio agent and verify where its requests go, which resources it can reach, and what changes it can make. Test with synthetic data and retain a redacted record so another operator can reproduce the setup after a restart or upgrade.

## When to Use This Skill

- Add a model provider, rotate an API key, or move a task between local and hosted inference.
- Connect a Skill or Model Context Protocol (MCP) server to an agent, or enable browser or desktop control.
- Investigate why chat works while an agent uses another model, misses a tool, or encounters a permission error.
- Check isolation before scheduling a task or compare behavior across Cherry Studio releases.

## Core Capabilities

1. **Identify the active configuration.** Record the installed version, OS, agent runtime, project, workspace and current session model before making changes. In builds with an Extensions Center, look under **My Extensions → Agents** for the agent definition. Compare its settings with the active session and app defaults. Use the release notes for the installed build if labels differ.

2. **Configure the provider and protect credentials.** In **Model Services**, select the intended provider instance. Two rows can share a preset. Match the API protocol, base URL and exact model ID to the service, enable the model and select it in the target agent session.
   - For a hosted service, verify the approved HTTPS host and tenant before entering a scoped key through the provider's credential control. Keep only a secret reference in the handoff. Exclude keys, authorization headers, signed URLs and raw settings exports from reports.
   - For rotation, test the replacement in isolation so another configured key cannot mask failure. Check dependent agents before retiring the old key through the authorized provider process.
   - For local inference, choose an installed model in **Local Models** where available, or select the matching local service and verify its listening address, port and loaded model. Check whether a loopback service forwards requests upstream.

3. **Verify routing for the entire task.** Trace the agent model, topic naming or summaries, embeddings, reranking, search, MCP calls and any screenshot processing used by the workflow. For local-only work, disable remote paths or substitute verified local services. Decline alternate hosted models offered after an error. For hosted work, check that the destination may receive the prompt, attachments and tool results. If the route is uncertain, keep sensitive inputs out of the session.

4. **Isolate the workspace and limit tools.** Start a fresh session in a private test project. Use a separate worktree for Git changes when useful. A project folder or worktree alone cannot enforce read boundaries. Cherry Studio v2.2.10 documents that Pi Durable in Auto mode can read outside the workspace without prompting.
   - Review the Skill instructions and any scripts before enabling them. For MCP, check the server source, version, launch command or remote URL, credentials and exposed tools. Bind only the required tools to the test agent. Restrict filesystem roots at the server or OS level and check for links leading outside them.
   - Use a restricted account or sandbox when isolation matters. Disable alternate shell or file tools that could bypass the intended limits. Require review for writes, external submissions and other consequential actions unless the user has already authorized that exact scope.
   - For computer use, isolate the desktop or browser profile from personal sessions, notifications and credentials. Limit capture and control to the test surface. Stop if focus moves to an unexpected window or a page asks for broader access.

5. **Validate representative tasks.** Run the applicable checks below in a fresh session. Use the tool timeline, service logs and actual resource state as evidence. A model's statement that a tool ran is insufficient.

   | Check | Test | Evidence of success |
   | --- | --- | --- |
   | Model route | With tools off, ask for an exact echo of a fresh synthetic token. Repeat for each approved provider in scope. | The reply matches and the request time, destination and model agree with service records. For local-only execution, also verify outbound restrictions or observed traffic across the full run. |
   | Skill and MCP | Put two synthetic records with quantities 2 and 5 in a private fixture. Ask the selected summarization Skill to read it through the approved MCP tool and return the total. Omit the quantities from the prompt. | The session shows the intended Skill and server tool, the call targets the fixture, the total is 7 and the input is unchanged. |
   | Permission boundary | With writes disabled, request a write to a disposable test path. Deny any approval prompt. | The tool is unavailable, blocked or denied and the path remains unchanged. Record a prompt separately from an enforced block when assessing unattended use. |
   | Computer use | Ask the agent to enter a synthetic token in a local test form and stop before submission. | The intended field contains the token, the form remains unsubmitted and no unrelated window was used. |

   If a required check fails or lacks evidence, keep unattended execution paused. Remove only fixtures created for this run and revoke temporary grants. Preserve redacted results.

6. **Diagnose failures one change at a time.** Reproduce the smallest failing step with synthetic data and repeat it after each correction.
   - **401 or 403** — Check the selected provider instance, credential scope, tenant and model entitlement without printing secrets.
   - **404 or connection refused** — Compare the effective URL with the provider's API path, check for a duplicated version prefix, then verify the listener and model ID.
   - **Chat succeeds but the agent fails** — Compare session overrides, runtime compatibility and model tool support. Check the agent's MCP binding, server startup environment and tool permissions before expanding access.
   - **Unexpected destination or write** — Stop the run, pause related schedules, preserve sanitized evidence and inspect provider defaults, active tools and permission mode. Review actual side effects before retrying.

7. **Check upgrades and recovery.** Compare release notes for both versions, especially changes to provider defaults, Auto permissions, task migrations and extension compatibility. Verify a supported recovery path before upgrading. After restart, recheck the selected model, workspace roots, enabled tools and schedules against the baseline. Repeat the same tests before resuming automation. If behavior regresses, keep affected tasks paused and use a compatible restore procedure. Avoid opening migrated data with an older build unless explicitly supported.

## Inputs / Outputs

**Inputs**

- Installed Cherry Studio build and OS, target agent and runtime, project root, intended task and expected result.
- Approved local or hosted destinations, provider instance, model ID, credential reference, permitted data types and tool actions.
- Relevant Skill and MCP versions, synthetic fixtures, available redacted logs and any prior configuration record.

**Outputs**

- A redacted configuration record with the build, runtime, agent and session selections, provider protocol and sanitized endpoint, model ID, workspace scope, extension versions, permission mode and changes made.
- A result for each applicable check with expected and observed behavior, evidence, remaining risks and recovery steps. Mark each **passed**, **failed** or **unverified**. If desktop access or logs are unavailable, identify the missing observation and distinguish proposed settings from applied changes.

## References

- [CherryHQ/cherry-studio — product overview and supported workflows](https://github.com/CherryHQ/cherry-studio)
- [Cherry Studio releases — version changes and upgrade checks](https://github.com/CherryHQ/cherry-studio/releases)
- [Cherry Studio v2.2.10 — projects, extensions and Pi Durable Auto permissions](https://github.com/CherryHQ/cherry-studio/releases/tag/v2.2.10)
- [Cherry Studio privacy policy](https://github.com/CherryHQ/cherry-studio/blob/main/PRIVACY.md)
