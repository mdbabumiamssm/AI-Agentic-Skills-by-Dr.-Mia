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
name: 'cross-agent-skill-configuration-sync'
description: 'Synchronize shared skills, agents, rules, and hooks across coding assistants from one canonical source, preview changes, flag drift and unsupported fields, and verify repeat runs produce no changes.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Cross-Agent Skill and Configuration Synchronization

## Overview

Maintain shared definitions in one versioned source and generate the configuration each coding assistant can use. Compare generated output with local settings before writing so that client limitations and independent edits remain visible.

## When to Use This Skill

- Consolidate separate copies of the same skill, agent, rule, or hook.
- Add a coding assistant or update mappings after a client upgrade.
- Preview how a shared change affects project or user settings.
- Investigate unexpected configuration differences or repeated changes after a sync.

## Core Capabilities

1. **Identify the canonical source.** Inspect repository conventions and the requested scope. Inventory definitions by kind and stable identifier, then record each destination and the files or keys managed by the sync. If copies disagree and no source has precedence, report the differences before choosing a version.

2. **Map fields per client.** Check each target version against its schema or documentation. Record the source field, destination path and key, conversion, and support status for every client. Use the following checks to decide whether a conversion preserves behavior.

   | Definition | Fields to check | Example of a blocking mismatch |
   | --- | --- | --- |
   | Skill | Name, description, instructions, resource paths | A relative reference breaks at the destination |
   | Agent | Role, instructions, permitted tools | An omitted tool restriction expands access |
   | Rule | Path patterns, scope, precedence | A directory rule becomes project-wide |
   | Hook | Event, matcher, command, working directory | The target runs the command on additional events |

   Mark each field as direct, converted, unsupported, or unverified. Report any omitted metadata. Block affected definitions when a required behavior cannot be verified or preserved. Never execute hook commands during inspection or validation.

3. **Preview changes and detect drift.** Render in memory with stable formatting and preserve meaningful rule and hook order. Compare the last successful output, current managed content, and proposed output. A local change that differs from the proposal indicates drift. If both sides changed differently, flag a conflict. Treat differing existing content without a baseline as unverified ownership. Show a redacted diff grouped by client and path, including proposed removals. Stop here for preview requests.

4. **Apply authorized changes.** Recheck each destination against the preview before writing. Skip conflicts, unexpected edits, and destinations outside the selected scope. Preserve unmanaged keys and local overrides. Remove obsolete entries only when removal is authorized and the entries still match the managed baseline. Leave identical files untouched.

5. **Verify repeatability with regression fixtures.** In an isolated test workspace, compare a representative source against expected output for each client. Include a restricted agent, a scoped rule, an unsupported hook event, and a locally edited managed entry. Verify that restrictions survive, blocked entries remain untouched, and local edits are reported. Run the same sync again with unchanged inputs and require an empty change plan and zero writes.

6. **Check the result.** Parse the resulting configurations and compare managed fields with the intended mappings. Repeat the preview against actual destinations and report any residual differences. Update the managed baseline only for verified changes. Distinguish passed, failed, and skipped checks so a blocked client cannot appear fully synchronized.

7. **Sync across machines.** Remap shared path roots to each host's local directories, then apply host-specific overrides locally. Treat credentials, private session history, and machine-specific state as separate data classes. Exclude all three from routine sync, previews, and recovery copies. Preview a redacted diff per host using its own baseline. Skip conflicting edits and unresolved paths. Before writing, save the previous managed values locally for restoration.

   **Two-host check.** In isolated fixtures, map `$PROJECT` to `/work/app` on host A and `/srv/app` on host B. Sync the same skill update to both. Verify that resource paths resolve, the skill definitions match after normalizing the roots, and each host retains its original editor setting. Restore the saved values on both hosts and verify that the managed fields match their pre-sync values and both editor settings remain unchanged.

8. **Audit with Toolport (optional).** Before and after sync, use Toolport to take a read-only inventory of each client's configuration. Compare both inventories with the expected settings for that host to detect drift. Check that each client can access its intended skills and verify its local MCP gateway assignments. Report plaintext credential findings by location only, with all values redacted. Review proposed changes before applying them and preserve host-specific overrides during reconciliation.

## Inputs / Outputs

**Inputs**

- Canonical definitions and referenced resources, selected clients and versions, destination roots, and project or user scope.
- Existing configuration, any previous managed baseline, client schemas or documentation, and regression fixtures when available.
- Requested mode, permitted changes, and any explicit client overrides. Default to preview when write intent is unclear.

**Outputs**

- A per-client mapping table and redacted change preview with unsupported fields, drift, conflicts, and affected paths.
- In apply mode, verified configuration changes and a record of skipped or unresolved entries.
- A verification report covering parsing, fixture results, remaining differences, and second-run write counts.

## References

- [Chemaclass/agnostic-ai](https://github.com/Chemaclass/agnostic-ai) provides the shared-source model for distributing agents, skills, rules, and hooks across AI tools.
- [funkadelic/claude-nomad](https://github.com/funkadelic/claude-nomad) describes path remapping and per-host overrides for Claude Code.
- [btsouth/toolport](https://github.com/btsouth/toolport) covers agent configuration checks, plaintext secrets, drift, skills, and a local MCP gateway.
