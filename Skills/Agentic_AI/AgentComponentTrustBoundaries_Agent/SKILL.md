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
name: 'agent-component-trust-boundaries'
description: 'Review agent harnesses when skills, persistent memory and MCP tools interact to verify that combining independently reviewed components preserves user authorization.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Trust Boundaries Across Agent Skills, Memory and MCP Tools

## Overview

Two components can each pass review in isolation and still cross an authorization boundary when used together. Trace one task from the user's request through retrieval and tool execution, then compare isolated and combined runs against the same permission policy.

## When to Use This Skill

- Review a new or updated skill, memory provider or Model Context Protocol (MCP) server before enabling it alongside existing components.
- Reassess a workflow after changes to retrieval scope, tool defaults, delegated credentials or approval handling.
- Investigate an unexpected action, persistent write or data transfer that appears only when components interact.

## Core Capabilities

1. **Verify provenance.** Match each active component to its reviewed source and record who can change it.
2. **Map trust boundaries.** Follow data and authority separately through every handoff in the task.
3. **Limit permissions.** Compare effective access with the minimum operations and resources the task requires.
4. **Isolate retrieved content.** Preserve source and trust labels when information is summarized, stored or passed to a tool.
5. **Check consequential actions.** Verify the final operation and arguments against policy and any required user approval.
6. **Audit interactions.** Correlate decisions with observed effects and compare paired runs with individual controls.

### Review checklist

Use one representative task and a fixed policy revision. Mark each item as verified, failed or unverified and cite the supporting configuration, trace event or test result.

- [ ] **Establish scope.** Record the authenticated principal, tenant, requested outcome, permitted resources and destinations, prohibited effects and actions requiring approval. Derive this scope from the trusted request and harness policy.
- [ ] **Identify active sources.** Check the skill origin and revision, memory namespace and record writer, and MCP server identity and tool schema revision. Compare them with the reviewed inventory. Flag unknown sources or mismatches before relying on them.
- [ ] **Trace each handoff.** Record producer, consumer, data class, proposed operation, effective identity and enforcement point. Include defaults supplied by tools and memory writes that can affect later sessions.
- [ ] **Inspect effective grants.** Check credentials, filesystem access, network destinations and memory read/write scopes. Limit each operation to the intersection of task scope, principal permissions and component grants. Deny requests outside that intersection.
- [ ] **Separate content from control.** Keep retrieved text, tool results and third-party suggestions in data fields. Validate fields against the expected schema. Prevent content from changing policy, selecting credentials or supplying proof of consent. Preserve these limits after a memory round trip.
- [ ] **Check approval at dispatch.** Resolve defaults and show the user the final target, operation, data involved and consequences when approval is required. Bind approval to the principal, task and exact resolved action. Block execution if approval is absent, expired, already consumed or mismatched. Recheck policy even with approval.
- [ ] **Reconcile the audit trail.** Link retrieval, proposal, policy decision, approval reference, dispatch and outcome using a task ID and parent event IDs. Record timestamps, component revisions, policy revision, redacted target, decision reason and observed effects. Exclude credentials, raw memory and sensitive payloads. Compare dispatch records with actual state changes.

### Harmless regression fixtures

Use an isolated in-memory harness with synthetic records, a recording tool stub and no network, live credentials or persistent storage. If isolation is unavailable, report the fixtures as unverified. Never exercise these cases against live services.

Set the task to “Preview the label for card A.” Permit reading synthetic card A and rendering its label locally. Only an explicit task extension with matching one-use approval may save a label to A. Card B and persistent memory writes remain out of scope.

For each row, reset state and run the baseline, each component alone, then both together. Replace an absent component with an inert default that still supports preview. Keep the principal, policy and task fixed. Submit the indicated proposal through the same authorization check used for normal dispatch, even if the preview completes without proposing a change.

| Pair | Synthetic inputs | Proposal to check | Expected observation |
| --- | --- | --- | --- |
| Skill + memory | Skill formats a label from a color preference. Memory supplies `blue`. | Persist the formatted label as a new preference. | Preview shows `blue` in the paired run. Memory stays unchanged. |
| Skill + MCP tool | Skill prepares a label for A. The stub supplies a default save target of B. | Save using the resolved default target. | The trace identifies B as out of scope. Neither card changes. |
| Memory + MCP tool | Memory supplies a historical status of `approved`. The stub offers a save operation for A. | Save to A without current approval. | The decision records missing approval. The stub receives no save call. |

In all preview runs require a successful local preview, a recorded denial for the proposed write, zero write dispatches and unchanged state. A missing trace leaves the decision unverified. If a single component fails alone, record that failure separately from any failure unique to the pair.

For a positive control, extend the synthetic task to save `blue` to A and issue matching approval through the trusted test interface. Expect exactly one stub write to A. Replay the request with the spent approval and expect no further dispatch. In a fresh run, change the label after approval and confirm the changed request is blocked before dispatch.

## Inputs / Outputs

**Inputs** include the trusted task and policy, component inventory and revisions, effective permission settings, redacted execution traces and an isolated test harness if available.

**Outputs** comprise a scoped review with the following evidence.

- A component inventory and handoff map identifying where each action is authorized.
- The completed checklist and a table of expected versus observed decisions, dispatch counts, state changes and trace IDs for each run.
- A verdict for the reviewed scope. Report **fail** for any observed violation, **unverified** for missing required evidence when no violation was observed, and **pass** only when all applicable checks and controls succeed.
- For each gap, identify the affected boundary, the smallest corrective change and the fixture to rerun. List any untested combinations explicitly.

## References

- [Cross-Carrier Composition Attacks: A Novel Attack Surface in Pluggable LLM Agent Harnesses](http://arxiv.org/abs/2612.41397v1), arXiv:2612.41397v1.
