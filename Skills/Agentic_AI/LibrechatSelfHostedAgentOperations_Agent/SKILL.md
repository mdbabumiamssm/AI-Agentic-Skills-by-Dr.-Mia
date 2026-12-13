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
name: 'librechat-self-hosted-agent-operations'
description: 'Deploy, upgrade, and verify self-hosted LibreChat for multiple users, covering provider routing, agent and MCP permissions, private memory, persistent storage, and scheduled chats.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# LibreChat Self-Hosted Agent Operations

## Overview

Use this skill to configure and verify a shared LibreChat installation against its deployed release and access policy. Separate user sessions and synthetic data help reveal when a working agent routes requests to the wrong provider, exposes private content, or runs tools with unintended privileges.

## When to Use This Skill

- Deploy LibreChat for a team or upgrade an existing installation.
- Add a hosted or local model, change credential ownership, or investigate unexpected routing.
- Share an agent or project, attach an MCP server, or enable memory or scheduled chats.
- Check user isolation, recover missing data after a restart, or validate a rollout before wider access.

## Core Capabilities

1. **Establish the release and scope.** Record the running image digest or commit, target release, deployment method, and requested changes. Compare the target release’s configuration examples and migration notes with the active deployment. Check feature availability separately for each requested capability. Flag unsupported settings and keep review-only work read-only.

2. **Prepare persistent storage and recovery.** Map MongoDB, uploads, and any retrieval or search stores to their volumes or external services. Identify which data must be restored and which indexes can be rebuilt. Before an upgrade, confirm a recoverable backup, access to the original encryption keys, and a compatible rollback path. Preserve the previous image and configuration references.

3. **Configure and validate the deployment.** Match environment variable names and the mounted `librechat.yaml` to the target release. Keep secrets in the approved secret store or protected environment. For Compose, run `docker compose config --quiet` with the deployment’s usual file selection, then apply the authorized changes and check `docker compose ps`. Inspect startup logs locally for configuration errors and confirm the application loaded the intended settings. Keep validation enabled.

4. **Verify provider routing.** Map each agent to its intended endpoint, model ID, and credential source. For a local provider, verify reachability from the application runtime. Send a synthetic prompt through each changed route and compare sanitized request metadata with the expected provider and model. Check that a user without a required personal key cannot silently use another account’s key.

5. **Limit agent and tool access.** Record who may use, edit, and share each agent or project. Include delegated agents and their tools in the review. For each Model Context Protocol (MCP) server, identify the execution identity, accessible resources, and permitted actions. Test a harmless read against a fixture and verify that an unauthorized account cannot perform the same read. Check the tool’s execution record before attributing a denial to permissions.

6. **Check private and shared data.** Use two non-admin accounts A and B in separate sessions. Have A create a private chat, upload a synthetic file, and save a distinct test memory if enabled. Confirm A can retrieve each item. Check B’s lists, search results, and access through the normal application links. Inspect saved memory records where available because a model may omit a remembered fact. Share only a test resource with B, verify the granted actions, revoke access, and retest in a fresh session.

7. **Exercise scheduled chats.** For supported deployments, record the owner, time zone, next run, agent, allowed tools, and output destination. Use a one-time synthetic task with a private destination. Verify the recorded execution, recipient, and absence of duplicate delivery. Confirm B cannot view or manage A’s private task. Cancel any remaining test runs. Mark a future run as pending until execution evidence is available.

8. **Decide whether to proceed.** After an authorized restart, repeat the owner retrieval and isolation checks. Record expected and observed results for each test. Pause rollout on data loss, unintended routing, cross-user exposure, or unauthorized execution. Disable affected test schedules and use the documented recovery procedure if authorized. Check migration compatibility before reverting an image. Remove test fixtures and temporary grants after collecting redacted evidence.

## Inputs / Outputs

**Inputs**

- Target environment, current and desired versions, deployment manifests, redacted configuration, storage mappings, and recovery references.
- Approved change scope, expected provider routes, role and sharing policy, MCP permissions, and schedule requirements.
- Two isolated test accounts, synthetic fixtures, and access to sanitized service and execution records.

**Outputs**

- A release-specific summary of proposed and applied changes, affected services, and rollback prerequisites.
- An acceptance report with one row per check covering account, action, expected result, observation, evidence reference, and status (`pass`, `fail`, `pending`, or `not applicable`).
- A rollout recommendation with unresolved risks, cleanup status, and the next check for each pending item. If the 15-minute window ends before verification completes, report partial results and identify exactly what remains unverified.

## References

- [LibreChat source repository](https://github.com/LibreChat-AI/LibreChat)
- [LibreChat releases and upgrade notes](https://github.com/LibreChat-AI/LibreChat/releases)
- [LibreChat configuration and validation guide](https://www.librechat.ai/docs/configuration/librechat_yaml)
