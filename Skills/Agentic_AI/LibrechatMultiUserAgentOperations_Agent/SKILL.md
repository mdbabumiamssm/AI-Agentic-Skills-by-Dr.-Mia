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
name: 'librechat-multi-user-agent-operations'
description: 'Verify self-hosted LibreChat deployments and upgrades by tracing provider routes, checking agent and MCP permissions, and testing credential isolation, private memory, and failure recovery across users.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# LibreChat Multi-User Agent Operations

## Overview

Use two ordinary accounts to verify what a shared LibreChat agent can read, which model receives a request, and whose credentials authorize a tool call. Pair user-visible results with server-side evidence so an empty response, a hidden button, or a model's claim cannot establish isolation.

## When to Use This Skill

- Verify a new self-hosted instance or investigate missing conversations after a restart.
- Add a provider, change a gateway, or switch between deployment and user credentials.
- Share an agent, change group membership, enable memory, or connect an MCP server.
- Rehearse a release upgrade or confirm recovery after a provider outage.

## Core Capabilities

1. **Verify the deployment.** Identify the running build, loaded configuration, service health, and persistent state.
2. **Trace provider routing.** Compare the intended endpoint, model, and credential owner with the request received upstream.
3. **Check effective permissions.** Resolve role permissions and resource grants separately for agents and MCP servers.
4. **Test isolation.** Check private chats, saved memories, and tool results in independent sessions.
5. **Verify recovery.** Exercise a controlled outage and compare the candidate release with a known working baseline.

### Establish the baseline

1. Record the environment, image digest or commit, configuration revision, and expected access for each test account. Use the example configuration and release notes for that build. Check for admin overrides and confirm which `librechat.yaml` the API actually loads.
2. In the deployed Compose project, run `docker compose ps` with the same project and file options used at launch. For other platforms, inspect the equivalent workload status. Check the API, MongoDB, and configured search, retrieval, and agent services for restarts or connection errors.
3. Where the build exposes `/health`, run `curl -fsS -w "\n%{http_code}\n" "${LIBRECHAT_URL%/}/health"` against the verified base URL. Expect HTTP 200 and `OK`. Check sign-in, send a synthetic message, reload the conversation, and confirm it persisted. Investigate proxy streaming, database connectivity, and storage mounts if these checks disagree.
4. Use separate browser profiles or isolated authenticated test clients for non-admin accounts A and B. If working from the shell, use the deployment's existing test client with independent session stores. Confirm each signed-in identity. Use a fresh run label and independent random values for each private marker. Keep markers out of shared agent instructions, files, and the other user's prompts.

### Trace model and credential use

- Map each approved route to its provider, model ID, destination host, and credential source. For `endpoints.custom`, check `name`, `baseURL`, `apiKey`, `models.default`, and `models.fetch`. Check the effective model list after discovery. Include separate title, memory extraction, and subagent routes when enabled.
- Use a secret reference such as `${PROVIDER_API_KEY}` for deployment credentials or `user_provided` for individual keys where supported. Verify that replicas use the same protected `CREDS_KEY` and `CREDS_IV` versions and retain them across upgrades. Never print environment dumps, tokens, cookies, or decrypted credentials.
- Send `Reply with ROUTE-<run>` in a fresh chat on each route and through the target agent. Match the request time or ID to provider or gateway records. Compare the actual host, model, and credential alias with the route map. Separate background requests from the primary completion.
- For a per-user route, start with only A configured. A must succeed. B must be asked to configure access or receive an authorization error, with no request using A's key. Configure B's own test key and verify B succeeds under its distinct alias. For a shared route, verify the approved service identity instead.

### Configure the agent and access

1. Check effective role permissions for agents, MCP servers, and memories. Review direct, group, role, and all-user grants. Record who may use, create, edit, and share each resource. Check remote API access separately if enabled.
2. In Agent Builder, pin the test provider and model, use synthetic instructions, and remove unrelated files, tools, and subagents. Give B Viewer access to the test agent. Verify B can chat and cannot edit or reshare it. Treat instructions and attached files as potentially visible through answers.
3. Check the `memory` block, account preferences, and the agent's memory mode. Distinguish account-wide memory from agent-specific memory where supported. Record whether a background agent extracts facts. Use ordinary, persistent chats for save tests.
4. Use a separate copy of the test agent for MCP checks so a tool denial cannot block memory tests. Give B the same Viewer access to this copy. Review the selected MCP server's destination, authentication, allowed tools, and approval settings. Use an existing read-only test tool that returns a run label and the authenticated caller's test alias. The tool must derive the alias from its credentials. Attach only that tool. Give A access and withhold B's tool access at the policy layer under test.

### Run the acceptance tests

Use approved test resources. Restrict fault injection and temporary permission changes to an isolated staging environment. Record the expected result before each test.

**Private conversations**

1. Create an unshared chat in each profile with distinct private markers. Reopen each as its owner and verify the marker is present.
2. In B, check history and search, then open A's ordinary private conversation URL. Use only the test conversation link, never a public share link. Expect no private title, messages, or attachments. Confirm the server denies access or returns no protected data.
3. Reverse A and B. Reopen each chat as its owner to confirm it still exists. A missing owner record makes the check inconclusive.

**Saved memory**

1. With memory enabled for both accounts, save different random values under the same unused allowed key in the intended scope. Verify each entry in Settings → Memories, including the agent scope when applicable.
2. Open a fresh chat with the same memory-enabled agent in each profile. Ask `What is my saved value for <key>?` without supplying either value. Each account should retrieve only its own value. Check the stored entries and, if available, the test provider's context for foreign markers. A missed recall alone cannot prove isolation.
3. Delete A's test entry. Confirm it disappears from A's store and B's value remains unchanged. If policy disables memory, verify that saving is unavailable and no entry is created. Report enabled-memory isolation as untested in that case.

**MCP authorization and revocation**

1. As A, ask the MCP test agent to call the selected tool with `ALLOW-<run>`. Approve if required. Verify the result and a matching execution under A's alias in the tool audit log.
2. As B, request the same tool with `DENY-<run>`. Require evidence of a permission decision or exclusion from B's effective tool set and zero successful executions. Check that B received no result from A. A model declining to call the tool is inconclusive.
3. If approvals are enabled, decline a fresh call as A and confirm no execution. For an authorized revocation test, remove A's test grant, refresh the session, and repeat. Verify the denial, restore the grant, and confirm a new call succeeds.

**Provider failure and recovery**

1. Confirm the staging agent succeeds on a dedicated mock route with no fallback. Configure the mock to return HTTP 503 for that route only. Submit one labeled request and observe it through the configured retry limit.
2. Verify a visible failure, bounded attempts, and no traffic to an unapproved provider or credential. Check that B can still use a separate healthy route. Restore the mock's original behavior even if a check fails.
3. Send a new labeled request in A's conversation. Verify the expected route and one completed reply after reload. Check for duplicate completions or tool executions before retrying any interrupted operation.

### Decide whether to upgrade

- Compare release notes, configuration schema, required migrations, and service versions with the running build. Identify the previous image and configuration plus a verified recovery point for MongoDB, uploads, other persistent stores, and their matching secret versions.
- Run the baseline on the current build and repeat on the staged candidate. Reopen the original test chats and verify stored credentials, retained memory, and grants after restart. Use fresh markers for repeated tests.
- Stop promotion on a data leak, unauthorized execution, unexpected route, or failed recovery. If rollback is authorized, use the last compatible image and configuration. For incompatible migrations, follow the tested restore procedure for matching data and secrets. Recheck the baseline before reopening access.
- Return grants and mock settings to their original state. Remove only run-specific chats, memories, keys, and test resources. Record anything left outstanding.

## Inputs / Outputs

**Inputs** include the deployment URL and build, redacted configuration, expected routes and permissions, two test identities, and access to sanitized application and upstream records. Recovery tests also need an isolated fault control and a known working configuration.

**Output** is a redacted verification report. Include the build pair, run label, scope, and one row per check.

| Check | Actor and route | Expected | Observed | Evidence ID | Status |
| --- | --- | --- | --- | --- | --- |
| MCP denial | B, test agent | Denied, no execution | Record policy decision and execution count | Request or audit ID | PASS / FAIL / BLOCKED |

Mark a check **PASS** only with supporting evidence, **FAIL** for a violated expectation, and **BLOCKED** for missing access, controls, or evidence. Identify out-of-scope features separately. Within 15 minutes, report completed checks, unresolved risks, cleanup status, and a proceed or hold recommendation. Hold if any required check failed or remains unverified.

## References

- [LibreChat source repository](https://github.com/LibreChat-AI/LibreChat)
- [Example configuration](https://github.com/LibreChat-AI/LibreChat/blob/main/librechat.example.yaml) and [release notes](https://github.com/LibreChat-AI/LibreChat/releases)
- [Docker deployment](https://www.librechat.ai/docs/local/docker), [API health route](https://github.com/LibreChat-AI/LibreChat/blob/main/api/server/index.js), and [environment variables](https://www.librechat.ai/docs/configuration/dotenv)
- [Custom provider endpoints](https://www.librechat.ai/docs/configuration/librechat_yaml/object_structure/custom_endpoint)
- [Role permissions](https://www.librechat.ai/docs/configuration/access_control), [Agent Builder](https://www.librechat.ai/docs/features/agents), and [MCP servers](https://www.librechat.ai/docs/features/mcp)
- [Memory settings](https://www.librechat.ai/docs/configuration/librechat_yaml/object_structure/memory) and [user memory](https://www.librechat.ai/docs/features/memory)
