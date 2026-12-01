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
name: 'aws-agent-toolkit'
description: 'Select and configure official AWS Agent Toolkit MCP servers, skills, and plugins for supported agents, validate scoped AWS access, and troubleshoot deployment workflows.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# AWS Agent Toolkit

## Overview

Use the official AWS-supported Agent Toolkit to connect coding agents to AWS tools and task-specific guidance. This skill covers component selection, scoped credentials, agent configuration, access validation, and deployment troubleshooting so setup produces observable evidence of working access.

## When to Use This Skill

- Set up AWS tooling for a supported coding agent or repair an existing integration.
- Choose between a bundled plugin, local skills, and a direct MCP server connection.
- Configure an AWS profile or role for a particular account, Region, and task.
- Diagnose missing tools, authentication failures, denied API calls, or deployment errors.
- Validate an integration before using it for an authorized AWS workflow.

## Core Capabilities

1. **Select the smallest relevant component set.** Read the upstream README and selected component instructions at execution time; record the version or commit consulted. Start with `aws-core` for general AWS development, `aws-agents` for Bedrock and AgentCore, or `aws-data-analytics` for analytics workflows. Consult the current catalog for other needs. Plugins bundle server configuration and skills; independently installed skills provide local guidance and do not establish runtime AWS access.

2. **Establish the execution context and credential scope.** Identify the agent and version, operating environment, configuration scope, AWS account, target Region, and required operations. Prefer temporary credentials through an existing SSO session or assumed role. Limit permissions to required actions and resources, using resource restrictions where supported; inspect the current AWS documentation for any MCP-specific permissions. Keep secrets out of prompts, committed configuration, and logs. Do not grant administrator access to resolve a denied request.

   For an existing named profile, a basic identity check is:

   ```bash
   aws sts get-caller-identity --profile <profile-name> --region <target-region>
   ```

   Replace placeholders before execution. Match the returned account and principal to the intended environment. This check proves CLI identity only; verify which credentials the agent's server or proxy actually inherits. Documentation search and local skill discovery do not require AWS credentials, whereas AWS API calls and script execution do.

3. **Connect the selected agent through its documented integration.** Check current prerequisites and installation instructions instead of assuming every client accepts the same configuration. The upstream README covers Claude Code, Codex, Cursor, Devin, Kiro, and fx. Use a supported plugin route where available; otherwise configure the managed AWS MCP Server and install local skills separately. Preserve unrelated settings and respect the requested project or user scope.

   For direct MCP connections, verify the documented proxy package, transport, endpoint, and credential handling. Kiro uses an `mcpServers` configuration object; fx uses `mcp` with a command array. Do not copy one client's configuration into another unchanged. Distinguish the MCP endpoint Region from the target workload Region supplied through documented metadata. Reload the agent or server after configuration changes.

4. **Validate discovery and execution separately.** Inspect the client's MCP connection status and discovered tool schemas. Confirm that installed skills are discoverable through the client's local skill mechanism; MCP tool discovery alone does not validate skills. Run a harmless documentation query, then one task-relevant, read-only AWS operation against the intended account and Region. Use actual discovered tool names and argument schemas rather than guessed names. If only shell and fetch tools are available, use a documented client command for validation or report that live agent validation remains untested.

   Report success only when the selected component loads and its relevant smoke test returns a valid result. A documentation-only setup can pass without credentials; a setup intended for AWS operations also needs a successful authenticated read. Record sanitized evidence, component versions, configuration location, and any untested capability. The 15-minute outcome is a workflow target, not a deployment-duration guarantee.

5. **Support authorized deployment workflows.** Discover the relevant installed skill and inspect the application's deployment mechanism. Before applying changes, verify account, Region, intended resources, and a plan, diff, or change set where supported. Continue within existing user authorization; setup alone does not authorize unrelated infrastructure changes. Observe deployment events and service health, then report the resulting resource identifiers and status. Do not treat an accepted API request as proof of a completed deployment.

6. **Troubleshoot by failure layer.** Use sanitized client, proxy, and service errors to isolate the cause before changing configuration.

   | Symptom | Check and next action |
   | --- | --- |
   | Plugin unavailable | Verify the selected marketplace, plugin name, and client compatibility; refresh its index using the client's documented command. |
   | Server cannot start | Check executable availability in the agent's environment, runtime requirements, arguments, and configuration syntax. |
   | Connection or handshake failure | Verify transport, endpoint, network/proxy settings, and TLS trust; do not disable certificate validation. |
   | Expired or missing credentials | Refresh the intended session and confirm profile selection and credential propagation to the proxy. |
   | Access denied | Identify the denied action and resource; inspect role policies, permission boundaries, organization controls, and relevant service policies before proposing a minimal change. |
   | Tools or skills missing | Check server discovery and local skill installation independently, then reload the appropriate client component. |
   | Deployment fails | Inspect the first failing resource event, account/Region mismatch, quotas, dependencies, and service logs. |

   Retry after correcting an identified cause. Before repeating a mutating operation, inspect existing resources and deployment state to avoid duplicates. If the same failure persists after a targeted correction, stop blind retries and provide the error, evidence, and next diagnostic step. Do not delete resources or widen permissions as an automatic recovery action.

## Inputs / Outputs

**Inputs:** User task; agent name/version; existing configuration and installation scope; selected toolkit component; AWS profile or role reference; intended account and Region; required resource/action scope; and sanitized errors or deployment identifiers when troubleshooting. Obtain credentials through the environment's credential provider, not pasted secret values.

**Outputs:** A justified component choice; configuration changes or a ready-to-apply configuration when execution is unavailable; credential-scope notes without secrets; discovery and smoke-test results; and, when requested, deployment status or a focused troubleshooting report. Include remaining blockers and distinguish verified access from assumptions.

**Completion check:** The intended component is installed or configured, relevant skills/tools are discoverable, and the appropriate read-only validation succeeds. If prerequisites prevent completion within the target window, return a blocked or partial status with the exact missing prerequisite rather than claiming success.

## References

- [AWS Agent Toolkit repository](https://github.com/aws/agent-toolkit-for-aws) — source finding and authoritative component catalog.
- [Upstream README and agent integration instructions](https://github.com/aws/agent-toolkit-for-aws/blob/main/README.md) — installation routes, plugins, skills, and MCP configuration distinctions.
- [AWS Agent Toolkit user guide](https://docs.aws.amazon.com/agent-toolkit/latest/userguide/) — current setup and operational documentation linked by the repository.
- [AWS MCP Server getting started](https://docs.aws.amazon.com/agent-toolkit/latest/userguide/getting-started-aws-mcp-server.html) — direct client configuration guidance.
- [AWS MCP Server tools](https://docs.aws.amazon.com/agent-toolkit/latest/userguide/understanding-mcp-server-tools.html) — current tool, authentication, and Region reference.
