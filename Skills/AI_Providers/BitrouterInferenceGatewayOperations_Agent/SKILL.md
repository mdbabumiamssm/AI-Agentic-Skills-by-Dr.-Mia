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
name: 'bitrouter-inference-gateway-operations'
description: 'Configure and troubleshoot BitRouter for OpenAI and Anthropic clients, isolate provider credentials, and verify routing, fallback, compatibility, and cost with controlled requests.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# BitRouter Inference Gateway Operations

## Overview

Use BitRouter to route OpenAI Chat Completions, OpenAI Responses, and Anthropic Messages through a shared inference gateway. Verify each required client and provider combination with a small synthetic request, then compare the observed destination and usage with the proposed production policy.

## When to Use This Skill

- Connect an SDK or agent to BitRouter or migrate it between gateways.
- Add a provider, change a model selector, rotate credentials, or review fallback order.
- Diagnose authentication errors, missing models, incomplete streams, or unexpected provider charges.
- Assess cost, data residency, and retention requirements before rollout.

## Core Capabilities

1. **Identify the running gateway.** Compare `bitrouter --version` and `bitrouter build-info` with `bitrouter status`. Confirm the standalone service is running and that the administrative context and inference URL identify the same deployment. Check the installed release's help and configuration schema before applying examples.

2. **Verify configuration and isolate credentials.** Inspect the active configuration and preserve its revision for rollback. For a fresh, private loopback test, the following `bitrouter.yaml` inherits catalog endpoint and protocol settings. Retain only providers approved for the test.

   ```yaml
   inherit_defaults: true
   server:
     listen: "127.0.0.1:4356"
     skip_auth: true
   providers:
     openai: {}
     anthropic: {}
   ```

   - Supply `OPENAI_API_KEY` for `openai` and `ANTHROPIC_API_KEY` for `anthropic` through the gateway service environment. Keep secrets out of YAML, command arguments, logs, and reports.
   - Use `skip_auth: true` only on isolated loopback. Require an access policy and protected transport for remote clients. Give clients a scoped gateway credential and keep administrative credentials separate.
   - For a new test instance, run `bitrouter serve --config bitrouter.yaml` in the foreground. For an existing instance, inspect `config_state` in `bitrouter status`. Apply authorized reloads from a controlled environment because local `bitrouter reload` forwards provider variables. Use the owning service manager for required restarts. Resolve mixed or unknown state before testing.

3. **Map selectors to approved upstreams.** Run `bitrouter providers list` and `bitrouter models`. Set `MODEL` to an exact selector and inspect `bitrouter route "$MODEL"`. A canonical `lab/model` can resolve to several providers. Use a verified `provider:lab/model` pin for a single-provider baseline.

   - Record the client protocol, selector, upstream model ID, provider, endpoint, adapter, and eligible fallback order. For custom providers, check `api_base`, `api_protocol`, and `models` against the actual service.
   - Check each possible destination against the allowed regions, data classes, and spending limit before sending traffic. Stop if the chain includes an unapproved recipient. A route preview cannot establish which provider handled a live request.

4. **Test each required interface.** Set `BITROUTER_ENDPOINT` to the approved gateway origin, such as `http://127.0.0.1:4356` for the example. Supply `BITROUTER_API_KEY` through the client environment when authentication is enabled. Run only the applicable probes, one at a time, with a compatible selector and an agreed request budget.

   ```sh
   bitrouter chat completions create --model "$MODEL" --input 'Reply only with OK' --max-tokens 32
   bitrouter responses create --model "$MODEL" --input 'Reply only with OK' --max-tokens 32
   bitrouter messages create --model "$MODEL" --input 'Reply only with OK' --max-tokens 32
   ```

   | Client API | SDK base URL | HTTP POST path | Expected text location |
   | --- | --- | --- | --- |
   | Chat Completions | Origin plus `/v1` | `/v1/chat/completions` | `choices[0].message.content` |
   | Responses | Origin plus `/v1` | `/v1/responses` | An `output_text` block in an output message's `content` |
   | Messages | Origin alone | `/v1/messages` | A `text` block in `content` |

   Check successful completion, response shape, and the requested reply separately. Repeat through the actual SDK when validating a migration. For cross-protocol translation, keep the target fixed and vary the client interface. Test streaming, tool calls, and structured output individually when required. Verify terminal stream events and exit status, parse tool arguments without executing tools, and validate structured data against the requested schema.

5. **Trace the actual route and cost.** Correlate each probe with `bitrouter requests --limit 10` and authorized service traces using a request ID or an isolated time window. Record the observed provider, model, attempts, completion status, elapsed time, and token usage where available. Mark ambiguous attribution as unverified.

   Sum applicable input, output, and cache charges across billable attempts using the provider's dated rates and units. Separate estimates from invoiced charges. Mark missing usage or rates as unknown. Check where prompts, outputs, and telemetry may be stored and which parties can receive data during fallback.

6. **Diagnose failures and verify recovery.** Change one variable at a time and repeat only the affected probe within budget.

   - For 400 or 404, check the SDK base path, selector, and unsupported fields. For 401 or 403, identify whether the gateway rejected the client or the upstream rejected the service credential.
   - For 429, timeouts, or 5xx, inspect attempts before retrying. Honor any retry delay and bound retries by the remaining time and spend. Reconcile partial streams and uncertain completions before replay to avoid duplicate charges or tool actions.
   - In isolated staging, simulate a retryable primary failure with a controlled stub. Verify the approved secondary received the request in the expected order. With fallback disabled, confirm the error reaches the client and no secondary receives traffic.
   - Stop on unexpected egress, credential exposure, or a breached limit. If an authorized change caused the failure, restore the prior revision, check live state, and rerun the baseline once safe.

## Inputs / Outputs

**Inputs**

- Gateway build, deployment context, origin, sanitized configuration, and credential references.
- Required client APIs and features, model selectors, allowed destinations, data handling rules, and test budget.

**Outputs**

- A redacted map of the active configuration, provider bindings, fallback order, and rollback revision.
- A test record per interface and feature with expected and observed routes, evidence ID, result, usage, and estimated cost. Label each check passed, failed, or unverified.
- A rollout recommendation listing data recipients, retention and region constraints, cost assumptions, and unresolved risks. Hold rollout when required checks fail or remain unverified. If live testing is unavailable, return the configuration review and identify the pending probes.

## References

- [BitRouter source repository and quickstart](https://github.com/bitrouter/bitrouter)
- [Provider configuration and model discovery](https://github.com/bitrouter/bitrouter/blob/main/docs/providers.md)
- [OpenAI and Anthropic client interfaces](https://github.com/bitrouter/bitrouter/blob/main/docs/clients.md)
- [Native inference CLI](https://github.com/bitrouter/bitrouter/blob/main/skills/bitrouter/references/cli.md#native-inference-client)
- [Gateway operations and configuration activation](https://github.com/bitrouter/bitrouter/blob/main/docs/operations.md)
- [Routing and request diagnostics](https://github.com/bitrouter/bitrouter/blob/main/skills/bitrouter/references/diagnose.md)
