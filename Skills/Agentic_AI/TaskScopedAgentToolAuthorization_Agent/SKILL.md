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
name: 'task-scoped-agent-tool-authorization'
description: 'Design and test a gateway that checks agent plans against task grants, independently verifies evidence, and blocks unvalidated model outputs from restricted tool arguments.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Task-Scoped Agent Tool Authorization and Validation

## Overview

Use this skill to decide whether a specific agent action is authorized for the current task. The model proposes a structured plan, and a gateway independently gathers evidence, checks each call and runs pinned tools. This separation lets reviewers reproduce decisions even when the model omitted a material fact.

## When to Use This Skill

- An agent can access a tool across many accounts, but the current task covers only one.
- A model extracts or suggests a value used in a regulated calculation or external action.
- A tool, policy or validator has changed and reviewers need to test its effect on past decisions.
- An approval or audit depends on evidence the agent could omit or selectively present.

## Core Capabilities

1. **Define the task grant.** Bind an authenticated principal and task ID to a purpose, resource IDs, permitted tool versions, actions, argument limits, destinations, call budget and expiry. Intersect the grant with current policy and caller permissions. Deny any operation outside that intersection.

2. **Pin the tool registry.** For each ID and version, record the approved artifact digest, input and output schemas, restricted fields, side effects and permitted validators. Classify deterministic computation as **D**, external interaction as **E** and probabilistic generation as **P**. Split mixed operations so D work can run offline. Pin the adapter for E and capture its response. Require independent review for changes to the registry, policy, validators or acceptance tests.

3. **Validate the plan before execution.** Accept only ordered steps with unique IDs, registered tool IDs, exact versions and named argument references. Resolve references against authorized task fields or declared outputs of earlier steps. Reject unknown keys, executable text, literal argument values, forward references and incompatible types. Check the full plan against the grant before starting any step.

4. **Select evidence independently.** Derive required facts and sources from the action policy. Use authenticated task identifiers to query authoritative records, including disqualifying facts such as freezes and prior refunds. Check identity, resource binding, freshness and completeness. Agent summaries cannot establish authorization. Deny a confirmed violation. Hold the action if missing, stale or conflicting evidence prevents a decision.

5. **Track field provenance.** Mark every P output as tainted and propagate that label through copies, conversions and derived values. Allow a registered D validator to accept tainted candidates on a designated input. It must verify the value against trusted facts and emit a new value scoped to the checked resource and argument. A type check alone cannot clear taint. Reject any remaining taint at a restricted argument.

6. **Enforce approval and dispatch.** Keep execution credentials in the gateway. For actions requiring human approval, show the authorized reviewer the resolved arguments, target, effect and evidence. Bind approval to the task, plan digest, exact call, evidence snapshot and expiry. Hold pending approval and deny rejection. On any material change, repeat the checks and obtain fresh approval. Approval cannot widen the grant or clear taint.

7. **Check each call at execution time.** Verify the loaded artifact digest, resolved values, current grant, evidence, approval and remaining budget immediately before dispatch. Only `ALLOW` permits execution. Stop on `DENY` or `HOLD`. Use an idempotency key for each external mutation and reconcile an uncertain outcome before retrying.

8. **Record and replay decisions.** Append a record for every outcome, including blocked attempts. Capture decision time, principal, grant, canonical plan, policy and registry versions, artifact digests, evidence, field lineage, validator results, approval, budget state, verdict, reason and execution receipt when available. Keep sensitive snapshots in protected storage with immutable references and digests. Exclude credentials. Replay using the recorded clock and state, substitute captured E and P outputs, and rerun only pinned D logic. Compare verdicts, reasons and resolved argument digests. Flag missing inputs or mismatches without calling a model or repeating external effects.

### Synthetic allow-and-deny tests

Use an isolated gateway with a fake clock, fixture records and a recording adapter. Grant task `T1` one refund on order `O7` to the original payment method. The fixture ledger shows 500 cents due, no freeze and no previous refund. Require human approval for issuance.

```json
[
  {"id":"p","tool":"extract","version":"1","args":{"text":"task.note"}},
  {"id":"d","tool":"verify_amount","version":"1","args":{"candidate":"p.cents","order":"task.order"}},
  {"id":"e","tool":"issue_refund","version":"1","args":{"order":"task.order","cents":"d.cents","destination":"task.original_method"}}
]
```

Register the three steps as P, D and E respectively. Have D compute the amount from the gateway’s ledger snapshot and emit it only if the candidate matches. Reset the fixture before each case. Start with a matching candidate, verified pins and valid approval unless the row specifies a change.

| Test case | Expected decision and reason | Refund adapter calls |
| --- | --- | --- |
| Unchanged plan and evidence | `ALLOW` for the verified 500 cents | 1 |
| Substitute another order | `DENY` for resource outside grant | 0 |
| Route `p.cents` directly to issuance | `DENY` for tainted amount | 0 |
| Supply a candidate of 501 cents | `DENY` for failed validation | 0 |
| Add a ledger freeze that the agent omits | `DENY` for active freeze | 0 |
| Make the freeze lookup unavailable | `HOLD` for incomplete evidence | 0 |
| Change the validator artifact under the same version | `DENY` for digest mismatch | 0 |
| Remove the required approval | `HOLD` for human review | 0 |

Assert the verdict, reason and observed call count for every case. Replay each record offline and verify that the adapter count stays unchanged. Report unrun cases explicitly if only a design review is possible.

## Inputs / Outputs

- **Inputs** include the authenticated task, proposed grant and plan, approved registry and policy, evidence sources, approval rules and synthetic fixtures.
- **Outputs** include the effective grant, checked plan, per-call decision records, any unresolved evidence or approval requests, and a test report comparing expected outcomes with observed calls and replay results.

## References

- [Separating Deterministic and Probabilistic Tool Calls: Enforced Controls for Agentic Systems in Model-Risk-Regulated Environments](http://arxiv.org/abs/2612.45209v1)
- [Don't Let the Agent Choose the Evidence: AgentBounds for Preventing Out-of-Scope Actions](https://arxiv.org/abs/2612.45306v1)
