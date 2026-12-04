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
name: 'multi-agent-handoff-constraint-validation'
description: 'Capture shared user constraints, preserve conditional permissions across agent handoffs, and validate merged plans against joint requirements using a single-context baseline.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Multi-Agent Handoff Constraint Validation

## Overview

This skill captures user requirements before delegation and checks whether the combined proposal satisfies them after merging. It addresses the case where every subagent produces a locally acceptable answer but their combination violates a shared condition. Start with one agent reading the complete request, and introduce handoffs only when the task warrants them and their behavior can be evaluated.

## When to Use This Skill

- Parallel proposals share a budget, deadline, resource, exception, or permission.
- A request permits either of two changes but forbids their combination.
- A proposal is valid only if another agent preserves a prerequisite or avoids an action.
- Summaries, context compression, or structured records may omit conditional requirements.
- A merger accepts individually valid components without checking the final assignment.
- An orchestration design needs comparison with a single-context baseline.

## Core Capabilities

1. **Evidence-calibrated architecture selection.** Separate supported study findings from engineering choices, and retain a single-context comparison.
2. **Constraint extraction with provenance.** Preserve source wording, scope, triggers, exceptions, and the distinction between hard rules and preferences.
3. **Conditional handoff contracts.** Carry proposal assumptions and cross-agent obligations alongside candidate outputs.
4. **Joint validation.** Evaluate the complete merged assignment, including higher-order interactions, instead of treating local acceptance as certification.
5. **Targeted repair and abstention.** Repair violated requirements within the authorized scope or return an explicit unresolved result.
6. **Instrument-aware evaluation.** Distinguish constraint failures from extraction errors, truncation, missing handoffs, and orchestration noncompliance.

### Evidence boundary

The source study reports seven preregistered layers with exact scoring. Its full text describes preregistration as hash-frozen plans and code, not a public registry. No visibility, handoff-form, or merger-rereading advantage generalized across task sets. Early comparisons were affected by empty summaries and an orchestrator answering instead of delegating; later results also exposed output-length limits. Equivalence findings use a specified margin and do not establish identical behavior. A single-context agent was cheapest and never dominated on quality and cost in the evaluated settings, but was not always the most conformant. See the [full study](https://arxiv.org/html/2612.04274v1), especially Sections 7–14.

The workflow below is an engineering procedure, not a demonstrated winning interface from that study. Structured records make obligations inspectable; they do not guarantee accurate extraction or superior performance. Rereading supports source reconciliation here, without claiming a universal measured benefit.

### Workflow

**1. Establish scope and a baseline.**

Read the full current request and its applicable amendments. Record the intended deliverable, existing authorizations, operating limits, and known facts. Prefer one context unless specialization, separate tools, or task size provides a concrete reason to delegate; do not introduce agents merely to apply this skill. For an existing multi-agent workflow, validate its available handoffs without requiring new delegation.

**2. Extract a shared constraint ledger before splitting work.**

For each requirement record:

| Field | Required content |
| --- | --- |
| `id` | Stable constraint identifier |
| `source` | Exact relevant wording and request location/version |
| `kind` | Hard requirement, permission, or preference |
| `scope` | Variables, actions, agents, resources, and time interval affected |
| `trigger` | Condition activating the rule |
| `predicate` | Checkable relation over the complete applicable assignment |
| `exceptions` | Explicit exceptions and their conditions |
| `unknowns` | Missing facts or ambiguous interpretations |

Reconcile the ledger with the original wording. A well-formed record is not evidence that all requirements were extracted. Do not convert permission into an obligation, a preference into a hard rule, or silence into permission. Ask for clarification only when an ambiguity materially changes feasibility or authorization; continue independent checks meanwhile.

Example: if delay and packaging change are each permitted but cannot coexist, define booleans `delay` and `packaging_change` and require `not (delay and packaging_change)`. This is at-most-one, not exactly-one, unless the user also requires one change. Encode any delay limit as a separate predicate.

**3. Map dependencies and prepare handoffs.**

Map each constraint to every affected subtask, including conditions whose trigger belongs to another agent. Keep the complete ledger available to the merger. Give workers their relevant constraints and shared dependencies, with original wording or a source reference they can access. Choose full-request visibility or a brief based on the task and local evidence; neither is presumed superior.

Request a candidate plus its qualifications using this compact record or an equivalent representation:

```yaml
request_version: current-request-id
subtask_id: delivery
constraint_ids: [C1]
candidate:
  delay: true
assumptions:
  - packaging_change is false
requires_from_others:
  - packaging_change must remain false
local_checks:
  - constraint_id: C1
    status: conditional
unresolved: []
completion_status: complete
```

Use explicit values for all assigned variables. A worker may certify only its checked scope; a locally extendable candidate means some compatible completion exists, not that the other workers selected that completion. Recommendations and records do not grant permission to execute external actions.

**4. Check handoff integrity before merging.**

Verify expected subtasks returned actual results. Check request versions, missing fields, empty summaries, malformed values, output truncation, and whether an orchestrator answered instead of delegating. Treat absent information as unknown, not false or compliant. Distinguish instrument failures from a validly formed proposal that violates a constraint; retain both in the report.

**5. Validate the complete merged proposal.**

Construct one explicit assignment containing every selected action and shared value. Resolve conflicting assignments rather than silently taking the last value. Reconcile the ledger against the original request at merge, then evaluate every hard predicate and discharge every worker assumption against the actual combined assignment.

Use deterministic checks, truth tables, or an available constraint solver where rules are formalizable. Check triggers, exception scopes, shared totals, prerequisite order, and authorization conditions. Pairwise compatibility alone is insufficient for rules spanning three or more components. Keep unknown results separate from passes; an LLM statement of compliance is not an exact check.

Evaluate soft preferences only among hard-feasible candidates. Report preference tradeoffs separately, without inventing weights or treating a high aggregate score as permission to violate a hard rule.

**6. Repair and revalidate.**

For a violation, report the constraint ID, source wording, conflicting values, and affected subtasks. Prefer the smallest feasible revision consistent with the user's priorities; request new candidates only for affected work when needed. Recompute all predicates after any revision, since fixing one conflict can activate another trigger.

Stop when every hard requirement passes, required facts remain unavailable, constraints are inconsistent, or the agreed time/retry budget is reached. Never relax a user constraint silently. Return `unresolved` or `violated` with concrete blockers if no validated plan is available; a plan satisfying the most constraints is not a valid substitute.

### Interaction tests and design evaluation

Use the following as synthetic checks of the validator, not as claimed paper benchmarks:

| Case | Expected result |
| --- | --- |
| Neither optional change selected | Pass the at-most-one rule |
| Delay only, or packaging change only | Pass that rule; check other limits separately |
| Both selected by different workers | Fail even when both local checks pass |
| One change selected, the other value missing | Unknown; do not certify |
| Action requires prerequisite P, but P is absent | Fail; unknown P gives unknown |
| Conditional permission used outside its trigger | Fail authorization condition |
| Three individually affordable allocations exceed the shared total | Fail the joint budget rule |
| A handoff is empty, stale, or truncated | Flag integrity failure before acceptance |

For architecture evaluation, fix the scoring rules, model settings, token limits, and comparisons before running held-out cases. Include independently constructed task sets with different constraint structures, not only paraphrases of the same cases. Compare single context with any proposed visibility, handoff-form, and rereading variants; do not silently pool different task sets.

Report joint hard-conformance rate, accepted-but-invalid rate, unresolved rate, protocol failures, and whole-workflow cost including orchestration, workers, merging, and retries. Define denominators explicitly; retain failed workflows in primary accounting and label any filtered sensitivity analysis. Measure latency separately if it motivates delegation. Statistical equivalence requires a predefined margin and suitable uncertainty analysis; a nonsignificant difference alone is not equivalence.

For the 15-minute workflow target, prioritize source reconciliation, ledger construction, and validation of one bounded merged proposal. A larger comparative study is separate work; report its status without claiming it was completed within this target.

## Inputs / Outputs

**Inputs:** The complete user request and amendments; candidate plans or existing handoffs; known variable values and limits; subtask ownership and dependencies; applicable authorization boundaries; and an optional time, cost, or retry budget. Architecture comparisons additionally require task sets, fixed configurations, scoring rules, and workflow logs.

**Outputs:** Return a compact validation package containing:

- A source-linked constraint ledger and dependency mapping.
- The chosen architecture and its task-specific rationale.
- Handoff integrity findings and unresolved assumptions.
- The complete merged assignment and per-constraint `pass`, `fail`, or `unknown` results with evidence.
- Any repairs, preference tradeoffs, and remaining blockers.
- An overall status: `validated`, `violated`, or `unresolved`; include cost and comparison results only when measured.

Declare `validated` only when the assignment is complete for all applicable rules, every hard constraint passes, and every required assumption is discharged. An unresolved report is a valid audit deliverable, but it is not a validated plan or authorization to execute one.

## References

- Xiaobo Chen, Genliang Zhu, Ziyuan Wang, and Chu Wang. *What Survives Preregistered Testing in Multi-Agent Handoffs?* arXiv:2612.04274v1, 2026. [Source finding](http://arxiv.org/abs/2612.04274v1) · [Full text](https://arxiv.org/html/2612.04274v1). Sections 7–14 provide the empirical results and evidence boundaries; Sections 3–4 distinguish local validity from joint certification.
