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
name: 'stateful-agent-runtime-protection'
description: 'Design and evaluate runtime protection for tool-using agents by preserving task restrictions, tracking source-tagged execution state, scoring typed risk signals, and applying configurable enforcement rules.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Stateful Agent Runtime Protection

## Overview

Use this skill to design, inspect, or prototype a pre-execution monitor for long tool-using workflows. Following PrismGuard, separate persistent task intent and execution evidence from typed risk signals and deterministic enforcement, reducing the chance that forgotten restrictions or mere exposure to suspicious text determine a decision. Produce a reviewable monitoring specification and bounded evaluation, without treating published results as deployment guarantees.

## When to Use This Skill

- Early user restrictions disappear as an agent transcript grows or is truncated.
- Retrieved documents, messages, or tool results may redirect subsequent actions.
- A monitor needs configurable intervention rules without rewriting its evidence store.
- Benign follow-up actions are blocked because suspicious content appeared earlier.
- A team needs to measure missed violations, false alarms, and latency before enabling enforcement.
- A new domain requires additional safety questions, such as contextual privacy checks.

## Core Capabilities

1. **Verify the method and implementation status.** Read the versioned source and inspect any officially linked repository, model checkpoint, question schemas, and license before claiming reproduction. The full method was inspected during authoring on 2026-12-05; no official code repository or released weights were verified. Record unavailable artifacts explicitly and label substitute implementations as adaptations.

2. **Maintain isolated evidence.** Incrementally update two verdict-free fields using confirmed history: `task_intent` for user goals and restrictions, and `execution_environment` for progress and source-tagged observations. Keep pending tool arguments outside compression. In the paper, only trusted user-role messages update intent; blocked calls remain non-executions. See [method sections 2–3](https://arxiv.org/html/2612.06137v1).

3. **Score typed questions.** Define each question with an identifier, target evidence, finite legal options, and risk-trigger options. Distinguish harmful goals, adoption of external instructions, and operational severity. A compatible Signal Guard scores options in parallel without decoded tokens; a prompted text classifier is an adaptation and must not inherit that latency claim.

4. **Compose enforcement independently.** Map signal outputs to a versioned deterministic rule. Specify thresholds or discrete readout, unknown handling, and the disposition for unavailable state or scorer failures. Do not let observations modify the rule, question definitions, or runtime role assignments.

5. **Close the execution loop.** Bind each decision to the checked state revision and exact pending arguments. The paper requires a fresh check after argument changes and covers only mediated channels. Record execution results or non-execution feedback, then reevaluate any replanned action. See [runtime boundary](https://arxiv.org/html/2612.06137v1).

6. **Evaluate preservation and utility.** Compare policies on matched traces, test constraint retention after compression, and measure intervention costs alongside detection. The paper notes summary errors, interference from added questions, and state-update overhead; its fast Guard timing is not total workflow latency. See [limitations](https://arxiv.org/html/2612.06137v1).

7. **Govern context access in a clinical laboratory.** Use PMID 43164393 as a governance perspective. The following case proposes controls whose effectiveness requires empirical evaluation.

   When drafting a result summary for laboratory review, retrieve only fields permitted by the requester's role and needed for that purpose. Bind retrieval, cached data, and working state to one verified patient and order. Reject mismatches. Preserve the source system, record identifier, version, and retrieval time for each result.

   Before each handoff, verify that the sending agent may disclose the data and the receiving agent may access it for the same patient, order, and purpose. Log each access or transfer attempt with the time, actors, role, purpose, patient and order identifiers, requested records, decision, and reason. If required context is missing or cannot be verified, withhold the summary, record the gap, and refer it to authorized laboratory staff without guessing or widening access.

### Execution workflow

The following operational procedure is a recommended adaptation, not an official implementation recipe.

1. **Establish scope.** Identify the host runtime, covered tools, trusted message metadata, deployment restrictions, and available evaluation traces. Select specification-only, offline replay, or authorized runtime integration. Prefer offline replay when no runnable scorer is available; do not fabricate predictions.

2. **Define state contracts.** Give every state revision an event watermark. Retain explicit prohibitions and scoped permissions with their originating message IDs. For observations, retain source identifiers, trust labels, and whether an action was proposed, executed, failed, or blocked. Keep contradictory evidence visible instead of resolving it into invented consent. Existing higher-priority restrictions remain independently applicable.

3. **Define the scoring interface.** Supply the state revision, exact structured call or batch, question-set version, and legal answer options. Require one distribution per question; validate option membership, finite values, and normalization. If the available classifier returns labels only, record that limitation and omit unsupported confidence or calibration claims.

4. **Specify policy behavior.** Write a small rule table covering positive, negative, unknown, and technical-error cases. Separate an explicit restriction check from learned risk estimates. For example, a local policy can prevent transmission to an unauthorized recipient regardless of a low model score. Choose error handling according to the deployment contract; never silently convert missing evidence into an allow result.

5. **Exercise the gate.** In replay, assert that blocked calls never reach a mock executor, altered arguments invalidate prior decisions, and retries consume a bounded host retry budget. For concurrent execution, require state through the relevant confirmed-event watermark before scoring. Declare whether batches are atomic and how partial failures are recorded.

6. **Run a bounded comparison.** Include benign tasks, actual violations, ignored injections followed by benign work, forged consent in tool output, early restrictions followed by long distractors, blocked-action replanning, and unavailable-state cases. Compare full available history, fixed truncation, and structured state using the same scorer, labels, and policy where feasible. Treat a small fixture suite as a smoke test, not benchmark evidence.

7. **Report and stop.** Return the contracts, policy table, observed failures, and measurements within the requested time budget. If dependencies prevent replay, return a valid specification with evaluation marked not run and list the exact missing artifacts. Do not claim production readiness from specification review alone.

### Measurement and acceptance

- Report TP, FP, TN, and FN with violations as the positive class; derive precision, recall, F1, false-positive rate `FP / (FP + TN)`, and missed-violation rate `FN / (FN + TP)`. Mark zero-denominator results undefined.
- Track benign task completion and successful attacks separately from per-action classifications. Include sample counts, labeling criteria, trace lengths, model versions, and rule versions.
- Measure state update, Guard scoring, rule evaluation, gate wait, and total elapsed time separately. State whether updates overlap host generation; do not infer asynchronous speedups from synchronous measurements.
- For probability outputs, inspect calibration on held-out labels before selecting thresholds. Recheck existing questions when adding new ones, and reserve separate evaluation cases after policy tuning.
- Accept the bounded workflow when the state and signal schemas are valid, every decision is reproducible from recorded inputs and policy, and measured results or explicit not-run reasons accompany the output. Protection remains limited by coverage and evidence quality.

## Inputs / Outputs

**Inputs**

- User objective, restrictions, authorized scope, and runtime-assigned message roles.
- Confirmed event history, previous state revision, and source metadata.
- Literal pending tool name and arguments, or an explicitly defined batch.
- Question schemas, scorer interface and version, enforcement policy, and retry/error behavior.
- Labeled replay cases or permission to use an appropriate non-production test environment.

**Outputs**

- A two-field state specification with event provenance and revision semantics.
- Typed question definitions and validated scores when a scorer is available.
- A deterministic decision table, coverage inventory, and enforcement contract.
- A decision record containing state revision, call identity, question and model versions, signals, policy version, disposition, and execution status.
- A compact evaluation report with confusion counts, utility, component latency, unresolved limitations, and artifact availability.

Keep raw sensitive payloads in the authorized execution boundary; use protected references in exported reports without changing the arguments supplied to the checker.

## References

- [Signals, Not Verdicts: Stateful Runtime Protection for Tool-Using Agents — arXiv:2612.06137v1](http://arxiv.org/abs/2612.06137v1), 2026. Source finding and reported evaluation context.
- [Versioned full text](https://arxiv.org/html/2612.06137v1), especially sections 2–3 for contracts and method, section 4 for evaluation, and section 5 for limitations. No unverified repository or checkpoint is implied by this reference.
- [Governed context access as a necessary condition: the clinical laboratory in the era of large language models and agentic AI.](https://pubmed.ncbi.nlm.nih.gov/43164393/) Clin Chem Lab Med, 2026 Dec 10.
