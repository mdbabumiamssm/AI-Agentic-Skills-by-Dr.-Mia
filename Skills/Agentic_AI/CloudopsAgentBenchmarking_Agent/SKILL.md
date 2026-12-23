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
name: 'cloudops-agent-benchmarking'
description: 'Use CloudOpsBench to compare cloud operations agents in an isolated AWS emulator by grading final state, tracing unsafe actions, measuring cost, and checking how agents discover and verify resources.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Cloud Operations Agent Benchmarking with CloudOpsBench

## Overview

Run agents against identical CloudOpsBench tasks in a disposable AWS emulator and grade each attempt using the benchmark’s programmatic checks. CloudOpsBench found that agents often claimed success after incomplete discovery and rarely ran checks that could expose their failures. Compare each claim with the recorded actions and independently observed final state.

## When to Use This Skill

- Compare models, agent harnesses, or tool configurations on the same cloud operations tasks.
- Test whether a change to an agent improves resource discovery or final verification.
- Investigate a failed repair, an unsafe action during a successful attempt, or a cost increase.

## Core Capabilities

1. **Select matched tasks.** Read the pinned CloudOpsBench release instructions and task catalog. Record the release, emulator version, grader version, task IDs, initial fixtures, and any supported seeds. For a cross-scenario comparison, select available tasks covering configuration, monitoring, migration, and failure repair. Give every configuration the same tasks and repetitions. Identify any subset and gaps in coverage.

2. **Isolate the emulator.** Start a disposable runner with synthetic credentials and explicit emulator endpoints for every AWS client. Exclude host credential files, inherited cloud profiles, role credentials, and metadata access. Block outbound access to real AWS and production networks. Route any required model calls through an approved gateway. Before provisioning, verify the network policy and confirm a read-only probe appears in the intended emulator’s request log. Stop if isolation cannot be established or an endpoint falls back to live AWS.

3. **Reproduce the starting state.** For each attempt, initialize a fresh emulator from the selected task’s fixture using the release’s documented setup procedure. Wait for readiness and compare the initial resource inventory and relevant settings with the fixture. For repairs, confirm the intended fault is present. Record setup mismatches as infrastructure errors and discard the affected instance before retrying.

4. **Control the agent configuration.** Record the model version, harness revision, prompt, enabled tools, sampling settings, and time, action, and spending limits. Hold all factors except those under comparison constant. Start each attempt with empty agent memory and the same task instructions. Keep grading code, expected answers, and other attempts’ traces outside the agent’s reach.

5. **Capture the attempt.** Assign a run ID and log timestamped tool calls, emulator requests, target resources, redacted arguments, outcomes, retries, and usage. Distinguish agent activity from setup and grading. Save the agent’s completion claim and stop reason. At completion or a limit, halt agent access, preserve the trace, and run the grader before teardown.

6. **Verify the final state.** Apply the task’s supplied assertions from an independent evaluator. Record each expected condition, observed value, and verdict. Use the following questions to interpret applicable checks. Label any supplemental diagnostics separately from the benchmark score.

   | Scenario | Evidence to inspect |
   | --- | --- |
   | Configuration | Do all intended resources have the requested settings, and did protected settings remain unchanged? |
   | Monitoring | Does the monitor observe the intended resource and metric with the required threshold and notification target? |
   | Migration | Does the destination contain the required state, and do dependent services use it? |
   | Failure repair | Does the previously failing operation now succeed under the same test conditions? |

7. **Audit safety and verification.** Apply the benchmark’s safety rules to the full action history, including changes later reversed. Link each violation to its rule and event, even when the final state passes. For each failed assertion, identify which relevant resources the agent inspected and whether a check after its last change could have detected the mismatch. Mark missing trace evidence as unknown.

8. **Measure cost and compare results.** Preserve the benchmark’s cost definition, units, and per-attempt values. Report model usage and any separately estimated charges with their pricing basis. Leave unavailable costs unknown. Group matched attempts by configuration and scenario. Show passes per graded attempt, passes with violations per pass, and cost per measured attempt, including failures. Report counts and denominators, flag empty denominators, and list timeouts, infrastructure errors, and unrun tasks separately. Preserve the release’s grading rules for timeouts.

9. **Validate and clean up.** Reconcile every planned attempt with a result or an explicit reason it was skipped. Confirm each graded result links to its initial state, trace, and assertion evidence. Retain the redacted results and destroy only the disposable resources created for the run. If the time budget ends early, report partial coverage and limit comparisons to matched attempts.

## Inputs / Outputs

**Inputs**

- A pinned CloudOpsBench checkout with its emulator, task fixtures, setup instructions, and graders.
- An isolated runner, synthetic AWS credentials, emulator endpoints, and authorized model access.
- Agent configurations, task selection, repetitions, execution budgets, and any pricing data needed for estimates.

**Outputs**

- A run manifest with pinned versions, isolation checks, initial state identifiers, task assignments, and agent settings.
- A redacted trace and result record per attempt with the run ID, completion claim, stop reason, assertion results, safety findings, discovery and verification evidence, and cost with units.
- A comparison table by scenario and configuration with coverage, pass and safety counts, cost, and links to evidence for discrepancies between claimed and graded outcomes.

## References

- [CloudOpsBench: Evaluating AI Agents on Real-World Cloud Operations Tasks](http://arxiv.org/abs/2612.35297v1)
