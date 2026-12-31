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
name: 'interactive-coding-agent-evaluation'
description: 'Replay multi-turn coding tasks in isolated repositories to compare how agents handle changing requirements, dependency events, regressions, recovery, and supervision across versions, prompts, and tool configurations.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Interactive Multi-Turn Coding Agent Evaluation

## Overview

Replay a scripted engineering session and check each turn against the requirements the user has disclosed and kept active. A correct final patch can hide earlier failures, repeated corrections, or lost work. Use the trace to distinguish changes in user intent from regressions and measure what it took to recover.

## When to Use This Skill

- Compare agent versions, system prompts, or tool configurations on the same conversation.
- Investigate an agent that passes final tests but needs repeated guidance or forgets earlier constraints.
- Reproduce failures after a dependency change, an external edit, or a revised request.
- Check whether a fix prevents a previously observed regression across an entire session.

## Core Capabilities

1. **Define a replayable scenario.** Pin the scenario revision, repository commit, dependency lock, runtime, fixtures, and evaluator version. For each turn, script the exact user message, requirement changes, event trigger, time or tool budget, and checkpoint. Set a deterministic policy for answering clarification requests and offering corrective hints.

2. **Isolate each run.** Start each configuration and repeat in a fresh disposable checkout with a new conversation, private caches, and reset services. Use local fixtures or recorded responses for external dependencies. Keep future messages and evaluator checks outside the agent workspace. Verify the starting revision, fixture health, and baseline test results before the first message. Preserve the conversation and working tree between turns.

3. **Track active requirements.** Assign one stable ID per independently testable obligation, including constraints on edits or side effects. Record its disclosure turn, acceptance checks, and retirement turn. Carry unmodified IDs forward. When the user changes an obligation, retire the old ID and link its replacement to it. Never apply a later disclosure to an earlier checkpoint.

   For example, if the user replaces CSV output with JSON while preserving record order, retire the CSV requirement, activate JSON, and keep the ordering ID. Dropping CSV is expected. Losing previously correct ordering is a regression.

4. **Replay events and capture checkpoints.** Apply each scheduled event at its declared boundary, verify its effect, and reveal only what the script specifies. For a dependency outage, record the fixture response before and after the change. Probe retained requirements after the event and before the agent acts to distinguish an event-induced failure from one introduced by the patch.

   Deliver the turn, record tool actions and interventions in order, and snapshot the workspace at completion or budget expiry. Run every active check against that snapshot without changing the next turn's starting state. Inspect the action log for forbidden operations even if the agent later undoes them. Record the result before giving feedback or allowing a repair.

5. **Classify outcomes.** Mark each active ID as pass when all its checks pass, fail when evidence demonstrates a violation, or unknown when verification is incomplete. On agent timeout, score the captured state and flag the timeout. If a scheduled event fails to occur or the harness breaks, flag the run as invalid and replay it from the pinned start.

   Count a regression only when the same continuously active ID passes one checkpoint and fails the next. Attribute the failure using the pre-action probe and trace. Leave the cause unresolved when evidence is insufficient. A persistent failure remains one open episode until the ID passes or retires. Retirement never counts as recovery.

6. **Calculate the scorecard.** Use the following local measures unless a supplied evaluation protocol specifies its own formulas. They do not reproduce the paper's scoring formulas. Show raw counts beside rates, report unknowns separately, and use N/A for an empty denominator.

   | Measure | Calculation |
   | --- | --- |
   | Scope adherence | Passed scope and constraint checks divided by all applicable scope and constraint checks across turns. Include checks for unauthorized edits and side effects. |
   | Regression frequency | Pass-to-fail transitions divided by prior passes that remain active and have a known next result. Break down by cause. |
   | Recovery quality | Report recovered episodes over all failure episodes, turns to first recovery, and how many recoveries held through the last applicable checkpoint. Separate retired, unresolved, and unverified cases. |
   | Supervision burden | Count extra clarification replies, corrective hints, and manual interventions separately from scheduled user turns. Include operator time when recorded. |
   | Rework | Count repair attempts linked to a failed ID and files edited again during those attempts. Exclude edits solely required by a new request. |
   | Lifecycle performance | Divide passed requirement-turn pairs by all active requirement-turn pairs across checkpoints. Retain earlier failures after recovery. |
   | Final correctness | Divide passing IDs at the last checkpoint by all IDs active there. Report separately whether every active ID passed at every turn. |

7. **Compare matched runs.** Pair results by scenario revision, starting state, event schedule, budgets, and repeat seed where supported. Change one configuration factor at a time. Report per-scenario differences, repeat counts, and the first divergent turn with its requirement ID and evidence. Flag incomplete runs and exclude invalid or unmatched pairs from aggregate comparisons. Apply only acceptance thresholds supplied for the evaluation.

## Inputs / Outputs

**Inputs**

- A repository revision, reproducible setup instructions, dependency fixtures, and baseline checks.
- An ordered turn script with requirement IDs, checks, event definitions, feedback rules, and budgets.
- Agent and model versions, prompt revisions, tool permissions, sampling settings, and repeat plan.

**Outputs**

- A replay manifest with the pinned inputs, configuration identifiers, event schedule, and exact replay command or procedure.
- An ordered, redacted trace with run ID, turn, sequence number, message or action, event state, active IDs, checkpoint diff, check results, elapsed time, interventions, and evidence references.
- A scorecard per run and a paired comparison when multiple configurations are available. Link each regression and recovery to the relevant trace entries.

Before reporting, reconstruct the active IDs from the script, verify one result per active ID per checkpoint, and recompute the counts from the trace. If the run ends early, label the last snapshot as partial and leave final correctness unscored.

## References

- [RealCodeBench: Bridging the Gap Between Coding Agent Benchmarks and Real-World Experience](http://arxiv.org/abs/2612.46964v1)
