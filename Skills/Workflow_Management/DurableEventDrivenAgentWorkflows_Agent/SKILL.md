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
name: 'durable-event-driven-agent-workflows'
description: 'Design and test durable agent workflows that checkpoint before sleep and resume on events, deadlines, or verified absence across restarts and repeated deliveries.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Durable Event-Driven Agent Workflows

## Overview

Turn a long-running objective into bounded reasoning episodes connected by a restricted wake contract inspired by TriggerDSL. A persistent control plane owns checkpoints, observations, timers, and wake delivery so the model can stop between episodes and resume with the evidence that triggered each wake.

## When to Use This Skill

- An agent must wait for a reply, a job result, or a deadline beyond its current session.
- A decision depends on whether an expected event occurred within a time window.
- Restarts, lost notifications, or duplicate deliveries could skip work or repeat an action.
- A pending objective must support cancellation even when a wake is already queued.

## Core Capabilities

1. **Define a restricted wake contract.** Assign a workflow ID and a generation that changes whenever the wait is replaced. Allow only typed event matches, deadlines, and absence over finite windows. Specify the source, correlation key, time basis, and reason ID for each condition. Reject unknown operators, executable expressions, and ambiguous time boundaries.

2. **Preserve distinct reasons.** Record each observation once by stable `(source, event_id)`. Persist each matching reason by `(workflow_id, generation, condition_id, occurrence_id)`, using the event ID or a scheduled window ID as the occurrence. A single wake can carry several reasons. Keep separate matches even when their payloads are identical.

3. **Require proof of absence.** For a window `[start, end)`, wait until the deadline passes and every relevant source confirms gap-free coverage through the window end. Check all covered observations for a match. If coverage is incomplete, keep the result unknown and reconcile the source or escalate at the configured limit. Elapsed time alone cannot establish absence.

4. **Commit sleep atomically.** In one transaction, check the current generation and cancellation state, save the objective, progress, remaining budget, and source cursors, install the next contract, mark the workflow waiting, and enqueue its activation in the outbox. Stop the episode only after commit. On activation, replay from the saved cursors and check overdue timers to cover events that arrived during registration.

5. **Deliver and recover wakes.** Commit matched reasons, cursor advancement, and the wake outbox entry together. Retry unacknowledged entries with the same delivery ID. Periodically scan for pending work and expired claims so a lost notification cannot strand a workflow. Atomically claim the current generation, reload its checkpoint and pending reasons, and acknowledge delivery only after durable acceptance. Reclaim interrupted work from the last committed state.

6. **Bound each episode.** Set time, tool-call, and retry limits before invoking the model. Record completed actions with stable idempotency keys. If an external action has an uncertain outcome, reconcile it before retrying or pause for review. Commit consumed reasons with the next checkpoint. Finish, install a new wait, or escalate when the budget runs out.

7. **Fence off cancelled work.** Persist cancellation and invalidate the active generation in one transaction. Check the generation and cancellation state at claim, before each external action, and at checkpoint commit. Discard stale deliveries and report any effects already in flight.

8. **Test recovery.** Use an isolated store, a controllable clock, and simulated external actions. Replay the same observations with and without each fault. Compare committed state, reason IDs, and action records after recovery.

   | Fault to inject | Expected result |
   | --- | --- |
   | Drop the notification after the wake outbox entry commits. | A recovery scan finds the entry and resumes the workflow. |
   | Redeliver an event and its wake, then supply an identical payload with a new event ID in the same wait. | Each distinct event contributes one reason. Retrying the wake repeats no completed action. |
   | Advance past the deadline with incomplete coverage, then deliver an in-window match. | Absence stays unknown until the match rules it out. A separate run with full coverage and no match yields one absence reason. |
   | Kill the worker between checkpoint and outbox writes, then repeat immediately after commit but before dispatch. | The first restart sees the prior state. The second sees the new checkpoint and a recoverable outbox entry. Neither exposes a partial commit. |
   | Cancel after enqueue and before claim, then replay the wake. | The workflow remains cancelled and starts no new action. |

## Inputs / Outputs

**Inputs**

- Objective, completion criteria, permitted actions, cancellation signal, and episode budgets.
- Event sources, stable identifiers, correlation fields, replay cursors, and evidence each source can provide for completeness.
- Wake conditions, time zone, window boundaries, and available checkpoint and delivery mechanisms.

**Outputs**

- A validated wake contract and a checkpoint layout identifying the active generation, pending reasons, source progress, and outbox records.
- A transition trace showing why the workflow waited, resumed, completed, escalated, or was cancelled.
- A fault-test report with expected and observed outcomes, unresolved gaps, and any tests left unrun. If no runtime is available, label the cases as a test plan.

**Example**

For a ticket awaiting a reply between 09:00 and 12:00 UTC on the same day, match replies by ticket ID and event time in `[09:00, 12:00)`. At noon, coverage only through 11:50 leaves the outcome unknown. A reply timestamped 11:55 and delivered at 12:03 satisfies the reply condition. Without a match, emit the absence reason only after the source confirms coverage through noon.

## References

- Mukul Singh, [Real Work Takes Time: Durable Event-Driven Continuation for AI Agents](http://arxiv.org/abs/2612.45175v1). The single-host prototype tested local process recovery. Its results do not establish distributed reliability, long-term autonomy, or the quality of model-generated triggers.
