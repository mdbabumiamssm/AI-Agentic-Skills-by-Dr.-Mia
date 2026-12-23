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
name: 'agent-verification-loop-evaluation'
description: 'Evaluate verifier-gated retries in chains and branching workflows by measuring repairs, damage, final accuracy, cost and latency to choose verifier placement, retry limits and escalation rules.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Agent Verification Loop Evaluation and Placement

## Overview

A verifier can catch an error or send a correct answer through a repair that breaks it. Compare matched one-pass and verified runs to determine which changes survive downstream and whether the final accuracy gain justifies the extra cost and delay. Check the assumptions behind any claim that local improvements preserve final accuracy.

## When to Use This Skill

- Decide which steps in a chain or directed acyclic graph (DAG) should receive a verifier.
- Investigate why higher step accuracy coincides with worse final results.
- Compare fixed rounds, stopping at first acceptance, and escalation after repeated rejection.
- Reassess a retry policy after changes to a verifier, tool, task mix or workflow.

## Core Capabilities

1. **Define the comparison.** Draw the dependencies, including joins and the final scoring step. Specify independent binary correctness criteria for each evaluated output and the final result. Keep the verifier's verdict separate from these labels.
   - Group cases by task type and risk before analysis. Set the target mix, acceptable accuracy loss, cost and latency limits, and confidence level with the available requirements.
   - Run one pass without checks or retries. On the same cases, enable one candidate loop at a time, then test promising combinations together. Hold model versions, prompts outside the intervention, tool state and sampling settings fixed. Pair seeds where supported.
   - Reuse the same first candidate to isolate a local loop. For the end-to-end comparison, rerun all affected descendants with the actual selected output. Replay external writes in a sandbox or use recorded responses to avoid duplicate actions.

2. **Record the retry policy and trace.** Define a retry cap `K` as at most `K` extra generations after the initial attempt. Specify what each rejection triggers and which output is returned or escalated at exhaustion.
   - For fixed rounds, execute the scheduled checks and conditional repairs through the chosen round count. For first acceptance, stop on the first accepted candidate or at the cap. Record whether the last candidate was checked.
   - Log case ID, task type, run or seed, policy, node, ordered parent IDs and correctness labels, attempt index, candidate ID, independent label, verifier verdict, action, selected output ID and stop reason.
   - Capture timestamps, model and tool usage, billed cost, timeouts, escalations and final correctness. Track skipped nodes separately from incorrect outputs. Flag missing labels and report coverage by policy.

3. **Measure repairs and damage.** Within each task type and input condition, pair the initial candidate with the output the loop actually returns. Count each labeled pair once, including unchanged candidates and immediate acceptances.

   | Initial → returned | Count | Interpretation |
   |---|---|---|
   | Wrong → wrong | WW | Error remains |
   | Wrong → correct | WC | Repaired error |
   | Correct → wrong | CW | Damaged result |
   | Correct → correct | CC | Correctness preserved |

   - With `N = WW + WC + CW + CC`, report repair rate `WC / (WW + WC)`, damage rate `CW / (CW + CC)` and absolute accuracy change `(WC - CW) / N`. Mark zero denominators as unavailable. Report abstentions and escalations outside this table when they lack a binary label.
   - For a baseline correctness probability `p`, the expected local change is `(1 - p) × repair rate - p × damage rate` when those rates apply to that population. Reassess the balance when upstream loops change the input mix.
   - Among checked candidates, measure acceptance of wrong outputs and rejection of correct outputs using the respective label totals as denominators. Break these rates down by attempt to diagnose missed errors and unnecessary retries.

4. **Check a chain.** Within each task type, verify that the preceding correctness bit captures relevant history and that each downstream conditional mechanism stays fixed across interventions. Check whether repair and damage rates given initial correctness are independent of incoming state. Inspect prompt changes, shared memory and error subtypes for violations.
   - At each downstream step estimate `q1 = P(correct | predecessor correct)` and `q0 = P(correct | predecessor wrong)` for the mechanism in use. Require `q1 >= q0` for monotone propagation.
   - For one isolated change, estimate its final effect by multiplying its local accuracy change by the product of downstream `q1 - q0` terms under the fixed binary model. A negative term can reverse a gain. Compare the estimate with measured final outcomes.
   - Under the stated chain assumptions, nonnegative isolated local changes at all proposed sites suffice for joint non-harm. If rates depend on incoming state, check each state separately using the DAG procedure.

5. **Check a DAG.** Visit nodes in topological order. Confirm that, within a task type, the joint correctness distribution factors into stable node mechanisms conditional on the full vector of parent correctness bits. Check for shared failures, hidden routing decisions and information passed outside the graph.
   - For each proposed loop and every feasible parent vector `s`, estimate `P(node correct | s, loop) - P(node correct | s, one pass)` on matched inputs. Require a nonnegative difference in every configuration, including those newly reachable under combined policies.
   - Check downstream monotonicity by changing one parent bit from wrong to correct while holding all others fixed. Require that correctness probability never decreases. Include joins and the final scorer. Preserve observed parent dependence when estimating joint outcomes.
   - Record missing or sparse configurations explicitly. Use controlled replay where feasible. A pooled improvement cannot establish the guarantee when a required configuration is harmful or unresolved.

6. **Validate the final effect.** Score every assigned case under the same prespecified treatment of failures, timeouts and abstentions. Report automated success, escalation frequency and eventual success separately when reviews are available. Bound the effect of unresolved outcomes by scoring them both ways.
   - Compute paired final accuracy differences against one pass and against the same policy with each candidate loop removed. Trace final wins and losses back to local transitions. Check how often repairs disappear or damage spreads after a join.
   - Report sample counts and uncertainty by task type, then aggregate with fixed target weights. Resample independent cases as paired units, keeping repeated runs together. Use simultaneous one-sided bounds for multiple required non-harm checks and reserve fresh cases for the selected policy.
   - Distinguish structural assumptions from estimates. Claim statistical support for non-harm only when all required lower bounds reach zero or higher and the assumptions are justified. A bound above a negative tolerance supports only that tolerance. If evidence is incomplete, state which comparisons remain unresolved.

7. **Choose placement, limits and escalation.** Compare final accuracy, mean cost per assigned case, retry counts, median and tail wall-clock latency, and escalation load. Include verifier, repair, downstream rerun and review costs. Measure elapsed workflow time directly for parallel branches.
   - Eliminate policies that violate agreed limits or risk constraints. Prefer the least costly placement that meets the accuracy goal on held-out cases. Keep one pass when extra checks show no useful gain and one pass meets requirements.
   - Compare adjacent caps on the same cases. Increase the cap only while the incremental final benefit warrants the extra cost and delay. Treat later attempts as a selected group of harder cases.
   - Specify the stop action for acceptance, repeated rejection, exhausted budget and unresolved high-risk outputs. Route unresolved cases to an authorized reviewer or abstain when no safe fallback exists. If no policy qualifies, identify the evidence or verifier change needed before deployment.

## Inputs / Outputs

**Inputs**

- Workflow dependencies, candidate verification sites, retry and fallback policies, and comparable execution traces or an authorized replay environment.
- Representative cases, independent labels or scoring rules, task mix, cost units, latency budgets and decision criteria.

**Outputs**

- A comparison table with one row per policy and task type showing case count, label coverage, repairs, damage, final accuracy and paired change with uncertainty, cost, latency, retries and escalations.
- A chain or DAG assessment listing conditional estimates, unsupported assumptions, missing configurations and observed downstream reversals.
- A recommendation naming the selected sites, stop rule, retry cap and escalation path, with the measured trade-off against one pass. If available data or time are insufficient, return a provisional assessment and the smallest set of missing comparisons needed to decide.

## References

- [Verification Loops in Agentic Workflows: When They Help, When They Hurt, and Where to Place Them](http://arxiv.org/abs/2612.35337v1) (arXiv:2612.35337v1).
