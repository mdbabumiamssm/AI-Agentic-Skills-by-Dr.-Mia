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
name: 'autonomous-research-system-evaluation'
description: 'Evaluate autonomous code optimization systems under fixed budgets, separating continual learning, idea diversity, and collaboration gains through reproducible baselines and independent verification.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Autonomous Research System Evaluation

## Overview

Evaluate single-agent and multiagent autonomous research systems on code optimization tasks by separating continual learning, idea diversity, and multiagent acceleration. Use reproducible baselines, fixed resource budgets, and independent verification to distinguish valid improvements from additional search expenditure. The cited finding motivates these evaluation axes; treat its reported results as preliminary until the full methods are inspected, and label the operational metrics below as local evaluation choices rather than exact reproductions of the paper.

## When to Use This Skill

- Compare a research agent with a collaborating team on the same optimization task.
- Determine whether retained history improves search beyond independent sampling.
- Detect repeated ideas, convergent solution families, or diversity collapse.
- Measure time savings alongside the aggregate compute cost of parallel execution.
- Audit claimed optimization gains before accepting a generated implementation.

## Core Capabilities

1. **Establish evidence and evaluation scope.** Inspect the versioned source and, when accessible, its methods, task definitions, and measurement procedures. Record whether evidence is abstract-only, methods-inspected, or independently reproduced. Keep synthetic models and realistic task results separate; do not generalize reported saturation or scaling behavior to other systems without measurements.

2. **Freeze a reproducible task baseline.** Record task ID, initial code hash, environment and dependency versions, hardware, objective direction and units, correctness constraints, evaluation inputs, seeds, and harness version. Re-run the initial implementation to establish correctness and measurement variability. Keep the scorer and held-out verification inputs outside the optimizer's writable scope. If no executable task is supplied, produce a protocol with explicit missing inputs instead of inventing measurements.

3. **Fix budgets before comparing systems.** Specify per-condition aggregate compute, elapsed-time cutoff, repetition count, and a common target quality before execution. Account for every agent, coordinator, communication call, failed proposal, evaluator invocation, and retry. Log tokens, model calls, execution time, and monetary cost separately when available; do not equate tokens across different models with identical compute. Use a declared resource proxy if direct compute is unavailable, and disclose that limitation. Apply equal tuning allowances to all conditions and include or separately report tuning costs.

4. **Separate learning, sampling, and collaboration.** Use the following comparison matrix with matched task instances, model settings, seed sets, and aggregate budgets. Any omitted condition limits the corresponding conclusion.

   | Condition | Purpose |
   | --- | --- |
   | Initial implementation | Establish correctness and objective baseline. |
   | Single agent retaining history | Measure iterative improvement with accumulated context. |
   | Single agent with history reset | Estimate independent sampling gains from the same starting state. |
   | Independent parallel agents | Measure parallel search without communication. |
   | Collaborating parallel agents | Measure the incremental effect of sharing ideas or artifacts. |

   Define history precisely: retained code, feedback, memory, and conversation. Reset all declared state in the reset condition. Match initialization across parallel conditions; otherwise record the confound. Compare collaboration with independent parallel search at the same agent count, and compare both with the tuned single-agent baseline. Ablate communication topology, sharing frequency, and agent strategy one factor at a time when the available budget permits; an agent evaluation request alone does not authorize launching a paid multiagent campaign.

5. **Verify improvements independently.** Evaluate candidates in an isolated execution environment with resource limits. Require functional tests and task constraints to pass before assigning optimization credit. Use a verifier outside the proposing agent's control, with fresh executions and held-out cases for selected finalists. Re-measure noisy performance under comparable hardware and load; reject scorer edits, input leakage, or functionality loss. Preserve failed candidates and their incurred costs in the ledger. If independent verification cannot run, mark scores provisional and withhold a verified-win claim.

6. **Measure continual improvement without overclaiming learning.** Log best valid score against cumulative compute and elapsed time, plus proposal-level outcomes and lineage. Compare retained-history and reset trajectories at common budget checkpoints; report paired differences across repeated runs. A rising best-so-far curve alone also occurs under independent sampling and is insufficient evidence of continual learning. Identify any apparent plateau using a declared window and tolerance, and label saturation or an extreme-value explanation as a hypothesis unless supported by the relevant controls. Distinguish context-based adaptation from model-weight updates.

7. **Measure idea diversity transparently.** Assign proposals to solution families using a documented representation and clustering rule, such as algorithmic mechanism plus normalized code structure. Cosmetic edits must not create new families. Record family labels, lineage, duplicates, and uncertain assignments; inspect a sample of cluster assignments independently. For a fixed proposal window, report family count, largest-family share, and entropy `H = -sum(p_i * ln(p_i))`, where `p_i` is the fraction assigned to family `i`. Optionally report effective family count `exp(H)`. Empty windows have undefined metrics, not zero diversity. Compare equal-sized windows, disclose sample size, and distinguish all-proposal diversity from valid-solution diversity. Declining diversity is an observation, not proof that collaboration caused collapse.

8. **Quantify acceleration and resource efficiency.** For a predeclared target quality `q`, measure elapsed time `T_n(q)` and aggregate resource usage `C_n(q)` for `n` agents, including overhead. Report acceleration `S_n = T_1(q) / T_n(q)`, cost multiplier `R_n = C_n(q) / C_1(q)`, and relative compute efficiency `E_n = C_1(q) / C_n(q)` only when both conditions reach the target with valid measurements. A missed target is censored at the cutoff; do not substitute the cutoff as an observed time-to-target. Report target attainment rates alongside conditional ratios. Keep equal-budget final quality and equal-quality time-to-target comparisons distinct. Explore power-law fits only with sufficient agent-count measurements and uncertainty estimates; do not assume the source's scaling applies.

9. **Deliver a bounded, auditable evaluation.** Complete protocol construction and existing-log analysis, or a small authorized smoke evaluation, within 15 minutes. Reserve time to summarize evidence and stop new runs before the deadline; do not silently extend budgets to finish a campaign. Report per-run values and distributions across independent repetitions, using paired comparisons where appropriate. Bootstrap across independent runs rather than dependent proposals when sufficient runs exist. With one run, provide descriptive results without inferential confidence claims. Missing controls, failed verification, and incomplete experiments must remain visible.

## Inputs / Outputs

**Inputs**

- Task implementation or repository revision, executable evaluation command, objective, correctness criteria, and baseline artifacts.
- Agent/model configuration, prompts, memory behavior, proposed agent counts, communication rules, and available execution permissions.
- Aggregate resource and wall-clock limits, target quality, seeds, repeat count, and tuning allowances.
- Existing event logs and candidate artifacts when evaluating completed runs; source methods or accessible links when reproduction is requested.

**Outputs**

- A reproducibility manifest containing task and harness hashes, environment, model settings, seeds, budgets, controls, and evidence status.
- An event ledger containing run/condition/agent identifiers, proposal and parent identifiers, timestamps, cumulative resources, code hash, family label, correctness status, raw objective, and verification status.
- A comparison table with final valid quality at matched budgets, target attainment, time and cost to target, acceleration, efficiency, diversity metrics, repetition counts, and uncertainty or its absence.
- A concise interpretation separating retained-history effects, independent search effects, and incremental collaboration effects, with links or identifiers for supporting artifacts.
- A completion status: `verified evaluation`, `provisional analysis`, `protocol only`, or `blocked`, with missing inputs and the next bounded experiment. A valid 15-minute deliverable may be a protocol or provisional analysis; it is not automatically a completed empirical study.

**Acceptance checks**

- Every claimed improvement traces to a candidate, immutable baseline, recorded budget, and independent verification result.
- Comparisons use compatible objectives, resource accounting, and task instances; unavailable measurements are marked missing rather than filled with estimates presented as facts.
- Learning and collaboration claims identify their controls, diversity metrics identify their clustering rules, and speedup claims include resource cost and target attainment.
- Preliminary source claims and local measurements are clearly distinguished. No fabricated benchmark, accuracy figure, replication claim, or universal scaling conclusion appears in the report.

## References

- [On the science of autonomous research and discovery I, arXiv:2612.15488v1](http://arxiv.org/abs/2612.15488v1), submitted December 9, 2026. Source finding for the three evaluation axes; inspect the full methods before claiming methodological replication.
