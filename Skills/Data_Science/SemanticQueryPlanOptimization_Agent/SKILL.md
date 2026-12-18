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
name: 'semantic-query-plan-optimization'
description: 'Optimize mixed relational and LLM query plans under a fixed search budget by profiling operators, testing rewrites, and validating semantic equivalence, quality, latency, and total cost on held-out data.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Agent-Driven Semantic Query Plan Optimization

## Overview

Use RAPTOR’s iterative approach to improve queries that combine relational operations with LLM-powered maps, filters, joins, or aggregates. An early filter can reduce downstream comparisons or silently discard the only evidence for an answer. Measure the effect of each rewrite on the complete query and retain the original plan until a candidate passes held-out validation.

## When to Use This Skill

- A semantic query spends most of its time or budget on model calls, long contexts, or large sets of candidate pairs.
- Changing a prompt, model, or operator order improves one stage but degrades the final result.
- A recurring workload needs a defensible choice among plans with different quality, latency, and cost trade-offs.

## Core Capabilities

1. **Freeze a reproducible baseline.** Express the current plan as a tree or directed acyclic graph. Give each node an ID and record its operation, input IDs, required fields, output schema, predicates, and join or grouping keys. For semantic nodes, preserve the exact prompt, model version, decoding settings, and parser. Save the original plan, data snapshot ID, engine version, run settings, and replay command under a stable baseline ID. Derive candidates from copies.

2. **Set the decision rules and budget.** Define the intended result, exact invariants, task metric, allowed semantic differences, critical slices, and latency or cost limits before testing. Choose the objective and expected number of executions. Set a fixed search allowance in time, spend, or calls and reserve enough for final validation and reporting within 15 minutes. Charge profiling, agent reasoning, trials, retries, and evaluation against the allowance. Skip any trial that could consume the reserve.

3. **Profile representative inputs.** Split by independent unit before exploration. Keep related documents, duplicate records, and complete join or aggregation groups together. Seal the holdout. On the search split, cover typical and rare cases, long inputs, missing fields, and skewed keys. Run the baseline and record rows in and out, candidate pairs, token usage, failures, elapsed time, and cost per node. Trace missed answers back to the first node that lost evidence.

4. **Propose and test rewrites.** Use each profile to identify a bottleneck, predict the benefit, and name a likely semantic failure. Consider moving independent relational predicates earlier, trimming unused fields, combining compatible extractions, or routing uncertain cases to a stronger model. For example, blocking a semantic join by normalized company name reduces comparisons but can lose aliases. Check known matching pairs before trusting the reduction. Test promising combinations and isolate individual changes when results conflict.

5. **Compare complete plans.** Run candidates on the same search inputs with matched concurrency, cache policy, and retry limits. Measure end-to-end wall time, execution cost including failed calls and compute, and task quality against labels or a fixed rubric. Repeat paired runs when model variability could change the ranking. Record each plan’s parent, edits, results, and remaining budget. Keep plans for which no alternative is at least as good on all three measures and strictly better on one. Stop when no promising trial fits the budget.

6. **Account for optimization overhead.** Record one-time optimization spend `S` and elapsed time separately from per-run measurements. For `N` future executions, compare `S + N × candidate_cost` with `N × baseline_cost`. Count each evaluation run once in `S`. If the candidate is cheaper per run, report the break-even volume `ceil(S / (baseline_cost - candidate_cost))`. If volume is unknown, report the formula and avoid claiming net savings. Select and freeze one finalist using only search results and the stated objective.

7. **Validate semantic equivalence on the holdout.** Execute the frozen baseline and finalist on identical unseen cases. Compare schema, keys, multiplicities, null handling, grouping, and required ordering exactly. For semantic outputs, align results by stable IDs and judge disagreements against reference answers or the agreed rubric. Include omitted rows and spurious join pairs. Report paired quality differences, uncertainty, and critical slice failures alongside latency and cost. Recommend the finalist only if the evidence supports the declared tolerances and objective. If validation fails, is inconclusive, or cannot run, retain the baseline and state why. Use a fresh holdout for any subsequent tuning cycle.

## Inputs / Outputs

**Inputs**

- Query intent, executable baseline or engine-specific plan, versioned data, and available model and runtime settings.
- Evaluation labels or rubric, semantic tolerances, workload priorities, search limits, unit prices, and expected reuse if known.

**Outputs**

- Replayable baseline and candidate plans with versioned settings, split identifiers, and a change log.
- A comparison table with one row per plan and split, including sample size, quality, latency, per-run cost, failures, and budget consumed. Distinguish estimates from measurements.
- A decision report naming the selected plan, held-out discrepancies, optimization overhead, projected total cost, and baseline rollback command. Mark missing evidence explicitly and leave untested plans unvalidated.

## References

- [Agent-Driven Optimization for Semantic Query Plans](http://arxiv.org/abs/2612.26961v1), arXiv:2612.26961v1.
