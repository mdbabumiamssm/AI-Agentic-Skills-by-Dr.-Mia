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
name: 'agentopt-cost-quality-optimization'
description: 'Evaluate complete model assignments across agent roles with AgentOpt, compare quality and deployment cost under a search budget, and validate Pareto candidates on held-out tasks.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# AgentOpt Cost and Quality Optimization

## Overview

AgentOpt supports framework-independent evaluation of complete role-to-model assignments, tracking usage, cost, and latency. Its v0.2 report introduces Cost-Coupled Gittins (CC-Gittins) for quality–deployment-cost Pareto recommendations, using the relationship between evaluation and deployment costs to allocate evaluations. This skill turns those recommendations into a reproducible selection workflow with representative tasks, explicit budgets, and held-out validation.

## When to Use This Skill

- Choose models for multiple roles in an existing agent workflow.
- Reduce deployment spending while maintaining a specified task-quality floor.
- Compare quality–cost tradeoffs when exhaustive assignment evaluation is too expensive.
- Reassess a configuration after changes to models, pricing, prompts, or workload composition.
- Validate whether a search recommendation remains useful on unseen tasks.

## Core Capabilities

1. **Define the decision and freeze the workflow.**
   Record each role, its compatible candidate models, and the current production or reference assignment. Keep prompts, tools, retrieval settings, retry policy, and decoding settings fixed across candidates. Evaluate complete assignments; a model's standalone score does not establish its value in a particular role. Remove combinations that cannot satisfy tool, context, or output requirements before estimating the search space.

2. **Build representative evaluation splits.**
   Sample tasks across the intended workload's difficulty, input length, and required capabilities. Separate search tasks from held-out validation tasks before optimization, keeping related examples together to prevent leakage. Define a final-output scoring rubric, score direction, aggregation weights, and treatment of failures in advance. If using a model judge, freeze its version and rubric and account for its expense separately.

3. **Verify the package before execution.**
   Follow the source report's code link to establish the official repository, then inspect documentation and installed interfaces for the exact release or commit in use. Confirm workflow construction, evaluation callback signature, score range, pricing configuration, multi-objective selection, and result export. Do not infer install commands, imports, or parameter names from similarly named packages. This skill deliberately supplies no executable package example; if interfaces cannot be verified, return a scoped evaluation plan or analyze existing records without claiming an AgentOpt run occurred.

4. **Separate budgets and instrument complete runs.**
   Set a total search-spend allowance, reserve for held-out validation, deployment cost ceiling per query, quality floor, and any latency constraint. Record assignment ID, task ID, split, seed, model versions, token counts, pricing date and units, score, errors, retries, cache status, and end-to-end elapsed time. Include all workflow calls in deployment estimates; report judge and search overhead separately. Unknown usage or prices must remain unknown rather than becoming zero. Record API-call latency separately from workflow latency, especially with concurrency.

5. **Run a bounded multi-objective search.**
   The report describes CC-Gittins as alternating quality-seeking and cost-seeking controllers that share observations and incorporate expected evaluation expense. It uses conservative quality and cost estimates for partially evaluated assignments. Use the verified implementation rather than reconstructing an index from this description. Confirm warm-up fits the evaluation allowance before starting. The reported dollar cap is soft, so reserve headroom for in-flight work and enforce any strict spending requirement outside the selector. Record stop reason, cumulative spending, coverage, and pending work; exhausted warm-up may yield no recommendation.

6. **Inspect the estimated frontier and select candidates.**
   For quality to maximize and deployment cost to minimize, A dominates B when A has at least equal quality and no greater cost, with one strict improvement. Distinguish observed means from conservative estimates and identify which values define the reported frontier. Retain several feasible tradeoffs plus the baseline for validation. Apply latency as a separately declared constraint; do not describe it as a third CC-Gittins objective. If no candidate meets the limits, report infeasibility under the current evidence instead of silently relaxing requirements.

7. **Validate and issue a reproducible recommendation.**
   Compare the shortlist and baseline on the same held-out tasks using the frozen rubric. Report sample counts, quality differences, uncertainty where supportable, mean deployment cost, latency distribution, and failure rate. Declare whether cached responses were reused; cached replay cannot establish fresh stochastic variability or live latency. Select the highest-quality validated feasible assignment using a predeclared tie-breaker, such as lower cost. Do not repeatedly tune on the held-out split; further tuning requires a fresh final validation set. Return the complete role mapping and evidence without changing production routing.

8. **Finish within the time box with an honest status.**
   Target a 15-minute bounded evaluation or analysis of existing measurements. Allocate time for input checks, a small search, validation, and reporting; do not start work that cannot fit the remaining budget and deadline. If insufficient evidence is available, deliver partial observations and an explicit unvalidated status with the next required evaluation. A valid partial report is not a successful deployment recommendation or proof of a global frontier.

## Inputs / Outputs

**Inputs**

- Fixed runnable workflow, role definitions, candidate model identifiers, baseline assignment, and compatible provider access.
- Representative search and held-out tasks with references or a scoring rubric.
- Search budget, validation reserve, deployment ceiling, quality floor, and latency requirements.
- Verified package version, current model prices, concurrency and caching policy, and existing evaluation records if available.

**Outputs**

- Run manifest documenting workflow settings, dataset splits, scoring, versions, prices, seeds, and stopping conditions.
- Evaluation ledger with assignment/task observations, usage, cost provenance, latency, failures, and cumulative search spend.
- Estimated Pareto table containing complete role mappings, quality and cost estimates, uncertainty method, sample coverage, and feasibility flags.
- Held-out comparison against the baseline and a selected feasible mapping, or an explicit no-feasible-candidate / insufficient-evidence result.

**Acceptance criteria:** Every recommendation traces to measured observations; search spending and recurring deployment cost use distinct fields; missing measurements are labeled; held-out evidence is separate from search scores. Do not claim frontier precision or recall without an exhaustive empirical reference, or treat the report's offline replay results as guaranteed performance on a new workload.

## References

- [AgentOpt v0.2 Technical Report: Cost-Efficient Multi-Objective Client-Side Optimization for LLM Agent Systems](http://arxiv.org/abs/2612.17228v1) — source finding and reported method.
- [Versioned full report](https://arxiv.org/html/2612.17228v1) — Sections 2–3 describe integration and search behavior; follow its Code link to verify current package interfaces before execution.
