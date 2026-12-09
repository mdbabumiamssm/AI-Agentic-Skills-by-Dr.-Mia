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
name: 'computer-use-action-preference-evaluation'
description: 'Evaluate computer-use action preferences using teacher continuation comparisons, observation-only student inputs, task-success checks, and inference-cost accounting.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Computer-Use Action Preference Evaluation

## Overview

Build a research evaluation for Action Decision Models (ADMs), which learn reusable action preferences from a teacher with privileged lookahead while selecting actions from current observations and interaction history at inference. This skill turns that finding into a bounded audit or pilot protocol covering supervision, information leakage, task completion, and compute cost. Treat the preprint findings as preliminary; this workflow does not promise to reproduce training or benchmark results within 15 minutes.

## When to Use This Skill

- Compare plausible computer-use actions by their downstream task progress.
- Design teacher labels from short candidate continuations and train a student without future observations.
- Audit whether an action selector improves end-to-end success under matched budgets.
- Compare decoder-based selectors with compact heads while accounting for the complete inference system.
- Assess reuse of preference data for offline actor learning or online reinforcement learning.

## Core Capabilities

1. **Verify provenance and implementation readiness.** Read the versioned source and follow its implementation links. Record retrieval date, repository accessibility, commit, license, checkpoints, dependencies, and documented evaluation entry points before giving executable examples. At authoring, the arXiv abstract and HTML were accessible; the HTML linked the repository in References, but direct repository retrieval failed, so runnable implementation availability remains unverified. A linked repository is not proof that code or weights are available. If verification fails, produce a protocol or analyze supplied traces without inventing commands, APIs, or results.

2. **Define a bounded experiment.** Record the task goal, environment version, browser mode, actor/checkpoint, observation format, candidate count, continuation horizon, seeds, and per-task action/time budgets. Use existing authorized sandbox episodes or recorded traces for a pilot. Allocate roughly 3 minutes to source/input checks, 7 to trace comparison or a small ready-to-run pilot, and 5 to reporting. Stop at the time budget and mark unfinished work explicitly; full training and benchmark replication require separate runs.

3. **Compare continuations fairly.** Generate competing actions at the same decision point and branch from equivalent restored states. Apply the same continuation policy, horizon, timeout, and resource limits to each candidate; record state hashes or restoration evidence. Define whether the horizon counts the candidate action itself. Keep live external side effects out of speculative branches: use replay, isolated environments, or already authorized reversible operations. If comparable state restoration is unavailable, report that limitation instead of treating sequential executions as controlled comparisons.

4. **Build auditable preference labels.** Give the teacher the task, current context, candidates, and their short continuations. Ask it to compare concrete evidence of goal completion, prerequisite satisfaction, errors, and recoverability. Record preferred candidate, evidence references, teacher version, and uncertainty. Allow ties, equivalent actions, and insufficient-evidence labels as evaluation design choices; do not force a winner from truncated or failed rollouts. Separate infrastructure failures from valid task failures. Keep the labeling rubric fixed and check a sample with candidate ordering reversed to expose position bias.

5. **Enforce observation-only student inputs.** The student may receive the task, current observation, interaction history available at that moment, and candidate actions. Store future screenshots, continuation actions, teacher rationales revealing outcomes, terminal rewards, and evaluator state separately from student features. Retain the preference label only as a training target. Audit serialized inputs, not just field names. Split by task or episode before constructing pairs, keeping related branches together; reserve separate continuation evidence when evaluating teacher labels to avoid circular scoring.

6. **Evaluate selection and task success separately.** Measure held-out preference agreement on eligible labeled comparisons and report tie/abstention coverage. Then compare full episodes using the actor alone, a matched candidate-selection baseline, and the student selector. Hold candidate generation and environment settings constant wherever possible, and report both matched-candidate and matched-compute comparisons if their budgets differ. Use the benchmark's documented success evaluator when available; otherwise define an explicit goal check before execution. Report successes/attempted tasks, sample size, exclusions, uncertainty, and absolute percentage-point changes; distinguish relative percentage gains. Do not substitute teacher agreement or plausibility for completed tasks. Report browser modes separately and disclose benchmark aggregation weights.

7. **Account for total inference cost.** Record actor candidate-generation calls and tokens, selector calls and tokens, observation/vision encoding, shared feature extraction, environment interactions, wall time, hardware, precision, batching, and cache assumptions. Separate teacher rollout/labeling and training costs from deployment inference costs. Report per-decision, per-attempted-task, and aggregate cost per successful task; if no task succeeds, the last metric is undefined. Distinguish measured FLOPs from estimates with stated formulas and assumptions; parameter counts alone are not FLOPs. A compact head comparison must include the backbone that supplies its features. Pair quality and cost in the same result row rather than presenting a cheaper selector as automatically better.

8. **Plan actor improvement and state limits.** For offline learning, preserve chosen/rejected action provenance and compare against the same initial actor with matched training resources. For online learning, compare preference-augmented learning with an outcome-only baseline under matched interaction budgets and a fixed terminal-success evaluator. Freeze evaluation tasks and check for reward exploitation or repetitive behavior. Treat these as follow-on experiments unless trained checkpoints and evaluation logs are already supplied. A pilot can establish feasibility and missing prerequisites, not validate broad performance claims.

## Inputs / Outputs

**Inputs**

- Task instructions and allowed environment scope; observations and interaction histories at decision points.
- Candidate actions with stable IDs; comparable continuation traces or a verified sandbox capable of restoring the starting state.
- Teacher configuration, preference rubric, student input schema, and any model/checkpoint or implementation references.
- Episode success labels or a documented evaluator; timing, token, model-call, and compute logs when available.
- Evaluation budget, split definitions, seeds, and baseline configurations. Mark missing inputs rather than synthesizing observations.

**Outputs**

- A concise evaluation report with status: protocol only, trace audit, or executed pilot; include source and implementation verification status.
- A preference ledger containing task/episode/state IDs, candidate IDs, continuation evidence references, preference or abstention, teacher version, and split assignment. Keep privileged evidence outside student input records.
- A leakage audit identifying allowed features, excluded future evidence, split checks, and any contamination found.
- A comparison table containing configuration, browser mode, attempted tasks, successes, success rate and uncertainty, preference agreement/coverage, latency, calls/tokens, and measured or estimated FLOPs. Use “not measured” for unavailable metrics.
- A decision with evidence: proceed to a larger evaluation, revise supervision, or resolve a specific blocker. State what remains untested and the next bounded experiment.

**Completion criteria:** Within 15 minutes, deliver the report with explicit execution status, traceable evidence or named missing inputs, a student-information boundary, a fair task-success comparison plan or measured results, and complete cost categories. A protocol-only result is valid when prerequisites are absent, but must not be described as a successful reproduction. Keep published claims separate from pilot measurements; verify exact numerical definitions in the source tables before quoting gains. Empty supplied skill inventories leave overlap unassessed.

## References

- [Action Decision Models for Computer Use, arXiv:2612.11711v1](http://arxiv.org/abs/2612.11711v1), submitted December 7, 2026. Primary supplied finding; preliminary research evidence.
- [Versioned paper HTML](https://arxiv.org/html/2612.11711v1). Source for method and implementation-link discovery; workflow safeguards and reporting criteria above are proposed evaluation practice.
- [Paper-linked implementation repository](https://github.com/RAIVNLab/action-decision-models). Repository contents and runnable release availability were not verified during authoring; recheck before using executable examples.
