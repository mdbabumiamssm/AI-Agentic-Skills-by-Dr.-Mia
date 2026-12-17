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
name: 'biomedical-agent-memory-validation'
description: 'Record biomedical analysis decisions in external memory, revise them as delayed evidence arrives, and test whether a fixed agent improves on held-out projects with memory enabled.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Biomedical Agent Memory and Continual Validation

## Overview

Distill a biomedical agent’s analytical decisions into reusable methods linked to the evidence available at the time. Keep observations provisional until independent checks support them, so delayed feedback can change what the agent retrieves. Measure the benefit of memory by comparing the same fixed model with and without access to those methods.

## When to Use This Skill

- A project ends before independent results or expert review arrive.
- An agent wants to reuse a method across cohorts, assays, or research projects.
- New evidence challenges a stored decision or narrows its scope.
- A team needs to test whether accumulated experience improves performance on unseen tasks.

## Core Capabilities

1. **Record the decision before feedback.** Assign a stable ID, version, timestamp, and project ID. Capture the question, data version, alternatives, chosen method, rationale, and observed result. Link each claim to a specific run and artifact location. Separate evidence available at decision time from later review.

2. **Extract a scoped method.** State when to apply the method, what to check, and when to stop. Store the study-specific finding separately. For example, retain the instruction to check whether repeated samples share a donor before splitting data. Keep the original cohort’s outcome out of the reusable instruction. Use approved artifact references and omit patient identifiers.

3. **Assign status and confidence.** Start each claim as **provisional**. Record confidence as low, moderate, or high with a reason covering evidence quality, independence, and uncertainty. Specify the next test, its acceptance criterion, and the event that should trigger review. Missing feedback leaves the question open. Repeated retrieval and agent agreement add no independent evidence.

4. **Reassess when evidence arrives.** Append the evidence date, source, relationship to the original data, result, and reason for any change. A same-data rerun checks reproducibility. Mark a claim **independently validated** only when a separate test meets the prespecified criterion and its independence is documented. Validate methods on new tasks and findings on independent data appropriate to the claim. Limit validation to the tested scope.

5. **Resolve conflicts and control reuse.** Mark a contradicted claim **disputed** and suspend automatic reuse. Check cohort overlap, endpoint definitions, preprocessing, and analysis versions. If a narrower rule is justified, issue a linked provisional revision. Mark invalid or superseded versions **retired** and preserve their history. Flag downstream decisions that used affected versions. Retrieve only in-scope validated entries by default and label any exploratory use of provisional entries.

6. **Freeze and audit the evaluation.** Before scoring, separate practice and held-out projects, freeze the memory snapshot, and define the metric, direction of improvement, failure handling, and decision rule. Check task text, solution artifacts, dataset lineage, and permitted donor or cohort overlap records for duplicates, near-duplicates, and shared sources. Inspect retrieval logs for answer leakage. Quarantine contaminated or unresolved cases and report their counts and reasons. Keep held-out feedback out of memory until evaluation closes. Once used for revision, those tasks become practice material.

7. **Run a paired comparison.** Run each eligible task in isolated sessions with the frozen memory enabled and with retrieval disabled and prior context cleared. Match model version, base instructions, inputs, tools, budgets, and seeds where supported. Log retrieved entry versions and verify the baseline received none. Use the same scoring procedure for both arms. For expert review, conceal the arm and randomize presentation order.

8. **Assess improvement across projects.** Report both scores and the paired difference per task, oriented so positive favors memory. Summarize differences by project, include failures and regressions, and state how projects were weighted. Estimate uncertainty across independent projects when feasible. Report an inconclusive result if evidence is insufficient or the comparison is compromised. To assess continual improvement, compare successive frozen snapshots against the same baseline on fresh, untouched projects.

## Inputs / Outputs

### Inputs

- Analysis logs, decision timestamps, versioned data and code references, and any existing memory snapshot.
- Available follow-up evidence, validation criteria, and records establishing whether data sources are independent.
- For evaluation, a project and task split, overlap records, fixed agent configuration, scoring rubric, and paired runs or access to execute them.

### Outputs

- **Memory ledger** with one record per claim version, its scope, evidence links, status, confidence rationale, review trigger, and predecessor.
- **Review log** with evidence received, status transitions, disputed or retired entries, and downstream analyses requiring review.
- **Reproducibility record** with run IDs, data and split fingerprints, code revision, environment and tool versions, model settings, prompts, seeds, budgets, memory snapshot, retrieval log, and scoring version.
- **Evaluation report** with eligibility and contamination decisions, paired scores, project summaries, uncertainty, limitations, and the decision under the predefined rule.

Within 15 minutes, return the records supported by available evidence. Check that every active claim has a traceable source and every reported comparison has both arms. Mark unfinished checks as pending, identify the missing evidence or run, and withhold conclusions that depend on it.

## References

- [Memory-Enabled AI Agents Achieve Continual Improvement in Biomedical Science](http://arxiv.org/abs/2612.24873v1) (arXiv:2612.24873v1).
