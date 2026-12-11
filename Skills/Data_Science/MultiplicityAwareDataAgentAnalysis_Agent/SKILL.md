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
name: 'multiplicity-aware-data-agent-analysis'
description: 'Audit SQL subgroup searches with a complete hypothesis ledger, separate exploration from confirmation, and report multiplicity-adjusted evidence without suppressing valid discoveries.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Multiplicity-Aware Data Agent Analysis

## Overview

Use this skill to make subgroup discovery auditable by recording the full search and separating exploratory signals from confirmatory evidence. The source finding identifies both forgotten multiplicity and excessive caution; this workflow supports useful discoveries while making statistical assumptions and unresolved uncertainty explicit.

## When to Use This Skill

- A SQL-enabled agent searches many customer segments, scientific cohorts, or biomedical subgroups and selects striking results.
- Analysis repeatedly changes outcomes, cutoffs, interactions, time windows, or comparison groups after inspecting results.
- Ranked aggregates, filtered results, or truncated previews conceal how many candidate comparisons were evaluated.
- A report needs an audit of its hypothesis family, adjustment method, or claimed SignalGuard certification.

## Core Capabilities

1. **Define the analysis contract before testing.** Record the question, data snapshot, observational unit, outcome, comparator, effect scale, direction, eligible population, planned stratifiers, and practically meaningful effect threshold. Specify the hypothesis family, error criterion (FDR or family-wise error), level, and stopping rule. Label plans formed after viewing outcomes as exploratory; never retrospectively call them preregistered. Reserve independent confirmation data where available.

2. **Maintain a complete hypothesis ledger.** Register every evaluated comparison, including candidates removed by outcome-dependent HAVING, ranking, LIMIT, or display truncation. Count hypotheses rather than SQL statements or displayed rows. Use read-only instrumentation or equivalent untruncated aggregate queries on the same snapshot to recover candidates; preserve original semantics and access constraints. Log purely descriptive queries separately, and register comparisons inferred from their results when they drive selection.

   Each ledger entry must contain:
   - Session, query, and hypothesis identifiers; timestamp; snapshot; query text or reproducible reference.
   - Canonical subgroup predicate, outcome, comparator, direction, analysis window, adjustment variables, test specification, and family identifier.
   - Evaluation status, whether displayed, sample/event counts, effect estimate and units, uncertainty interval, raw p-value, and test diagnostics.
   - Adjustment method, family size, adjusted p-value, decision threshold, practical-effect check, and current verdict with reason.

   Canonicalize exact repeated hypotheses on identical data and specifications, retaining every query occurrence but counting the hypothesis once. Changed outcomes, cutoffs, comparators, or specifications create new entries. Preserve failed or non-estimable evaluations with reasons; never substitute zero p-values or silently discard them. If coverage cannot be established, report the observed count as a lower bound and withhold claims requiring complete accounting.

3. **Compute evidence for the intended estimand.** Use appropriate stratified or adjusted comparisons to address known composition differences. Check repeated observations, clustering, missingness, sparse strata, overlap, and model assumptions before accepting p-values. Choose covariates from the scientific question and design, avoiding outcome-driven adjustment choices. Record all tried specifications. Report observational differences as associations unless the design supports causal interpretation; label ordinary intervals as pointwise rather than simultaneous or selection-adjusted.

4. **Apply a justified multiplicity procedure.** Freeze a defined family before batch correction and use all its valid tests, including unreported results. For independent tests or appropriate positive dependence, apply ordinary Benjamini-Hochberg with the actual family size: sort p-values, find the largest rank k with p(k) <= k * alpha / m, and reject through k. Compute adjusted values with the reverse cumulative minimum of m * p(j) / j, capped at one. For arbitrary dependence and valid marginal p-values, consider Benjamini-Yekutieli for FDR or Holm for family-wise error; document the choice before inspecting survivors.

   Batch corrections alone do not repair adaptively selected, invalid p-values or repeated peeking. Use an untouched confirmation set, an applicable selective-inference method, or a sequential procedure whose assumptions and sampling design hold. If none is available, label adjusted exploration results as exploratory and avoid claiming nominal error control. Never reset the ledger or divide families after seeing results to reduce the penalty; never invent a larger search budget merely to appear cautious.

5. **Inspect SignalGuard before adopting its gate.** Read the versioned paper, implementation, and linked preregistrations; record the exact revision and whether it matches the evaluated stratified harness. The paper distinguishes that harness from an earlier unstratified library/MCP gate. Its effective-test-count substitution in BH and per-estimate shrinkage are heuristics, not a formal adaptive FDR guarantee. Membership correlation does not automatically establish the required dependence properties of test statistics. Treat any such verdict as an experimental gate decision, not statistical certification.

   Review preregistered endpoints, exclusions, deviations, null failures, signal recovery, and prompt/statistics differences between arms. The frontier-model results did not establish added benefit from session accounting; the local-model comparison also differed in prompt. Do not transfer synthetic-credit thresholds or performance claims to a new domain. Before operational adoption, compare against ordinary correction on a fixed family using representative null and planted-signal simulations, preserving the actual adaptive search and confounding structure. Report both false discoveries and missed signals.

6. **Finalize and confirm without suppressing discoveries.** Recompute batch decisions across the final family after exploration ends; keep earlier verdicts as history. Freeze selected hypotheses and the confirmation procedure before opening held-out outcomes, adjust across the confirmation family, and record all confirmation results. Do not reuse confirmation data for further search while retaining an untouched-holdout claim. Report every result meeting the prespecified statistical and practical criteria, consolidating equivalent subgroup descriptions transparently. Keep promising but unconfirmed findings in a clearly labeled exploratory list. When nothing passes, state that no finding met the criteria, rather than claiming no effects exist; discuss precision and detectable effects where estimable.

7. **Deliver an auditable result within the time budget.** Use the first few minutes to establish scope and inspect existing query history, the middle portion to reconcile the ledger and compute supported adjustments, and the remaining time to check decisions and produce the report. Large searches or missing instrumentation may exceed 15 minutes: return an explicit partial audit with unresolved coverage and next steps instead of a fabricated completion or certification. Before finishing, reconcile evaluated, unique, displayed, non-estimable, and reported counts; verify that every reported finding links to its final ledger verdict.

## Inputs / Outputs

**Inputs:** Authorized read-only warehouse access or exported aggregates; schema and metric definitions; data snapshot and query history; outcome and subgroup definitions; sampling/design information; adjustment variables; prior analysis plan; error-control and practical-effect thresholds; and, when available, untouched confirmation data. SignalGuard evaluation additionally requires a versioned implementation and its preregistration artifacts. Request missing design choices when they change the inferential claim; otherwise record explicit assumptions.

**Outputs:**

- An analysis contract identifying exploratory and confirmatory families, assumptions, thresholds, and stopping rules.
- A machine-readable ledger or equivalent structured table covering every evaluated hypothesis and query occurrence, with coverage limitations.
- A findings table containing subgroup, comparator, sample size, effect and units, interval type, raw and adjusted evidence, method, family size, practical relevance, and confirmation status.
- A concise audit stating search breadth, retained discoveries, non-estimable tests, unsupported claims, and reproduction details; include SignalGuard revision and heuristic limitations if used.

**Completion criteria:** Each reported discovery maps to a reproducible comparison and final decision; hidden candidates are accounted for or explicitly unresolved; adjustment assumptions are stated; exploration is not presented as confirmation; and an empty discovery set is reported without implying proof of absence. The 15-minute target measures delivery of a valid bounded analysis or explicit partial audit, not a guaranteed scientific discovery.

## References

- [Multiplicity Amnesia and Paralysis in LLM Data Agents, arXiv:2612.15333v1](https://arxiv.org/abs/2612.15333v1) — source finding; consult Sections 2–3 and protocol appendices for gate assumptions and preregistered evaluations.
- [SignalGuard study repository](https://github.com/eldridzakis/signal-guard) — implementation, study artifacts, and preregistrations linked by the paper; pin the inspected revision before reproducing or adopting a method.
