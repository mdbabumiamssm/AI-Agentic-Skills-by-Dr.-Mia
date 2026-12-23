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
name: 'rag-failure-attribution-and-cost-evaluation'
description: 'Compare RAG over raw documents and compiled knowledge bases by measuring reference-claim recall, tracing each missing claim to its first failing stage, and estimating break-even query volume across refresh schedules.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# RAG Failure Attribution and Cost Evaluation

## Overview

Evaluate retrieval-augmented generation (RAG) on the same questions using raw documents and a knowledge base compiled from those documents. Trace missing facts through both pipelines to distinguish gaps in the sources from losses during compilation, retrieval, or answer generation. Compare query savings with the cost of building and refreshing each system at the expected workload.

## When to Use This Skill

- Decide whether to replace raw-document retrieval with an agent-compiled wiki or topic index.
- Diagnose why an answer omits a reference fact even though a source appears to contain it.
- Check how corpus growth, compiler input limits, or multi-hop questions affect evidence coverage.
- Estimate how much query traffic justifies compilation under different update schedules.

## Core Capabilities

1. **Set up a paired comparison.** Freeze a versioned source snapshot for each corpus size. Build or identify both representations from that snapshot and record document IDs, page revisions, and source-to-page links. Keep evaluation questions and reference answers out of the build. Use the same questions, answer model, prompt, decoding settings, tool permissions, and context and search budgets in both runs. Record any unavoidable differences.

2. **Define the scoring unit.** Before inspecting system answers, split each reference answer into distinct, independently checkable claims with stable IDs. Retain qualifiers such as dates, units, scope, and negation. For a multi-hop claim, identify the evidence needed for each link and the inference connecting them. Freeze the claim list and judging rubric for both runs.

3. **Capture the evidence path.** For each question and system, retain the answer, ranked hits or file reads, and the exact passages visible to the answer model after filtering and truncation. Record compiler input coverage, skipped documents, token limits, and build logs where available. Keep stable passage locators so another reviewer can replay each judgment.

4. **Score reference-claim recall.** Credit a claim once if the answer entails it, including faithful paraphrases. Give no credit for partial, contradicted, or omitted claims. Flag credited claims lacking supporting context separately for grounding review. Record the judge version and adjudicate ambiguous matches without revealing the system label.

   - Compute question recall as `credited claims / reference claims`. Flag questions with no reference claims and exclude them from both arms.
   - Report the mean question recall for each arm and the mean paired difference `compiled − raw` on the same question IDs. Show question and claim counts, incomplete pairs, and results by corpus size and hop count.
   - For uncertainty estimates, resample whole question pairs together within each comparison. Record the seed, resample count, and interval level. Keep repeated runs of a question together.

5. **Assign each missed claim to its first failing stage.** Check the following stages in order. Advance only when the current evidence supports the full claim, allowing alternative valid evidence paths. For multi-hop claims, the available passages must jointly support every required link. Stop at the first verified loss.

   | Stage | Decision rule |
   | --- | --- |
   | Sources | The frozen raw corpus lacks sufficient evidence for the reference claim. Flag the reference for review and retain it in the primary denominator. |
   | Compilation | The sources support the claim, but the compiled collection omits or distorts essential evidence. Skip this stage for raw retrieval. |
   | Retrieval | The collection supports the claim, but the context delivered to the answer model lacks sufficient evidence. Include losses from indexing, ranking, filtering, or context truncation. |
   | Answer generation | The delivered context supports the claim, but the answer omits or misstates it. |

   Check the full relevant collection independently of the query trace before declaring evidence absent. A failed top-k search alone cannot establish a source or compilation loss. If an earlier stage cannot be verified, record `unresolved` and the missing evidence. Cite passage IDs or document the scope of the absence check. Count each miss once and verify that stage counts plus unresolved misses equal total misses for each arm.

6. **Measure lifecycle cost.** Use one currency, price date, and planning horizon. For each arm, measure initial build cost `B` including compilation where applicable, embedding, and indexing. Record the cost of each subsequent full or incremental refresh, including reindexing. Sum these with the initial build and any fixed hosting costs to get `F`. Exclude the initial build from the refresh count.

   Compute mean cost per query `q` across the target query mix, including retrieval, reranking, tool calls, model input and output, and retries. Keep token counts by model and billing category separate from money. Report evaluation-only judge costs separately. Mark missing prices as unknown and retain symbolic costs where needed.

7. **Find the economic threshold.** For each corpus size and refresh schedule, compare `total(N) = F + N × q` for both systems over the same horizon. Define `D = F_compiled − F_raw` and `S = q_raw − q_compiled`. Compilation costs no more when `N × S ≥ D`.

   - If `S > 0`, the smallest qualifying query count is `max(0, ceil(D / S))`.
   - If `S = 0`, compilation costs no more at every volume when `D ≤ 0` and at no volume otherwise.
   - If `S < 0`, compilation costs no more only through `floor(D / S)` queries when `D ≤ 0`. If `D > 0`, raw retrieval always costs less.

   Recompute the threshold when refresh frequency, changed-document share, or query mix changes. Use measured build costs at each size and label extrapolations. State whether projected traffic meets the cost condition and whether recall meets the user's quality requirement. If no quality threshold is supplied, present the trade-off without assuming an acceptable loss.

## Inputs / Outputs

**Inputs**

- Versioned raw corpus, corresponding compiled pages or build configuration, and index settings for both arms.
- Question IDs, reference answers or atomic claims, available evidence locators, and hop labels where known.
- Paired answers and execution traces or access to run both pipelines with recorded configurations.
- Build, refresh, and query usage records, unit prices, planning horizon, expected query volume and mix, refresh scenarios, and any recall requirement.

**Outputs**

- **Run manifest** with snapshot and configuration IDs, model versions, prompts, budgets, seeds, scoring rules, and exclusions.
- **Claim ledger** with one row per system, run, question, and claim. Include the verdict, answer span, source and page locators, visible context IDs, first failing stage or unresolved status, and supporting rationale.
- **Comparison report** with paired recall differences, stage counts and shares of misses, representative evidence traces, and the largest verified source of loss. Show build, refresh, per-query, and total costs alongside break-even volumes for each scenario. Identify which stage to improve first and what evidence would change the deployment decision.

## References

- [RAG over Compiled LLM-Wikis vs. Raw Documents: Per-Stage Failure Attribution and Cost-Scaling](http://arxiv.org/abs/2612.35420v1)
