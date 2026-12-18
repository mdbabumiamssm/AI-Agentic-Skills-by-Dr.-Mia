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
name: 'long-horizon-agent-memory-evaluation'
description: 'Evaluate long-horizon agent memory with late-bound counterfactual probes, matched resource budgets, and paired state-and-action scoring to distinguish availability, readout, and execution failures.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Long-Horizon Agent Memory Evaluation

## Overview

Evaluate whether an agent retains actionable state before it knows which future request will matter, using the CATCH counterfactual evaluation design. Separate missing retained information, failed readout, and incorrect state-to-action execution so that memory improvements address the observed bottleneck. The default deliverable is a verified evaluation contract and bounded smoke-test report; a full benchmark run requires a separately sized execution budget.

## When to Use This Skill

- Compare sliding windows, summaries, structured memory, retrieval, or hybrid context-management routes.
- Investigate agents that recall facts but choose an incorrect next action.
- Test whether memory selection benefits from accidental access to future queries or answers.
- Check robustness to a changed causal event, distant dependencies, or semantically indirect evidence.
- Establish a reproducible regression evaluation before changing an agent memory policy.

## Core Capabilities

1. **Verify artifacts and scoring before implementation.** Read the versioned paper and linked repository in References. Confirm the available trajectory, probe, gold-answer, adapter, and scorer artifacts; record revision identifiers and dataset hashes. Inspect the actual schemas, tokenizer, parser, retry policy, and scorer behavior before writing integration code. The repository documents a runner and reference scorer, but their presence does not establish that a local installation or full dataset is ready. If required artifacts cannot be verified, return a blocked verification report with the missing resources; do not invent download locations, commands, or benchmark results.

2. **Declare comparable access and budgets.** For each route, specify what survives commitment, whether raw history remains accessible, and which reads become legal after probe release. Group comparisons into pre-probe active context, post-probe raw-history retrieval, and hybrid memory. Match the downstream model, prompt, output schema, context ceiling, items, and generation settings within each comparison. Also record storage bytes, preprocessing tokens, retrieval calls, total model tokens, latency, and retry limits. A common final context budget does not imply equal storage or compute; report cross-envelope differences as conditional capability comparisons.

3. **Enforce the late-bound boundary.** Feed each variant independently through memory selection with its future probe withheld. Persist an immutable commitment receipt containing the route configuration, accessible artifact references, hashes, and completion time before releasing the probe. Keep gold labels, pair mappings, and causal-event annotations outside route inputs. Reset caches and mutable memory between variants to prevent sibling contamination. Capture authorized post-probe reads so that an auditor can distinguish retained storage from evidence actually supplied to the executor.

4. **Validate counterfactual items.** Use length-matched pairs sharing a probe and background, with one necessary event changed so both the required state and action differ. For custom evaluations, label the collection as CATCH-inspired rather than an official benchmark split. Freeze a controller-only answer specification before execution, including the required events and decision rule. Check that the complete evidence supports the answer and that removing a necessary member destroys that determination; compare complete-evidence, single-member, leave-one-out, and distractor-only controls. Exclude structurally invalid items before evaluation, documenting the reason rather than filtering on route performance.

5. **Score both state and action on both variants.** Use the verified reference scorer for official artifacts. For an explicitly custom evaluation, define exact state-field and action matching before running, including any allowed normalization. With state correctness S and action correctness A as binary indicators, compute:

   ```text
   pair_success[p] = S[p,0] * A[p,0] * S[p,1] * A[p,1]
   PCS = sum(pair_success[p]) / number_of_scheduled_pairs
   ```

   Retain invalid, missing, abstaining, and terminal-failure predictions as failures. Report successful pairs and the denominator alongside PCS; use state-only and action-only pair rates as diagnostics. Preserve raw responses and parsing outcomes. An unfinished run must be labeled partial, with completed and scheduled counts, rather than presented as a finished benchmark score.

6. **Localize failures with evidence.** First separate infrastructure, parsing, and retrieval-chain failures from semantic errors. Audit whether required information survived commitment, whether permitted readout delivered it, whether the executor recovered the state, and whether the action followed the decision rule. Missing event identifiers in an abstractive summary do not prove lost state; mark availability unresolved when semantic preservation cannot be established. Correct state with a wrong action supports an actionability diagnosis. Use controlled reruns supplying complete evidence or the decision rule to investigate ambiguity, keeping these diagnostic runs separate from primary scores.

7. **Deliver a bounded and reproducible evaluation.** Allocate approximately three minutes to artifact verification, four to configuration and leakage checks, six to a small complete-pair smoke test, and two to reporting. Choose the smoke-test size using available runtime and model cost; do not promise a full long-horizon matrix in this window. Verify that the scorer accepts an all-correct pair and rejects a pair with one wrong state or action. If dependencies or execution exceed the window, report the blocker and exact next step. For a full run, freeze the pair set in advance, report splits separately, and include family and horizon slices without treating small slices as definitive rankings.

8. **Evaluate MOSAIC-style late-bound manipulation.** Replay the same observation history and restore the same starting state for each trial. Release a different instruction after memory commitment, choosing instructions that require different past events and cannot be solved from the current observation alone. Keep the relevant-event annotations for each instruction hidden from the agent.

   Compare full history, history compressed before instruction release, and selective recall of detailed chunks after release. For each route across increasing history lengths, report task success rate, end-to-end inference latency, peak GPU memory, and stored history bytes. Where event IDs are traceable, report retrieval precision and recall by comparing the events delivered to the executor with the full set of relevant events annotated for that instruction. Keep these results separate from CATCH PCS.

   Rerun failures with the annotated events in place of the retrieved evidence, holding the starting state, instruction, and executor fixed. Recovery after a missed event implicates retrieval. Failure despite complete evidence points to difficulty using it during execution. Report these interventions separately.

## Inputs / Outputs

**Inputs**

- Versioned benchmark artifacts or a clearly labeled custom collection of paired trajectories, withheld probes, reference states, actions, and decision rules.
- Candidate route adapters and explicit pre-probe and post-probe access contracts.
- Executor identity and version, tokenizer, prompts, output schema, resource ceilings, retry policy, and runtime budget.
- A controller-only scoring interface separated from memory construction and agent execution.

**Outputs**

- Verification manifest: source versions, artifact availability, schema checks, hashes, and unresolved discrepancies.
- Evaluation contract: route access matrix, matched budgets, pair selection, commitment boundary, and scoring definitions.
- Run records: commitment receipts, authorized readouts, raw predictions, parsed states/actions, resource usage, and failure status.
- Score report: run scope, successful/total pairs, PCS, diagnostic state/action rates, and failures by stage with supporting observations.
- Actionable recommendation: the next memory, retrieval, or decision-rule experiment, with uncertainty and any untested assumptions stated.

A valid smoke-test result requires complete paired predictions, a verified scoring contract, and evidence that commitment preceded probe access. A verification-only or blocked report is a useful workflow output but must never be described as a completed empirical evaluation.

## References

- [CATCH: Counterfactual Assessment of Trajectory Context Handling for Long-Horizon Agents, arXiv:2612.15367v1](http://arxiv.org/abs/2612.15367v1) — source finding and evaluation motivation.
- [CATCH full text, version 1](https://arxiv.org/html/2612.15367v1) — access contracts, PCS definition, failure-localization limits, and reproducibility details.
- [CATCH-Bench repository](https://github.com/Deeeeex/CATCH-Bench) — linked implementation, adapter documentation, example workflow, reference scorer, and dataset pointers; verify the selected revision before use.
- [MOSAIC: Benchmarking Late-Bound Robotic Manipulation, arXiv:2612.27226v1](http://arxiv.org/abs/2612.27226v1)
