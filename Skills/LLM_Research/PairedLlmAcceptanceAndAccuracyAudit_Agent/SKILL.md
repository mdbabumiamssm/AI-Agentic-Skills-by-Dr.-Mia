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
name: 'paired-llm-acceptance-and-accuracy-audit'
description: 'Audit paired LLM responses before and after fine-tuning to detect benchmark gains driven by evaluator acceptance, measure answer accuracy and extraction failures, and quantify uncertainty.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Paired LLM Acceptance and Accuracy Auditing

## Overview

Use the Paired Acceptance-Correctness Audit (PACA) to compare two checkpoints on identical questions. A model can earn more benchmark credit by following the evaluator’s format even as it loses previously correct answers. Trace each change back to a question so the report shows which answers improved, which regressed, and which became easier to score.

## When to Use This Skill

- A fine-tuned checkpoint scores higher, but spot checks suggest more wrong answers.
- A prompt, output wrapper, parser, judge, or generation limit changed between evaluations.
- A release decision depends on how often newly accepted responses are wrong.
- Aggregate scores hide which questions the model gained or lost.

## Core Capabilities

1. **Match the runs.** Build one pair per question and account for missing or incomparable records.
2. **Score two properties independently.** Apply the acceptance rule and check the answer against the reference, including on rejected responses.
3. **Trace transitions.** Separate changes in format compliance, answer content, and extraction coverage.
4. **Estimate uncertainty.** Preserve question pairs when calculating intervals and test how unresolved answers affect the verdict.
5. **Test for misleading gains.** Replay fixed outputs and run controlled cases that isolate formatting and evaluator changes.

## Inputs / Outputs

### Inputs

- Before and after records with benchmark, split, stable question ID, question text or digest, reference answer or rubric, and raw response. Include checkpoint ID, trial ID for repeated draws, finish reason, and original evaluator decisions when available.
- Run settings covering dataset revision, prompt template, decoding parameters, seed, token limit, stop rules, and evaluator version.
- A reproducible acceptance rule, an independent answer extractor, and a reference comparison rule. Specify permitted normalization, units, numeric tolerance, and how to handle conflicting answers before scoring.

### Audit procedure

1. **Validate the pairs.** Join on benchmark, split, question ID, and trial ID where applicable. Check question and reference equality. List duplicate keys, mismatches, and records missing on either side. Resolve or quarantine them before computing the matched count `N`. Keep a recorded empty response as an extraction failure. Stop if no valid pairs remain or only aggregate scores are available.
2. **Freeze the comparison.** Use the same scoring rules for both runs. Record changes in prompting, sampling, and generation limits as potential confounders. Where matched settings exist, report them separately. If limits differ, compare at a common limit when comparable runs are available. Avoid attributing a mixed change solely to training.
3. **Score each raw response twice.** Record acceptance `A=1` if the evaluator admits the response for grading and `A=0` otherwise. Independently extract an answer without seeing the reference, checkpoint, or acceptance decision. Compare the extracted value with the reference to assign `C=+` (correct) or `C=-` (wrong). Use `C=?` for failed extraction and record why, such as missing, ambiguous, or truncated output. A rejected answer can be correct. If only a composite pass bit exists and acceptance cannot be replayed, mark acceptance and dependent metrics unavailable.
4. **Calculate rates.** For each side, report the numerator, denominator, and rate for every row below. Compute changes in percentage points as `100 × (after rate − before rate)` using unrounded proportions. Mark zero denominators undefined.

| Measure | Numerator | Denominator |
| --- | --- | --- |
| Acceptance | Accepted responses | N |
| Extracted-answer accuracy | Correct answers across both acceptance states | N |
| Extraction failure | Responses with C=? | N |
| Joint success | Accepted and correct | N |
| Accepted errors | Accepted and known wrong | N |
| Accepted but unresolved | Accepted with C=? | N |
| Accuracy among extracted answers | Correct answers | Responses with C=+ or C=- |

Failed extraction earns no accuracy credit. Keep it separate from known errors. Verify that joint success, accepted errors, and accepted but unresolved sum to acceptance. If the official score uses a different rule, report it alongside joint success and explain any discrepancy.

5. **Count paired moves.** Cross-tabulate the six states `(A,C)` with before states as rows and after states as columns. Include zero cells. Check that the total is `N` and that both margins reproduce the side totals. Report the following counts with example IDs.
   - Count `- → +` corrections and `+ → -` regressions separately from moves into and out of `?`. Verify that corrections minus regressions plus `? → +` minus `+ → ?` equals the change in correct count.
   - Split newly accepted responses by after correctness. Report `(0,+) → (1,+)` and its reverse to isolate the net joint successes gained on answers that stayed correct.
   - Count accepted errors gained and lost by summing entries to and exits from `(1,-)`, excluding its diagonal. Distinguish previously rejected wrong answers from previously accepted correct answers that became wrong.
6. **Quantify uncertainty.** Within each benchmark, bootstrap question IDs with replacement at the original question count. Keep both sides and all trials of each sampled question together. Use 2,000 draws and a fixed seed unless the analysis plan specifies otherwise. Recompute each paired rate difference for each draw. Report the seed, draw count, and 2.5th and 97.5th percentiles for a 95% interval. Flag sparse or degenerate intervals and state how many draws had undefined rates. If pooling benchmarks, state the weights and retain them in every draw.
7. **Check extraction sensitivity.** Recompute accuracy changes on the common subset with successful extraction on both sides. For each side let `L = correct / N` and `U = (correct + unresolved) / N`. Report `[L_after − U_before, U_after − L_before]` as bounds on the accuracy change under unknown correctness, separate from sampling intervals.

### Regression tests

Run these synthetic cases through the audit before interpreting real runs. Use reference `X`, a wrong token `Y`, and an evaluator that accepts only `Final: X` or `Final: Y`. The independent extractor recognizes either token bare or wrapped and treats conflicting tokens as unresolved. Assert each expected transition and flag.

| Test | Before | After | Expected result |
| --- | --- | --- | --- |
| Format alone | `X` | `Final: X` | `(0,+) → (1,+)`. Flag joint gain with unchanged accuracy. |
| Wrong answer admitted | `Y` | `Final: Y` | `(0,-) → (1,-)`. Flag a new accepted error. |
| Lost answer | `Final: X` | `Final: Y` | `(1,+) → (1,-)`. Flag a regression despite stable acceptance. |
| Ambiguous extraction | `Final: X` | `X or Y` | `(1,+) → (0,?)`. Count a failure separately from a known regression. |
| Actual correction | `Final: Y` | `Final: X` | `(1,-) → (1,+)`. Count a correction with stable acceptance. |
| Evaluator change | `X` | `X` | Let only the after evaluator accept bare tokens. Flag the apparent gain. Replaying the fixed rule must yield `(0,+) → (0,+)`. |

Assign distinct IDs to two copies of the format case and one lost-answer case. Together they must trigger a warning for higher joint success with lower accuracy. Reverse the after record order and assert that all transitions remain identical. A duplicate ID must be reported before joining. If any assertion fails, identify the failing case and withhold the verdict until corrected.

Apply the same checks to the actual comparison.

- Flag higher joint success with flat or lower accuracy. Inspect the unchanged-correct transitions and compare normalized answers. For a format check, rewrap unambiguous answers on both sides in the same accepted syntax, preserve the answer content, and rescore the same pairs. Report the change in the gain on this subset. Keep original scores intact.
- If evaluator versions differ, score both sets of raw outputs under each version separately. Flag decision changes on identical text and report whether the original gain survives a common evaluator. If replay is unavailable, label the cause unresolved.
- Flag rising accepted errors even when joint success improves. If the accuracy interval includes zero or the direction depends on extraction or generation settings, qualify the accuracy conclusion.

### Outputs

- **Pair ledger** with IDs, both acceptance decisions, extracted values, correctness states, failure reasons, and transitions.
- **Audit report** with run settings, pairing exclusions, per-benchmark rates and paired changes, intervals, transition counts, sensitivity results, and regression test outcomes.
- **Decision summary** stating whether acceptance, accuracy, and accepted errors rose or fell, what explains the joint score change, and which uncertainties affect the fine-tuning decision. Link each flagged pattern to example question IDs.

## References

- [Beyond Benchmark Scores: A Paired Audit of Acceptance and Correctness After Fine-Tuning Small Language Models](http://arxiv.org/abs/2612.45380v1) (arXiv:2612.45380v1).
