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
name: 'llm-conformal-calibration-leakage-audit'
description: 'Audit whether fine-tuning exposure compromises LLM conformal prediction by tracing calibration provenance and comparing coverage, set size, and empty-set frequency on fixed test questions.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# LLM Conformal Calibration Leakage Audit

## Overview

Fine-tuning can make the correct answers to exposed calibration questions look unusually predictable. The resulting conformal threshold can produce smaller prediction sets that miss correct answers on unseen questions. Audit this effect by changing only the calibration pool and measuring how the same model covers the same test questions.

## When to Use This Skill

- A fine-tuning run may have reused questions from a calibration split.
- Coverage falls below the nominal target, prediction sets shrink, or empty sets appear after fine-tuning.
- A team needs to decide whether to reuse a calibration threshold or reserve fresh data.
- Historical training records are incomplete and the strength of a leakage claim needs review.

## Core Capabilities

1. **Trace exposure for each checkpoint.** Join training, calibration, and test manifests by stable ID and normalized question and option hashes. Check reformatted or reordered duplicates separately. Mark examples as exposed when records confirm training use, reserved when records document exclusion from fitting and model selection, or unknown when evidence is incomplete. Record the supervision format and which training stages the evidence covers.

2. **Freeze the evaluation.** Remove confirmed training and calibration overlaps from the test set before any comparison. Record exclusions and unresolved matches. Lock the checkpoint, tokenizer, prompt, option order, scoring rule, random seed, target coverage `1 − α`, and labeled test IDs. Cache scores for every candidate answer once and reuse them across pools.

3. **Vary the calibration pool.** Draw equally sized reserved and exposed pools without replacement from comparable source and label strata. Where possible, add a half-exposed pool by replacing half the reserved examples with matched exposed examples. Record the actual fraction and sampling seed. Keep unknowns separate. If exposure was not experimentally assigned, describe the comparison as observational and note differences in pool composition.

4. **Recompute each threshold.** Use a fixed nonconformity score where larger values indicate less plausible answers, such as `s(x,y) = 1 − p(y|x)` for normalized option probabilities. For `n > 0` calibration examples and `0 < α < 1`, sort the true-answer scores in ascending order. Take the one-based rank `k = ceil((n + 1) × (1 − α))` without interpolation. Use `q = +∞` if `k > n`. Otherwise let `q` equal the score at rank `k`. Include every candidate with `s(x,y) ≤ q`, retaining ties and empty sets.

5. **Measure paired changes.** Divide the number of sets containing the true answer, the sum of set sizes, and the number of empty sets by the same test count to obtain coverage, mean size, and empty-set frequency. Count empty sets as misses. Report coverage minus target and each pool's coverage minus reserved coverage in percentage points. Count questions that lost or gained coverage and summarize variation across available splits and seeds.

6. **Interpret and recalibrate.** A lower threshold alongside lost coverage is consistent with exposure. Distribution shift can also cause undercoverage, and text-based membership scores alone cannot establish or rule out past training use. If provenance is compromised, recompute the threshold on fresh, documented holdouts representative of deployment and verify it on an independent test set. Treat retrospective score changes or thresholds estimated from earlier checkpoints as exploratory until independently validated.

## Inputs / Outputs

**Inputs**

- Checkpoint identifier, fine-tuning records, split manifests, question IDs, candidate answers, and ground-truth labels.
- Target coverage, nonconformity rule, evaluation settings, and cached candidate scores or access to the frozen model for scoring.

**Outputs**

- A provenance summary with counts by exposure status, matching evidence, exclusions, and unresolved training history.
- A comparison table with one row per checkpoint, split, seed, score, and pool. Include calibration and test counts, exposure fraction, threshold, target, empirical coverage, coverage gaps, mean set size, and empty-set frequency.
- A recommendation on threshold reuse or recalibration, with the evidence needed to resolve any uncertainty. If a verified baseline or required scores are missing, return the available diagnostics, mark unsupported comparisons unavailable, and identify the missing inputs.

## References

- [Conformal Prediction Under Calibration Data Leakage in Language Models](http://arxiv.org/abs/2612.27189v1)
- [A Gentle Introduction to Conformal Prediction and Distribution-Free Uncertainty Quantification](https://arxiv.org/abs/2107.07511)
