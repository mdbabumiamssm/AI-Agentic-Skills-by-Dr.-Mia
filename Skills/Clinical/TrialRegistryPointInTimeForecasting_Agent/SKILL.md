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
name: 'trial-registry-point-in-time-forecasting'
description: 'Reconstruct quarterly clinical trial registry snapshots from public revisions and compare static versus historical features for leakage-aware forecasts of completion and early-stopping reports.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Trial Registry Point-in-Time Forecasting

## Overview

Reconstruct clinical trial registry records as they were publicly available at each quarter end, then forecast subsequent public reports of completion or early stopping. Compare current registry fields and protocol text with the same inputs augmented by revision history, using trial-disjoint temporal evaluation and explicit follow-up rules. Treat the source finding as motivation for an empirical comparison; improvement from history is not guaranteed in a new cohort.

## When to Use This Skill

- Build retrospective forecasts from ClinicalTrials.gov revision histories.
- Audit a trial-progression model for future information leaking into historical snapshots.
- Compare static registry features with enrollment changes, schedule revisions, update frequency, or other historical features.
- Evaluate completion and termination/withdrawal reporting over 6-, 12-, 24-, or 36-month horizons.
- Investigate whether predictive value varies with recent revisions or stale registry records.

## Core Capabilities

1. **Specify the forecast contract.** Define eligible trials, quarter-end cutoffs, horizon lengths, archive coverage, extraction date, and the last date through which reporting is reliably observable. Define completion and early stopping as registry reporting endpoints, not clinical success, actual event dates, or treatment benefit. For a 15-minute execution, use an available bounded cohort and lightweight models; identify the result as a pilot rather than claiming a full registry replication.

2. **Ingest revision histories with provenance.** Retain trial identifier, version identifier, public posting timestamp, source location, retrieval timestamp, and raw record or checksum. Preserve both submission and public posting dates when available, but use public posting time to determine availability. Sort and deduplicate versions deterministically; record schema changes, missing versions, parsing failures, and intervals with uncertain coverage. A current-record export alone cannot establish a complete historical sequence: report that limitation and do not fabricate revisions.

3. **Reconstruct quarterly snapshots.** For each eligible trial and quarter-end time `t`, select the latest version with `public_posted_at <= t`; omit trials with no publicly available version. Carry a version forward until another becomes public, retaining its age. Take every field and protocol-text segment from that selected version, without backfilling from later records. Normalize date precision and time zones explicitly, and conservatively handle versions whose availability relative to the cutoff is ambiguous. Use `(trial_id, quarter_end)` as a unique row key.

4. **Define reporting-based competing outcomes.** Exclude snapshots where completion, termination, or withdrawal has already been publicly reported under the prespecified endpoint policy. For horizon `h`, inspect public postings in `(t, t + h]` and assign the first qualifying report to `completion_report` or `early_stopping_report`, with termination and withdrawal combined for the latter. Assign `no_qualifying_report` only when the full horizon is observable without a qualifying report. Do not count suspension or unknown status as early stopping by default. Specify how simultaneous, conflicting, corrected, or later-reversed statuses are handled; retain the original reporting timeline rather than silently rewriting it using the latest status.

5. **Handle censoring and incomplete archives.** Mark rows with no observed event and insufficient follow-up as censored, not negative. For the primary fixed-horizon comparison, restrict to cutoffs whose entire horizon is covered, identically for both feature sets, and report excluded counts. Archive gaps can obscure first reports even when the extraction date is sufficiently late; exclude or separately flag these intervals. If using survival methods or inverse-probability-of-censoring weighting, document assumptions, estimate censoring models only from training data, and report sensitivity to those assumptions. When comparing horizons, also evaluate on their shared eligible calendar period.

6. **Construct matched static and historical features.** Build a static baseline from fields and protocol text available at `t`. Augment that baseline with changes computed exclusively from versions posted by `t`: counts and recency of updates, enrollment deltas, anticipated-date shifts, status transitions, and revision counts over declared lookback windows. Distinguish missing values, no change, first observation, and estimated-to-actual field transitions. Record history depth and archive coverage so missing history is not interpreted as stability. Fit imputers, vocabularies, scalers, feature selection, and learned text representations on training data only; document external text-model provenance and possible retrospective contamination.

7. **Combine trial separation with temporal evaluation.** Assign each trial to exactly one of training, validation, or test; all of its quarters remain in that partition. Declare chronological training, validation, and test windows and simulate a model-fit date: training labels must have been observable by that date, including full follow-up for negative labels. Purge immature training rows whose label windows extend beyond the fit date. Tune and calibrate using validation data available before the test deployment date, lock choices before test scoring, and never allow a test trial into a rolling training refresh. Report partition counts, calendar windows, and label-maturity exclusions.

8. **Compare models without presuming a gain.** Use identical eligible rows, outcome definitions, model families, tuning budgets, and random seeds for the static and history-augmented comparisons. Produce three probabilities per row that are finite, nonnegative, and sum to one. Report multiclass Brier loss with its convention stated, for example `mean(sum_k((p_k - y_k)^2))`, early-stopping average precision, and calibration by outcome. Define relative Brier reduction as `(Brier_static - Brier_history) / Brier_static`, alongside the absolute difference; negative reductions indicate deterioration.

9. **Quantify uncertainty and operational relevance.** Estimate paired confidence intervals by resampling trials while keeping their repeated quarters together and using the same resamples for both models. State the weighting of quarters and trials and the limitations of trial-level bootstrap intervals under calendar shocks. For a top-5% review scenario, rank early-stopping probability within each quarter, declare rounding and tie handling, and compare observed event proportions on fully observed rows. Distinguish percentage-point changes in precision from relative loss reductions. Prespecify subgroups such as enrollment revised within three months and records unchanged for over one year; include denominators, event counts, and uncertainty, and label additional subgroup searches exploratory.

10. **Validate and deliver an auditable result.** Assert that selected versions and feature source timestamps never exceed the forecast cutoff, no trial crosses partitions, labels respect the endpoint interval, and censored rows are not labeled as negatives. Spot-check a trial with multiple revisions, a stale record, a corrected status, and a cutoff near the follow-up boundary. Report any failed invariant before interpreting performance. Distinguish results actually computed from the supplied paper summary; if data, coverage, or runtime are insufficient, return a precise limitation and reproducible continuation plan without invented metrics.

## Inputs / Outputs

**Inputs**

- Versioned registry records with trial identifiers and public availability dates, plus archive provenance and coverage information.
- Cohort eligibility criteria, quarter-end range, horizons, endpoint policy, and observation cutoff.
- Trial partition assignments or a reproducible assignment rule, chronological evaluation windows, and model-fit dates.
- Available compute, model choices, random seeds, and intended review capacity; use a declared pilot subset when necessary to meet the time budget.

**Outputs**

- A version manifest and snapshot table linking each `(trial_id, quarter_end)` to its selected version, posting date, and archive-coverage flags.
- A horizon-specific label table containing report class, first qualifying report date, follow-up end, censoring flag, eligibility, and exclusion reason.
- Static and augmented feature tables with definitions, lookback windows, missingness rules, and source-time lineage.
- A split manifest and audit summary proving trial separation, chronological label availability, and snapshot validity.
- Paired prediction and metric tables with Brier loss, average precision, calibration, top-fraction precision, confidence intervals, and subgroup denominators.
- A concise interpretation stating whether history helped, harmed, or yielded inconclusive evidence, together with runtime, cohort scope, exclusions, and reproducibility settings. Do not treat predicted public reporting as a causal explanation of trial progression.

## References

- [Can Registry Revision Histories Improve Point-in-Time Forecasts of Clinical Trial Progression?](http://arxiv.org/abs/2612.06081v1), arXiv:2612.06081v1, December 3, 2026. Source finding supplied with this skill request; motivates quarterly reconstruction, reporting endpoints, and static-versus-history comparisons. The implementation safeguards above are workflow recommendations, not a claim that every detail reproduces the paper.
