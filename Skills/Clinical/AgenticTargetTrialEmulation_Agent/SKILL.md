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
name: 'agentic-target-trial-emulation'
description: 'Turn a treatment comparison and outcome into an investigator-reviewed target trial protocol, then run and validate a reproducible emulation using locally controlled observational data.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Agentic Target Trial Emulation with Real-World Data

## Overview

Specify the randomized trial that would answer a clinical question, then map each protocol decision to an executable rule for observational data. Following the TrialCopilot approach, keep patient-level computation local and give investigators an opportunity to revise each decision. Make gaps between the proposed trial and the available data visible before drawing conclusions.

## When to Use This Skill

- Compare treatment initiation, sequencing, or sustained strategies using registries, claims, or electronic health records.
- Assess whether a local data source can support a proposed target trial and its causal estimand.
- Reconstruct a published emulation or audit an existing analysis for timing errors, confounding, selection bias, and reproducibility.

## Core Capabilities

1. **Specify the target trial.** Build a table with columns for the protocol component, hypothetical randomized trial, observational implementation, and unresolved differences. Include eligibility and lookback, treatment strategies, assignment, time zero, follow-up, outcome ascertainment, causal contrast, and analysis plan. Map each rule to local fields, code sets, date windows, and handling of missing values.

2. **Align eligibility, assignment, and follow-up.** Use the same clinical decision point for every strategy. Confirm eligibility using information available by time zero, assign compatible strategies then, and start follow-up immediately. Define how to handle repeated eligibility and same-day events. Never require future survival, treatment completion, or complete follow-up for entry.

   If a grace period leaves several strategies compatible at baseline, consider cloning each person into the compatible arms, censoring each copy at deviation, and weighting for informative censoring. Test the rule with a synthetic case. A death before either strategy has been violated must count in both compatible copies when mortality is the outcome.

3. **Define the estimand and assumptions.** State the target population, strategies A and B, outcome, horizon, effect scale, and direction. For example, define a risk difference as the risk by the horizon under A minus that under B. Distinguish an initiation effect allowing later switching from a per-protocol effect of adherence. Specify how to handle competing events and loss to follow-up.

   Justify the adjustment set using clinical knowledge or a causal diagram. Record each confounder's measurement window, plausible unmeasured causes, and assumptions about consistency, positivity, and conditional exchangeability for treatment and censoring. Keep post-treatment mediators out of baseline adjustment.

4. **Translate the protocol into local code.** Implement cohort selection, strategy assignment, follow-up, and estimation as separately testable steps. Match the method to the estimand. Consider standardization or treatment weighting for baseline initiation and longitudinal g-methods when prior treatment affects later confounders. Prespecify uncertainty estimation, accounting for repeated entries or clones from the same person, and sensitivity analyses tied to specific threats. Obtain investigator approval of the design and analysis plan before estimating effects.

5. **Audit cohort attrition.** Report the number entering, excluded, and retained at each rule, with reasons. Reconcile each retained count with the next starting count. Count unique people separately from episodes and clones. Check for duplicate joins, unavailable baseline measurements, events outside follow-up, and unexplained differences between arms. Have the investigator review the cohort flow and resolve discrepancies before fitting the outcome analysis.

6. **Run and reproduce the analysis.** Check treatment overlap, covariate balance after adjustment, and, when weighting, extreme weights and effective sample size. Flag unsupported comparisons for redesign. Estimate arm-specific outcomes and the prespecified contrast with uncertainty intervals. Run planned sensitivity analyses, such as varying exposure definitions or quantifying bias from an unmeasured confounder. Identify changes that alter the estimand.

   Record the data snapshot, code and protocol versions, dependencies, parameters, random seeds, and run command. Rerun from the same inputs in a clean local session. Require matching cohort counts and compare estimates and intervals within a declared numerical tolerance. Investigate mismatches before claiming reproducibility.

7. **Require investigator review before interpretation.** Present the design decisions, attrition, diagnostics, primary and sensitivity results, deviations, and limitations together. Record the investigator's decision and rationale for each revision, rerun affected steps, and obtain review of the revised results. While review is pending, label estimates provisional and withhold interpretation. After review, describe the observational findings with uncertainty and state which causal assumptions remain unverifiable.

## Inputs / Outputs

**Inputs**

- A clinical population, treatment and comparator, outcome, and follow-up horizon. Flag unresolved choices for investigator review.
- For execution, an authorized local data snapshot, data dictionary, coding definitions, dates of coverage, computing environment, and applicable disclosure rules.
- For replication, the reference protocol or publication and any known differences in the local data.

**Outputs**

- A versioned trial and emulation table, estimand, assumption register, investigator decision log, and executable local analysis code where the schema permits.
- For completed runs, a reproducibility record, cohort flow, diagnostics, aggregate estimates with intervals, sensitivity comparisons, limitations, and review status.
- If essential dates, confounders, data access, or approvals are missing, return the feasible protocol and a list of gaps. Identify which steps remain unexecuted and which causal claims the data cannot support.

Keep individual records, identifiers, intermediate datasets, and row-level logs inside the authorized local environment. Use web_fetch only for public documentation and literature. Share only aggregates permitted by local disclosure rules, applying required small-cell suppression.

## References

- [TrialCopilot: An agentic AI system for target trial emulation using real-world data](http://arxiv.org/abs/2612.27064v1) (arXiv preprint).
- [Using Big Data to Emulate a Target Trial When a Randomized Trial Is Not Available](https://pubmed.ncbi.nlm.nih.gov/26994063/).
- [Specifying a target trial prevents immortal time bias and other self-inflicted injuries in observational analyses](https://pubmed.ncbi.nlm.nih.gov/27237061/).
