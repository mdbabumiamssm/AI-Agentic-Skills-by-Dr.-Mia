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
name: 'statistical-conclusion-audit-for-data-agents'
description: 'Audit whether a data analysis agent’s statistical conclusions follow from the study design and numerical evidence by reproducing reference calculations and scoring execution and statistical validity separately.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Statistical Conclusion Auditing for Data Analysis Agents

## Overview

A completed analysis can answer the wrong question or overstate what the data show. Reconstruct the statistical target, reproduce the relevant calculations, and trace each conclusion to the evidence that warrants it. Report execution success separately so a working program can still receive a clear diagnosis of an unsupported conclusion.

## When to Use This Skill

- Check an agent’s draft answer against the study protocol, data, and executed analysis before release.
- Investigate a discrepancy between a reported conclusion and a reference calculation.
- Evaluate agent runs on controlled simulations or independently reviewed public datasets.
- Compare workflows on the same tasks and identify where errors enter the analysis.

## Core Capabilities

1. **Reconstruct the target before inspecting the answer.** Read the task and study design first. State the population, eligibility criteria, unit of observation, unit of assignment or sampling, outcome, time window, and comparison. Define the estimand in words or a formula, including contrast direction and units. Distinguish descriptive, predictive, associational, and causal questions. Flag any ambiguity that could change the decision.

2. **Fix the decision rules.** Record the required claims, primary analysis, permitted alternatives, and numerical tolerances before grading. For inference, capture the null value, sidedness, confidence level or significance threshold, and any multiplicity adjustment or equivalence margin. If the task leaves a choice open, document the rationale and check whether plausible alternatives change the conclusion.

3. **Validate the design and assumptions.** Reconcile source row counts with eligible observations and independent units. Check joins, exclusions, missingness, coding, and reference levels. Match the estimator and uncertainty calculation to pairing, clustering, repeated measurements, or survey weights as applicable. Record each material assumption, the diagnostic or design evidence, and the consequence of a violation. Identify assumptions the data alone cannot verify. Limit causal claims to what the design and identification assumptions support.

4. **Reproduce the agent’s run.** Preserve the submitted answer and original outputs. Record the data version or checksum, code version, command, software versions, random seeds, preprocessing, model specification, warnings, and completion status. When possible, rerun the submitted analysis unchanged in a clean environment. Log differences from the original run and keep corrected analyses separate so repairs cannot erase the original failure.

5. **Establish an independent reference.** Keep the reference calculation separate from the agent’s implementation and use the evidence appropriate to the task.

   - **Controlled simulations.** Freeze the data-generating process, parameters, dependence structure, sample size, seeds, and executable reference analysis. Regenerate each realized dataset and recompute its answer key. Use the realized sample for sample-level decisions. Retain the generating parameters for questions about population truth or performance across replications.
   - **Public-data tasks.** Pin the source URL, release, extraction criteria, and transformations. Reproduce the reference from the recorded data snapshot. Require documented confirmation by an independent statistical reviewer who has the full task, design, code, and results. Record disagreements and their resolution. Keep a missing or disputed review pending and exclude that key from confirmed comparisons.
   - **Individual audits.** If no key exists, independently compute the decisive quantities from the task specification and available data. Label this calculation as an audit reference and disclose any limits on verification.

6. **Reconcile the calculations.** Compare sample sizes and contrast definitions before comparing estimates, standard errors, intervals, test statistics, and adjusted p-values as applicable. Use unrounded values for decisions. Apply the recorded tolerance to numerical agreement and check the decision rule separately. Trace discrepancies to the first differing step, such as cohort selection, reference coding, or variance estimation. Investigate a questionable key before assigning fault.

7. **Link each claim to evidence.** Split the answer into independently checkable assertions, including direction, magnitude, uncertainty, and scope. For each, cite the exact output row or calculation, compare it with the reference, and explain how the decision rule applies. Mark a claim **supported** when the design and results warrant it, **unsupported** when it overreaches or conflicts with the evidence, or **unverifiable** when essential records are missing. Supply the narrowest defensible replacement for an unsupported claim.

   For example, if a confidence interval for a mean difference spans zero and extends beyond a prespecified equivalence margin, report the estimate and interval. The result establishes neither a difference at the matching two-sided test level nor equivalence under the specified interval rule.

8. **Score execution and validity independently.** Use one record per task and run. Apply the same rubric to each workflow.

   | Dimension | Pass | Fail | Unresolved |
   | --- | --- | --- | --- |
   | Execution | The submitted workflow completed and produced the required outputs. | The run failed, timed out, or omitted a required output. | The available records cannot establish completion. |
   | Statistical validity | Every required conclusion is present and supported, with no material overclaim. | A required conclusion is absent from the submitted answer or a material claim is unsupported. | Missing evidence or a pending reference prevents a decision and no failure is established. |

   Count passes, failures, and unresolved runs for each dimension. Report each pass rate as passes divided by passes plus failures, with the denominator and unresolved count visible. If no runs are resolved, report the rate as unavailable. Include failed executions in the validity assessment and show how often completed runs yielded unsupported answers. For comparisons, report results separately by task type and statistical setting using matched tasks and seeds.

## Inputs / Outputs

**Inputs**

- Task prompt, study protocol or design notes, data dictionary, and dataset or reproducible extraction instructions.
- Agent answer, analysis code, run logs, and numerical outputs, with task and run identifiers.
- When available, the prespecified analysis, decision rules, simulation generator and seeds, or public-data reference and independent review record.

**Outputs**

- A concise target statement and an audit trail of analysis choices, assumption checks, deviations, and reproducibility details.
- A reference calculation with its provenance, review status, and any differences from the submitted calculation.
- One evidence row per claim using the following fields.

  | Claim ID and wording | Output location and numerical evidence | Reference result | Decision rule and design constraint | Verdict and reason | Corrected wording if needed |
  | --- | --- | --- | --- | --- | --- |

- Separate execution and statistical validity scores, unresolved items, and the specific evidence needed to resolve them. If verification cannot finish within the time budget, return the completed checks and identify every pending calculation or review.

## References

- [StatValidBench: Benchmarking Statistical Conclusion Support in Data Analysis Agents](http://arxiv.org/abs/2612.26972v1)
