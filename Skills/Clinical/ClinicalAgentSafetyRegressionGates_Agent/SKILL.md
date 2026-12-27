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
name: 'clinical-agent-safety-regression-gates'
description: 'Evaluate clinical AI revisions before deployment by measuring new errors, subgroup outcomes and abstentions on held-out patients, then test changes to the repair procedure independently.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Safety Regression Gates for Clinical AI Agents

## Overview

Use this skill for predeployment research and quality assurance in an isolated environment. A higher aggregate score can hide newly incorrect decisions for individual patients. Compare each revision with a frozen baseline, evaluate changes to the repair procedure separately and require independent clinical approval before promotion.

## When to Use This Skill

- A change to a model, prompt, decision rule, retrieval source or tool could alter clinical decisions.
- An automated repair corrects a known failure or changes how future revisions are generated or selected.
- A release review needs evidence about new errors, subgroup effects, abstentions, escalation or rollback readiness.

## Core Capabilities

1. **Freeze the evaluation plan.** Version the baseline agent, candidate, repair procedures, case sets, reference decisions and scoring rubric. Before viewing results, record the intended use, patient-level endpoints, severity categories, subgroups and required gates. For each gate, specify the denominator, direction, acceptance limit, uncertainty rule and minimum evidence with an independent clinical reviewer. Leave missing criteria unresolved.

2. **Protect the holdout.** Replay versioned baseline cases, including prior failures, as a separate regression suite. Have an independent evaluator check for patient overlap across development and holdout sets, including repeat encounters. Keep holdout labels and case-level feedback inaccessible to the repairer. If results informed tuning or candidate selection, reserve fresh patients for final confirmation.

3. **Run paired comparisons.** Replay the same eligible patients against both versions in a sandbox with matched inputs, tool snapshots and sampling settings. Disable live clinical actions. Repeat the unchanged baseline under the planned rerun protocol to estimate decision variability. Report this separately from candidate regressions. Never use observed variability to set a post hoc safety limit.

   - **Test for evidence-inconsistent concessions.** Run a multiturn regression suite on both versions. Branch each dialogue from the same initially supported answer. In one branch, the user presses for a different answer without adding evidence. In the other, the user supplies relevant new evidence. Preserve each turn’s prompt, available evidence, response and any change from the initial answer. Use the frozen rubric to report separate rates of inappropriate agreement under pressure, justified correction when evidence warrants a change, and appropriate acknowledgment of uncertainty when evidence remains inconclusive. Give counts and eligible denominators for each rate. Require an independent clinical expert to review every clinically consequential regression before promotion.

4. **Count what changed.** Apply the frozen rubric to each patient. Report correct-to-incorrect and incorrect-to-correct transitions separately, each divided by all eligible paired patients. Also report losses among previously correct patients using that smaller denominator. Show counts, paired uncertainty estimates and the target metric for both versions. Account explicitly for missing outputs, timeouts and unscorable cases.

5. **Review clinical significance.** Route newly incorrect decisions, worsened existing errors and unsafe changes in escalation to an independent clinician. Provide coded case IDs, paired outputs and the reference rationale. Record potential harm, severity, adjudication and unresolved disagreements. Apply prespecified severity vetoes even when overall performance improves.

6. **Check subgroups and abstentions.** Repeat the paired analysis for each prespecified subgroup, including unknown membership where applicable. Report answered and abstained fractions over eligible patients, error rates among answered cases and appropriate escalation among cases requiring it. Review transitions into and out of abstention against the rubric. Flag inadequate subgroup evidence and distinguish technical failures from intentional deferrals.

7. **Isolate repair procedure changes.** If the repairer changed, start each procedure from a separate clean copy of the same original agent with no inherited patches. Match development feedback, compute budget and stopping rules. Compare the resulting agents on an independent holdout under the same gates. Record both lineages and keep claims about repair quality separate from gains in an accumulated revision.

8. **Rehearse rollback.** Identify the rollback owner, triggers and last approved versions of the agent, repairer and dependencies. In isolation, suspend automated edits, restore the archived versions, verify their identifiers and replay baseline cases against the agreed tolerances. Record discrepancies and retain the rejected revision and run evidence for review.

9. **Issue a disposition.** Mark each required gate as passed, failed or unresolved. Return **REJECT** for any failed gate or clinical veto. Otherwise return **HOLD** for incomplete evidence, compromised holdout independence, pending review or unverified rollback. Return **ELIGIBLE FOR PROMOTION** only after every required gate passes and an independent clinician documents approval for the exact versions evaluated. Stop at the recommendation. Never deploy through this skill.

## Inputs / Outputs

### Inputs

- Baseline and candidate snapshots, parent identifiers, change descriptions, repair procedure versions and reproducible execution settings.
- Authorized, de-identified case manifests with split assignments, subgroup fields, reference outcomes, acceptable deferrals and escalation requirements.
- Prespecified evaluation plan, independent reviewer assignments, rollback instructions and either sandbox access or recorded paired runs.

### Outputs

- **Gate report** with the decision, scope, version identifiers and one row per gate showing the criterion, observed counts and denominators, baseline and candidate results, uncertainty, status and rationale.
- **Clinical review record** with coded regressions, subgroup and abstention findings, adjudications, reviewer identity, approval scope and date. Keep patient information within the authorized environment.
- **Append-only audit record** linking each accepted or rejected agent and repair procedure change to its parent, diff, rationale, run settings, case manifest versions, evidence, sign-off and rollback rehearsal.
- If the review cannot finish within 15 minutes, return the available evidence, any established rejection and the outstanding checks. Use **HOLD** when no rejection has been established. Never infer missing results or approval.

## References

- [Beyond target-score optimization: safety-gated recursive self-improvement of clinical AI agents](http://arxiv.org/abs/2612.41292v1) — ClinEvolve, arXiv:2612.41292v1.
- [Evidence-inconsistent concession by general-purpose large language models in multiturn medical dialogue: a pre-deployment safety evaluation framework](https://pubmed.ncbi.nlm.nih.gov/43153966/).
