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
name: 'evidence-based-guideline-drafting'
description: 'Draft or update clinical practice guidelines from PICO questions, linking recommendations to screened studies, outcome certainty, minimally important differences and expert review records.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Evidence-Based Clinical Guideline Drafting

## Overview

Turn a clinical question into a guideline draft that reviewers can trace from each proposed recommendation to the underlying studies. Assess whether observed effects matter to patients, show where uncertainty could change the decision, and require expert approval before finalization.

## When to Use This Skill

- Prepare a population-level clinical practice guideline or update a recommendation after new evidence appears.
- Convert trial reports or an evidence review into outcome profiles and Evidence-to-Decision (EtD) records.
- Audit a draft for unsupported claims, missing harms, conflicting evidence or misapplied clinical thresholds.

## Core Capabilities

1. **Define the question.** Assign a question ID and specify population, intervention, comparator and outcomes (PICO). Record setting, eligibility criteria, follow-up windows and priority outcomes, including harms. Flag unresolved scope choices before screening.

2. **Document retrieval and screening.** Log each source, exact query, search date, limits and result count. Separate planned searches from completed searches. Deduplicate citations and link multiple reports of one study under a single study ID. Record title, abstract and full-text decisions, reasons for exclusion and unresolved disagreements. Mark inaccessible reports as pending.

3. **Extract verifiable results.** Use one evidence row per study, comparison, outcome and time point. Capture design, population, arm sizes, events or summary statistics, effect measure, estimate, confidence interval, units, scale direction, risk of bias and source location. Distinguish reported from calculated values and retain calculation inputs. Mark missing data as unknown.

4. **Build GRADE-style outcome profiles.** Group only compatible populations, comparisons, measures and time points. Describe conflicting results separately when pooling is unjustified. Report relative and absolute effects where supported, citing the baseline risk and time horizon. Explain provisional certainty judgments using risk of bias, inconsistency, indirectness, imprecision and publication bias.

5. **Interpret clinical importance.** Give each minimally important difference (MID) or responder threshold an ID. Record its source, derivation, population, instrument, units, direction, time horizon and intended use. Compare a between-group estimate and its confidence interval with the null and an applicable between-group threshold separately. If the interval spans the MID, report uncertainty about clinical importance even when it excludes the null. Use within-person thresholds only to interpret individual change or compare responder proportions. Document competing thresholds and whether they change the interpretation. If none applies, leave clinical importance unresolved.

6. **Record the decision.** For each question, link an EtD record to outcome profiles and threshold IDs. Weigh benefits, harms, certainty, patient preferences, resources, equity, acceptability and feasibility. Separate evidence from panel judgments and flag missing judgments. Record disagreements, funding and declared conflicts of interest, including any recusals or unresolved concerns.

7. **Draft and cross-check recommendations.** State the population, proposed action, alternative, exceptions and rationale. Apply the panel’s documented rules for direction and strength. Leave either pending when rules or judgments are missing. Withhold a proposal when support is inadequate and explain the evidence gap. Verify every claim against its source and trace each recommendation through its EtD record to study IDs. For every threshold, identify the affected recommendation or explain why it was unused.

8. **Require expert review.** Keep the draft labeled **Draft — expert review required** until qualified clinical and methods experts verify the evidence, threshold use, trade-offs, direction, strength and wording. Record version, date, reviewer identity and role, requested changes, resolutions and explicit approvals. Block finalization while material conflicts or broken links remain. Reopen affected decisions for review after substantive changes. Never infer approval from automated checks.

## Inputs / Outputs

**Inputs**

- A clinical question or existing guideline, intended population, care setting and decision to be made.
- Available protocols, study reports, search results, threshold sources, panel decision rules and prior review records. Identify missing items and how they limit the draft.

**Outputs**

Return a versioned draft and the following linked records. Preserve identifiers across revisions so reviewers can follow changes.

| Record | Required links and review details |
| --- | --- |
| Search and screening log | Question ID, search history, citation dispositions, study IDs and outstanding retrieval |
| Evidence tables and outcome profiles | Outcome IDs, study IDs, source locators, effect estimates, uncertainty and certainty rationale |
| Threshold register | Outcome ID, threshold ID, applicability, EtD ID and recommendation ID or reason for non-use |
| Decision and recommendation register | Question ID, EtD ID, outcome IDs, recommendation ID, proposed wording and unresolved judgments |
| Review history | Version, changed IDs, conflicts, reviewer decisions, approval status and next review trigger |

If the available time or evidence permits only a partial draft, name the unfinished steps, affected decisions and evidence still needed. Do not present a limited search as comprehensive or missing evidence as evidence of no effect.

## References

- [CPGLM: An Agentic Workflow for Drafting Clinical Practice Guidelines with Minimally Important Difference Context](http://arxiv.org/abs/2612.25099v1)
- [GRADE Evidence to Decision frameworks for clinical practice guidelines](https://pubmed.ncbi.nlm.nih.gov/27365494/)
- [Between-group minimally important change versus individual treatment responders](https://pubmed.ncbi.nlm.nih.gov/34129173/)
