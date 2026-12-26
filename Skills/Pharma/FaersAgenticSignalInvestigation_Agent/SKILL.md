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
name: 'faers-agentic-signal-investigation'
description: 'Investigate FAERS drug–event reporting signals by checking case counts and disproportionality, profiling clinical context, and linking claims to FDA labels, PubMed and ClinicalTrials.gov for expert review.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# FAERS Pharmacovigilance Signal Investigation

## Overview

Use reproducible case counts and two evidence review roles to investigate drug–event pairs in the FDA Adverse Event Reporting System (FAERS). Assess external evidence separately from the strength of disproportionate reporting so reviewers can see which hypotheses warrant follow-up. Spontaneous reports cannot establish causality, incidence or comparative clinical risk.

## When to Use This Skill

- Reproduce a safety screen across quarterly FAERS releases or explain why a signal changed after a refresh.
- Audit the denominator, terminology or duplicate handling behind an existing drug–event ranking.
- Investigate whether a reporting pattern in myeloma, leukemia or lymphoma also appears in labeling, publications or trial results.
- Prepare a prioritized set of hypotheses for pharmacovigilance and clinical review.

## Core Capabilities

1. **Define the analysis before inspecting results.** Specify the cutoff, reporting window, indication terms, eligible drug roles, target ingredient, reaction definition and comparator. Record minimum counts, screening rules, interval methods, sparse-cell handling and any multiple-testing policy. If no decision rule is supplied, report descriptive estimates and flag the missing rule.

2. **Document the release and retain one version per case.** Record each quarter, source URL, retrieval date, archive checksum, schema and missing files. For large extracts, query partitioned Parquet with DuckDB and retain the SQL and software versions. Apply release-specific deletion notices through the cutoff. Across quarters, select the latest eligible version per `CASEID` using the release documentation. Log the ordering fields and tie-breaker, and quarantine unresolved ties. Join child tables only to retained `PRIMARYID` values. Reconcile raw versions, deletions, superseded versions, exclusions and retained cases. Flag possible duplicates across different case IDs for review.

3. **Normalize terms without losing provenance.** Preserve raw names, map brands and salts to active ingredients, and document how combination products are counted. Link indications to the correct drug using report and drug sequence keys. Keep indications separate from reaction terms. Record the ingredient dictionary, MedDRA version, Preferred Term sets, unmapped values and ambiguous matches. Collapse repeated ingredients and reactions to presence flags per retained case before counting.

4. **Reconstruct the reporting comparison.** Within the same eligible population and time window, assign each case to exactly one cell. Define the comparator explicitly and exclude overlap with the target group. Count absence only when the relevant fields are evaluable.

   | Report group | Target reaction reported | Target reaction absent from report |
   | --- | ---: | ---: |
   | Target drug | a | b |
   | Comparator | c | d |

   Verify that `a + b + c + d` equals the eligible case count. Compute the reporting odds ratio (ROR) as `a*d/(b*c)` and the proportional reporting ratio (PRR) as `[a/(a+b)]/[c/(c+d)]`. Report counts, intervals, rule outcomes and any corrections alongside estimates. Flag undefined values. For the empirical Bayes geometric mean (EBGM), record the reference matrix, expected-count method, strata, fitted prior, implementation and uncertainty bounds. If the model inputs are missing, mark EBGM unavailable. A single four-cell table cannot supply a fitted population prior.

5. **Profile six dimensions for each candidate.** Keep observations, alternative explanations and missing information separate.

   | Dimension | What to examine |
   | --- | --- |
   | Temporal reporting | Compare quarterly counts and reporting proportions. Distinguish receipt date from onset and flag publicity or label changes. |
   | Therapeutic class | Repeat the comparison for class peers under the same indication and role rules. |
   | Disease context | Check whether the event may reflect the malignancy, progression or treatment setting. |
   | Comedications | Identify frequent co-reported therapies and repeat the analysis with and without a plausible co-suspect. |
   | Patient severity | Summarize recorded severity indicators, serious outcomes and missingness. Do not infer baseline severity from hospitalization alone. |
   | FDA labeling | Record product, formulation, label revision, section and matching wording. Distinguish an exact event from a broader class warning. |

6. **Separate synthesis from evidence retrieval.** Have the first agent turn the fixed results into a core drug–event question and distinct contextual claims. Have the second agent search PubMed and ClinicalTrials.gov for each claim using ingredient synonyms, event synonyms and then disease terms. Log exact queries, dates, filters and exclusions. Use aggregate terms only. Inspect the source and record the PMID or NCT identifier, URL, population, regimen, comparator, relevant finding and passage or results table. A trial registration alone does not demonstrate an event. Link publications from the same trial to avoid double counting.

7. **Validate claims and require expert review.** Grade each claim separately as supported, conflicting, insufficient or unassessed. Distinguish an unsuccessful search from a completed search with no matching evidence. Recompute counts and ratios, verify citation identifiers and check each claim against the cited text. Return only failed items for correction, rerun the checks and flag unresolved discrepancies. Prioritize by clinical seriousness, robustness to comparator changes and evidence gaps. Record the rationale and keep each priority pending until a pharmacovigilance expert reviews it with relevant clinical input. Capture the reviewer's decision, date and next action.

### Worked example — multiple myeloma

Investigate whether peripheral neuropathy is reported disproportionately with bortezomib in multiple myeloma. Restrict the population to reports with a primary suspect linked to a multiple myeloma indication. Assign reports with qualifying bortezomib to the target group and reports with other qualifying primary suspects and no bortezomib in any role to the comparator. Freeze the neuropathy Preferred Term set and count each case once, even if it lists several matching reactions.

Repeat the comparison after excluding reports that also mention thalidomide. Search PubMed for `bortezomib AND "peripheral neuropathy" AND "multiple myeloma"` and check corresponding trial results by arm. Assess evidence for neuropathy during bortezomib treatment separately from evidence that a co-therapy modifies the pattern. If only combination-arm data are available, flag the uncertainty about individual drug attribution for hematology review.

## Inputs / Outputs

**Inputs**

- Quarterly FAERS extracts and release documentation, a versioned case dataset, or a supplied signal table with cell counts and cohort definitions.
- Analysis scope, terminology mappings, screening rules and any fitted EBGM model or reference data.
- Accessible FDA labeling, PubMed records and ClinicalTrials.gov results, or dated source exports.

**Outputs**

- A reproducibility record with the release inventory, selection logic, mapping versions, exclusions, case reconciliation and executable queries where available.
- A signal table keyed by run, cohort, ingredient and event with comparator, four counts, estimates, uncertainty, sensitivity results and validation status.
- An evidence record linking each claim to its six-dimension profile, search history, citations, limitations and expert review disposition.

For a time-limited run, state which pairs and releases were checked and list pending work. With summary counts alone, mark case-level deduplication and source joins unverified. Never present an incomplete review as a cleared signal.

## References

- [Scalable Deterministic and Agentic Investigation of FAERS Pharmacovigilance Safety Signals in Hematologic Cancers](http://arxiv.org/abs/2612.41316v1)
- [FAERS Agentic Investigation research code](https://github.com/hosseinsholehrasa/FAERS-Agentic-Investigation)
- [READUS-PV reporting recommendations for disproportionality analyses](https://pubmed.ncbi.nlm.nih.gov/38713346/)
- [FDA quarterly data files](https://www.fda.gov/drugs/fda-adverse-event-monitoring-system-aems/fda-adverse-event-monitoring-system-aems-latest-quarterly-data-files)
- [FDA guidance on interpreting adverse event reports](https://open.fda.gov/apis/drug/event/)
