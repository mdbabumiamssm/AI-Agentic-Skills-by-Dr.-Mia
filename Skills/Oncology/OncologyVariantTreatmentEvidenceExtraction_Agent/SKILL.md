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
name: 'oncology-variant-treatment-evidence-extraction'
description: 'Extract variant–treatment–cancer associations from oncology abstracts, normalize variants and drugs, classify reported responses, and reconcile duplicate claims with source spans for expert review.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Oncology Variant–Treatment Evidence Extraction

## Overview

This skill extracts reported associations among variants, treatments and cancer types from published oncology abstracts. It preserves study context and exact supporting text so experts can check each association and compare conflicting findings. Expert review verifies the extraction without establishing a clinical treatment recommendation.

## When to Use This Skill

- Screen oncology abstracts for reported links between a molecular alteration, a treatment and a cancer subtype.
- Curate evidence of sensitivity, resistance or lack of association for a research question.
- Reconcile variant aliases, drug synonyms and overlapping reports before summarizing the literature.
- Prepare source-linked claims for expert review or audit an existing extraction.

## Core Capabilities

1. **Preserve publication identity.** Retain the PMID, DOI, title, publication date and source URL when available. Assign a local source ID if identifiers are missing. Keep the original title and abstract unchanged for span checks. Flag missing abstracts and conflicting identifiers before extraction.

2. **Establish the relation.** Identify the variant-defined population or model, cancer subtype, treatment arm and reported outcome. Link mentions across sentences only when they refer unambiguously to the same group. Exclude background mentions, eligibility criteria alone and unrelated combinations of entities. Keep pooled results at the reported group level. Never assign a pooled response to each variant or tumor type separately.

3. **Normalize without losing detail.** Preserve each source phrase alongside its normalized value, mapping source, version when available and status (`resolved`, `ambiguous` or `unmapped`).
   - Map the gene to an approved HGNC symbol when unambiguous. Retain the alteration type and any reported HGVS notation or reference sequence. Never infer a transcript, genome build or nucleotide change from protein shorthand.
   - Resolve drug aliases to generic ingredients and, when verified, a vocabulary ID such as an RxNorm identifier. Keep combination regimens intact and distinguish comparator drugs from the intervention. Leave class-only mentions at class level.
   - Preserve cancer site, histology and subtype. Map to a supplied cancer vocabulary only at the specificity supported by the text. Leave uncertain identifiers null and flag the ambiguity.

4. **Anchor every claim.** Capture the shortest verbatim spans that jointly establish the three entities, their relationship and the outcome, including negation and qualifiers. Record the source ID, field (`title` or `abstract`) and zero-based character offsets with an exclusive end. Count Unicode code points in the unchanged field. Verify that each slice equals its quote and that the spans support the same claim.

5. **Classify the reported response.** Record the endpoint, comparator, time point, treatment line and effect estimate as reported. Keep clinical observations, preclinical results and hypotheses distinct. Use one direction per endpoint and group.
   - `sensitivity` or `resistance` requires an explicit link between the alteration and increased or decreased treatment activity. Preserve whether resistance was primary or acquired when stated.
   - `response_observed` or `nonresponse_observed` describes an outcome in a treated case or group without inferring that the variant predicts it.
   - `no_association_reported` requires an explicit finding of no association for the tested endpoint. Preserve statistical uncertainty. A nonsignificant comparison alone cannot establish equivalence.
   - `unclear` covers an explicit relationship with indeterminate direction. Route speculative claims to review separately from observed outcomes. If an initial response precedes acquired resistance, record both with their respective time points.

6. **Reconcile duplicates.** Match publications by PMID or DOI and check title and date when identifiers are incomplete. Within a publication, combine repeated claims only when variant, regimen, cancer, cohort, comparator, endpoint, timing and direction agree. Retain every supporting span. Link possible repeat reports of a cohort by trial ID or study details, preserving each publication. Keep discordant results separate and flag them for review. Report publication counts separately from confirmed independent cohorts.

7. **Validate with an expert.** Check source links, span boundaries, entity mappings and label consistency before review. Have an oncology or molecular pathology expert compare claims against the original abstracts and inspect a sample of exclusions for missed relations. Record the decision, rationale and any corrections while retaining the original extraction. Escalate unresolved disagreements for adjudication. Keep unreviewed records `pending` and reserve `accepted` for documented expert decisions.

## Inputs / Outputs

**Inputs**

- Published abstracts with titles and available identifiers, or PMIDs or URLs from which to retrieve them.
- Optional inclusion criteria, target variants or therapies, versioned terminology mappings and prior review decisions.

**Outputs**

Return a structured table or JSON records with one row per distinct claim per publication. Use null for unavailable values. Keep the following fields together or link them by stable IDs.

| Record | Required content |
| --- | --- |
| Source | Source ID, PMID, DOI, title, date, URL and a reference to the exact text used |
| Claim | Claim ID, source ID, raw and normalized variant, regimen and cancer, mapping details, study context, cohort and treatment arm |
| Outcome | Endpoint, comparator, time point, treatment line, reported result, direction and uncertainty |
| Evidence | Claim ID, source field, start, end and verbatim quote for each span |
| Review | Claim ID, duplicate or cohort links, conflict flags, status, expert decision details and correction history |

Include a summary of screened publications, missing abstracts, exclusions by reason, distinct claims and review status counts. If no claim qualifies, return an empty claim set with the screening summary. Keep pending, disputed and rejected records separate from accepted research associations.

## References

- [Variantscape: retrospective study of large language model-based extraction of variant-treatment-cancer associations from published oncology abstracts](https://pubmed.ncbi.nlm.nih.gov/43243292/). [BMJ Open](https://bmjopen.bmj.com/content/16/12/e119245), 26 December 2026. PMID 43243292.
