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
name: 'medlean-formal-care-plan-verification'
description: 'Audit oncology care plans against provenance-tracked formal rules using a MedLean-oriented workflow for missing evidence, contraindications, mandatory duties, and clinician review.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# MedLean Formal Care Plan Verification

## Overview

This research-oriented skill prepares and audits oncology care plans using structured evidence and provenance-tracked guideline rules. MedLean pairs an offline Lean 4 compiler and Z3 auditor with an online verifier to detect unsafe proposals and omitted duties. Formal conclusions apply only to the encoded rules and supplied facts; a qualified clinician must review their clinical interpretation.

## When to Use This Skill

- Review a proposed oncology plan for unresolved prerequisites or contraindications.
- Check mandatory duties that may be absent from a generated plan.
- Prepare guideline passages and patient facts for formal encoding.
- Investigate rule conflicts, missing-evidence defaults, or incomplete guideline coverage.
- Reproduce a MedLean experiment when authenticated implementation artifacts are available.

## Core Capabilities

1. **Establish evidence and implementation scope.** Read the versioned paper and inspect any supplied implementation. At authoring on 2026-12-05, the inspected arXiv abstract and HTML did not identify a MedLean repository or downloadable implementation; availability remains unverified. Do not mistake repositories cited as related work for MedLean. Require a traceable repository or artifact, license, revision, build instructions, and input schema before claiming execution. Otherwise produce a preparation-only audit labeled `not_executed`, with certification `not_assessed`.

2. **Register guideline provenance.** Record each guideline's organization, title, edition, section, page, retrieval date, and artifact fingerprint when available. Use authorized source material and preserve the exact passages supporting candidate rules. Document the intended cancer, stage, treatment setting, and institutional scope. Flag unresolved edition conflicts or missing institutional procedures; do not invent a resolution or silently combine incompatible editions.

3. **Prepare reviewable patient facts.** Extract canonical fact keys with explicit positive, negative, or unknown evidence states. Attach source location, observation time, units where relevant, and extraction-review status. Missing documentation never establishes a negative result. Preserve contradictory observations for adjudication, treating the affected fact as unresolved until reviewed. Keep patient material within the authorized environment; web retrieval is for public sources, not identifiable records.

4. **Specify and audit candidate rules.** Map each rule to applicability conditions, prerequisites, exclusions, an action, mandatory-duty status, and its source passage. Mark incomplete or unsupported mappings explicitly. In an available implementation, inspect documented pathway-group semantics before encoding alternatives; never let an indication erase an independent contraindication. Review solver counterexamples and translation discrepancies with a domain reviewer. Separate an encoding defect from a contradiction already present in the source guideline.

5. **Run a bounded verification workflow.** Inspect the supplied project's documented commands instead of guessing a MedLean CLI. Record dependency versions, artifact revisions, command results, proof-check status, and solver timeouts. Reject incomplete proofs or unreviewed assumptions as grounds for certification. Audit the whole relevant rule library, including duties absent from the proposal. Maintain separate results for unsafe proposals, unresolved evidence, omitted duties, requested checks, and consultation targets. A solver timeout, build failure, unsupported input, or unknown action is an unresolved result, never a pass.

6. **Revise with traceable accountability.** Translate findings into proposed action and evidence-request changes, each tied to a rule and patient fact. Keep original facts immutable unless new source evidence justifies a correction. Preserve an explicit target list so deleting difficult actions cannot disguise an unanswered consultation. Re-run verification after changes and report the exact plan version checked. Stop after two revision attempts or at the time budget, retaining unresolved findings for clinician review. These are workflow bounds, not a promise that compilation or clinical adjudication finishes within 15 minutes.

7. **Communicate bounded conclusions.** Present evidence gaps and required review decisions before any certification label. Distinguish formal execution, guideline coverage, extraction reliability, and clinical suitability. Certification must come from the executed verifier for the specific plan and inputs; an LLM explanation or manual checklist cannot substitute for it. This workflow produces an audit and proposed revisions, not treatment orders.

## Inputs / Outputs

### Required inputs

- De-identified patient facts or authorized records, with source references and assessment time.
- Proposed plan, standardized action identifiers where available, and explicit consultation targets.
- Versioned guideline materials or a reviewed rule library with provenance and coverage boundaries.
- For executable verification: authenticated implementation artifacts, documented interfaces, compatible Lean 4/Z3 dependencies, and a reproducible build or verified executable.

### Required output

Return a structured audit with these fields; the field names below are this skill's reporting contract, not a claimed MedLean API:

| Field | Required content |
| --- | --- |
| `mode` | `executed` or `preparation_only`, with reason |
| `scope` | Clinical setting, guideline editions, covered and excluded topics |
| `provenance` | Rule-source anchors, patient evidence references, artifact revisions |
| `facts` | Canonical values, unknowns, conflicts, and review status |
| `rule_findings` | Rule/action identifiers, observed status, evidence, explanation |
| `plan_findings` | Unsafe proposals, unmet duties, missing evidence, unresolved targets |
| `execution` | Commands, versions, logs or log references, failures and timeouts; `not_executed` when unavailable |
| `certification` | `pass`, `fail`, or `not_assessed`; exact checked plan, scope, and verifier evidence |
| `proposed_revisions` | Traceable changes and remaining questions for the clinician |
| `review` | Extraction, rule-encoding, and clinical review status; no inferred sign-off |

Within 15 minutes, deliver either a supported execution report or a clearly incomplete preparation report identifying the next prerequisite. Workflow completion does not require a passing care plan. Do not assign `pass` when provenance, coverage, or executable verification needed for that claim remains unresolved.

### Evaluation boundary

The paper reports 1,861 rules across four NCCN/CSCO lung and gastric guidelines and 23 machine-checked theorems. Its 428 online cases are synthetic structured vignettes evaluated with DeepSeek-V4.1-Flash and GPT-6.2-Astra; raw-record extraction and real-patient efficacy are not established. The paper also reports incomplete guideline coverage and absence of independent blinded oncologist review. Treat its results as research evidence, not deployment validation or a guarantee for another model, guideline edition, or patient population. See the versioned paper, especially Sections 4–5, in References.

## References

- [MedLean: A Modest Step Toward Reviving Formal Medical Verification as a Safety World Model in the Era of MLLMs](http://arxiv.org/abs/2612.06157v1) — supplied source finding; version 1, submitted December 3, 2026.
- [MedLean full text, version 1](https://arxiv.org/html/2612.06157v1) — methodology, experimental scope, and limitations; inspected December 5, 2026. No MedLean implementation link was identified in the inspected text.
