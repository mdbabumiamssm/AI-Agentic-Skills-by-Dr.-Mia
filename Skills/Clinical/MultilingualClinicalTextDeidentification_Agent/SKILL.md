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
name: 'multilingual-clinical-text-deidentification'
description: 'De-identify Spanish, Catalan, and bilingual clinical notes and use the CARMINA benchmark as a reference to evaluate identifier detection, redaction consistency, residual disclosure risk, and clinical meaning.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Multilingual Clinical Text De-identification and Evaluation

## Overview

Transform authorized clinical narratives for secondary use while preserving the clinical facts needed for the intended task. Follow the CARMINA study’s distinction between identifying sensitive text, categorizing it, and evaluating the final transformation across Spanish, Catalan, and bilingual notes. Inspect the resulting text directly because a partial detection can still leave identifying information visible.

## When to Use This Skill

- Prepare clinical notes for an approved research, annotation, or model evaluation workflow.
- Compare de-identification models, prompts, or rules on the same held-out documents.
- Investigate missed identifiers, inconsistent substitutions, or loss of clinical meaning in one language or across language switches.
- Assess residual disclosure risk before submitting a transformed collection for human review.

## Core Capabilities

1. **Confirm data handling permissions.** Verify the intended use, approved processing environment, permitted models, storage location, and retention rules before reading restricted text. If authorization is unclear, use synthetic examples only. Keep originals, prompts containing notes, intermediate results, and any linkage keys inside the approved environment. Exclude sensitive content from command arguments, logs, and external queries. Use web access only for public references.

2. **Define the transformation policy.** Record which identifiers to remove, generalize, or replace and which clinical facts must survive. Cover patients, relatives, and staff as applicable. Distinguish direct identifiers such as names and record numbers from contextual clues such as a small locality, an unusual occupation, or an exact event date. Flag conflicts between privacy and clinical utility for review.

3. **Locate and classify mentions.** Assign each note to Spanish, Catalan, bilingual, or uncertain and mark language switches where relevant. Detect spans in the original text, including headers, signatures, and copied passages. Retain original character offsets when matching normalized variants. Check Spanish compound surnames and particles such as “de la”, Catalan apostrophes in “d’” or “l’”, and accent variants in both languages. Inspect ambiguous terms in context before masking them.

4. **Apply and verify consistent replacements.** Resolve overlapping spans before editing. Use policy-approved typed placeholders or synthetic replacements, keeping repeated references consistent within the permitted scope. Avoid linking unrelated documents through shared tokens. Check for partially exposed surnames, uncovered aliases, and different people assigned the same unique token. Report inconsistent repeated-mention groups over all repeated groups checked.

5. **Score detection and transformation separately.** With adjudicated reference spans, pair predictions and references one-to-one within each note. Document the relaxed overlap rule and repeat scoring with exact boundaries as a local sensitivity check. Score detection without labels, then require the correct category for typed matches. For each rule, report true positives, false positives, false negatives, precision, recall, and F1 by language and identifier class. Mark undefined metrics as unavailable. Separately check every reference mention for complete policy-compliant transformation in the output.

6. **Assess residual disclosure.** Rescan transformed notes with an independent check and examine combinations of retained clues that could single someone out. Count documents with at least one residual identifier over all documents inspected, separately for direct and contextual risks. Record the language, error type, and severity of each miss. Distinguish detection failures from incomplete replacements. Report sample sizes and flag sparse groups before drawing comparisons across languages.

7. **Check clinical meaning.** Compare source and output for changes to diagnoses, negation, drug names, doses, units, laterality, event order, and clinically relevant intervals. For example, in “No pren 5 mg al dia”, removing “No” reverses the assertion and masking “5” loses the dose. Count reviewed notes with consequential changes and document the reason for each change without quoting patient text.

8. **Route exceptions for manual review.** Have authorized reviewers fluent in the relevant languages inspect flagged notes and a stratified sample of unflagged notes from each language group. Include bilingual passages and disagreements about span boundaries. Obtain clinical adjudication for altered meaning. Hold unresolved cases, correct confirmed errors, and repeat checks on affected outputs. Record review coverage and outstanding decisions. Neither high scores nor a review with no observed misses establishes anonymity, legal compliance, or permission to release data.

## Inputs / Outputs

**Inputs**

- Authorized notes or synthetic fixtures with opaque document IDs, optional language labels, and the intended downstream use.
- Approved identifier policy, replacement scope, handling restrictions, review process, and any acceptance criteria.
- For comparative evaluation, a fixed test set, candidate configurations or outputs, and adjudicated spans with categories and a documented offset convention.

**Outputs**

- A restricted set of transformed notes, kept separate from originals and any authorized re-identification mapping.
- An aggregate report with method and policy versions, matching rules, denominators, language-specific errors, consistency findings, residual risks, and clinical changes. Suppress identifying small groups according to policy.
- A restricted review queue with opaque IDs, span locations, issue types, review decisions, and pending actions. Mark incomplete runs as partial and identify unassessed documents. Without adjudicated labels, report observed audit findings and leave reference-based performance metrics unscored.

## References

- [Clinical text anonymization with large language models: A multilingual benchmark in Spanish and Catalan using CARMINA](https://pubmed.ncbi.nlm.nih.gov/43171960/). *Computers in Biology and Medicine*. PMID 43171960.
