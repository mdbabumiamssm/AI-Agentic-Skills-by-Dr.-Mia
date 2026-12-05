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
description: 'Audit oncology care-plan assumptions, missing prerequisites, and mandatory duties through a MedLean-informed Lean 4 and Z3 research workflow with traceable verification results.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# MedLean Formal Care Plan Verification

## Overview

This skill develops a research audit of oncology care plans using the MedLean separation between offline guideline compilation and online formal verification. It connects language-model extraction with explicit assumptions, missing-evidence checks, mandatory-duty accounting, and auditable results. Formal consistency with encoded rules does not establish clinical correctness, treatment efficacy, or suitability for an individual patient.

## When to Use This Skill

- Investigating whether a proposed care plan depends on undocumented prerequisites or contraindication assessments.
- Checking for mandatory clinical duties omitted from a model-generated plan.
- Preparing a reproducible Lean 4 and Z3 research implementation of guideline constraints.
- Reviewing guideline conflicts, encoding coverage, or apparent certification achieved through conservative omission.
- Explaining a verifier result to clinical and technical reviewers with evidence traceability.

## Core Capabilities

1. **Review the complete framework before implementation.** Read the versioned paper, definitions, algorithm, experiments, limitations, and appendices; inspect any available implementation and its build instructions. Record the reviewed versions and unresolved discrepancies. If full text or implementation artifacts are unavailable, produce a design-only audit and list blockers; do not infer executable semantics from the abstract or invent a repository or command. The paper evaluates synthetic structured cases, so its results do not validate extraction from raw clinical records. See the [full framework](https://arxiv.org/html/2612.06157v1).

2. **Define a bounded research contract.** Select the cancer setting, guideline edition, patient-state snapshot, candidate plan, and consultation questions. Record intended coverage and explicit exclusions. Use authorized, de-identified or synthetic inputs. Treat the 15-minute target as a bounded review or execution against an existing setup; a new guideline library and proof development require separate work. Return a useful incomplete report when prerequisites exceed that budget.

3. **Represent facts and assumptions transparently.** Preserve confirmed true, confirmed false, and unknown evidence. For each extracted fact, retain its source location, timestamp, units where relevant, and review status. Distinguish a documented negative result from silence in the record. Flag contradictory, stale, or ambiguous evidence for adjudication instead of resolving it through model confidence. Keep inferred facts separately labeled until their derivation is reviewed.

4. **Compile traceable constraints.** Record each rule's applicability, prerequisites, exclusions, action, duty flag, alternative group, and guideline provenance. Maintain a coverage ledger for unencoded material and local assumptions. Require an explicit interpretation decision for ambiguous prose; do not silently convert a recommendation into a mandatory duty. Keep conflicting guideline passages visible and avoid combining editions without a documented policy.

5. **Audit the formal implementation.** Use the reviewed compiler and Z3 audit to investigate negative-default leaks and contradictions. Save counterexamples with rule and input identifiers. Distinguish encoding defects from source disagreements before changing rules. Pin toolchain versions and retain build, proof, and solver logs; inspect proof gaps and additional axioms. Solver timeout, unknown, parsing failure, or missing dependencies mean inconclusive execution, never a passing result. A solver check alone is not a Lean proof.

6. **Check the whole plan.** Audit all active rules, including duties absent from proposed actions. MedLean uses notApplicable, blocked, approved, and deferred row statuses; action aggregation must preserve alternative-pathway semantics and independent safety vetoes. Its exact gate checks unsafe actions, blind releases, omitted duties, missing checks, and extraneous checks; consultation accountability adds target judgments. Reuse the reviewed implementation rather than approximating these semantics with an informal Boolean filter. See the [method and definitions](https://arxiv.org/html/2612.06157v1).

7. **Revise with evidence and validate boundaries.** Provide actionable changes tied to rule IDs and source facts. Never invent a test result to clear a prerequisite. Set a finite revision budget, preserve every candidate, and rerun after changes. Validate with synthetic cases covering an unknown prerequisite, a confirmed exclusion, an omitted duty, an independent veto despite an eligible pathway, an unknown action ID, and an unanswered consultation target. Predeclare expected outcomes and report discrepancies. Preserve the original verdict when filtering a plan; attach any new verdict to the exact revised artifact.

8. **Present qualified, auditable findings.** Report execution as completed, incomplete, or failed separately from formal pass or fail. Reserve a formal pass for actual verifier output over identified inputs and rules. Mark unmodeled constraints and unresolved clinical interpretation as outside the certificate. Request qualified clinical review of applicability and patient-specific decisions; this workflow does not authorize treatment. Report consultation coverage separately so a sparse or empty plan cannot be mistaken for a complete answer.

## Inputs / Outputs

**Inputs**

- Versioned paper and available implementation, plus accessible guideline passages with edition and page or section identifiers.
- Structured patient facts or source records for reviewed extraction, proposed actions, requested checks, and consultation targets.
- Action vocabulary, encoded rules, local assumptions, coverage ledger, and available Lean 4/Z3 environment.
- Research scope, revision limit, and execution time budget.

**Outputs**

- Review manifest: source versions, implementation revision, input identifiers, tool versions, and framework-review gaps.
- Evidence and rule ledger: facts, provenance, unknowns, assumptions, conflicting interpretations, and coverage exclusions.
- Audit table: rule ID, governed action or duty, evidence references, status, reason, missing prerequisite, and suggested correction.
- Verification record: commands actually executed, exit status, proof/solver results, counterexamples, and pre/post-revision plan identifiers.
- Final report: execution status, scoped formal verdict, unresolved duties and checks, consultation-target coverage, and clinical-review needs.

A valid report must trace each substantive finding to evidence or an explicitly labeled assumption. If verification could not run, return an incomplete or design-only report with concrete blockers and no certificate. Include the statement: **“This result establishes only consistency with the identified encoded rules and supplied facts; it does not establish clinical correctness.”**

## References

- [MedLean: A Modest Step Toward Reviving Formal Medical Verification as a Safety World Model in the Era of MLLMs, arXiv:2612.06157v1](http://arxiv.org/abs/2612.06157v1) — source finding, submitted December 3, 2026; [complete framework and appendices](https://arxiv.org/html/2612.06157v1).
