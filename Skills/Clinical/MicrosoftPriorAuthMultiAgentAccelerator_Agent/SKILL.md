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
name: 'microsoft-prior-auth-multi-agent-accelerator'
description: 'Guide payer-side prior authorization review using Microsoft Azure multi-agent patterns, Foundry-hosted agents, MCP healthcare data access, audit trails, and human oversight.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Microsoft Prior Auth Multi-Agent Accelerator

## Overview

Use this skill to evaluate, adapt, or explain the Microsoft Prior Authorization Multi-Agent Solution Accelerator for payer-side AI-assisted prior authorization review. It focuses on the accelerator's multi-agent architecture, gate-based decision rubric, healthcare MCP data access, confidence scoring, auditability, and human-in-the-loop review patterns for enterprise clinical operations.

## When to Use This Skill

- Designing a payer-side prior authorization workflow using Microsoft Agent Framework or Azure AI Foundry-hosted agents.
- Comparing multi-agent prior authorization patterns against existing utilization management or clinical review operations.
- Mapping compliance, clinical, coverage, and synthesis responsibilities into separate review agents.
- Planning an Azure Container Apps deployment using `azd` for a prior authorization accelerator.
- Creating governance, audit trail, confidence scoring, or human oversight requirements for AI-assisted authorization review.
- Explaining how healthcare MCP access can support evidence retrieval during authorization review.

## Core Capabilities

1. **Architecture orientation** - Identify the accelerator's four-agent pattern: Compliance, Clinical, Coverage, and Synthesis agents coordinated for payer-side review.
2. **Review rubric mapping** - Translate gate-based decision logic into explicit review checkpoints for compliance, clinical necessity, benefit coverage, and final synthesis.
3. **Healthcare data access planning** - Describe how MCP-based healthcare data access can be used to retrieve records, coverage details, and policy context needed by review agents.
4. **Confidence and escalation design** - Use confidence scoring and uncertainty thresholds to decide when a case should move to human review.
5. **Audit trail requirements** - Capture inputs, retrieved evidence, agent outputs, rubric outcomes, confidence scores, and final reviewer actions for traceability.
6. **Azure deployment fit check** - Assess whether Azure Container Apps, Azure Developer CLI deployment, and Foundry-hosted agents fit the target enterprise environment.
7. **Clinical operations adaptation** - Convert the reference accelerator into an implementation plan that respects payer policies, clinical review workflows, and oversight responsibilities.
8. **Solution accelerator implementation** - Apply the Microsoft Agent Framework accelerator architecture with four Azure AI Foundry Hosted Agents: Compliance, Clinical, Coverage, and Synthesis, plus gate-based review rubrics, MCP healthcare data access, confidence scoring, audit trails, human-in-the-loop controls, and `azd` deployment to Azure Container Apps.
9. **OncoClaim chemotherapy coverage-review case study** - Examine its expert-informed policy interpretation: physician think-aloud procedures informed a predefined workflow combining LLM record interpretation with rule-based notice filtering and drug-level coverage aggregation. Its intermediate criterion judgements include evidence line numbers; the professional study displayed prose rationales, not original notices or criterion-level judgements. For adaptation, link coverage rationales to record evidence and applicable policy wording, version, and source; these verification interfaces were proposed, not validated. Distinguish missing or conflicting evidence from unmet criteria, retain indeterminate assessments, and route clinician–system disagreements to human adjudication with documented evidence checks and final reviewer decisions; some initially correct judgements became incorrect after reviewing AI outputs, but the study could not isolate the effect of explanation content. Keep payer coverage eligibility separate from clinical treatment recommendations. The study used Korean HIRA reimbursement notices and single-institution records for selected palliative gastrointestinal cancers, within a retrospective claims-review context; its study-defined indeterminate category is not an official HIRA outcome. Other jurisdictions, payers, and prospective authorization workflows require local policy mapping and external validation. See OncoClaim in References.

10. **OncoClaim evaluation and expert review** - Procedures were elicited from five physicians through think-aloud sessions and reviewed by two additional specialists. Assess drug-level coverage classification accuracy on medical-record-based and deliberately evidence-removed cases against direct classification and a single prompt containing the expert procedure; examine variation by cancer type, incomplete-information handling, and processing time. The separate professional evaluation measured judgement accuracy before and after fixed AI assessments and explanations, including correct-to-incorrect changes; these are coverage-review outcomes, not evidence of treatment appropriateness or prospective authorization benefit. For local adaptation, retain the HIRA policy grounding described above, record the policy version and effective date applicable to each case, and require human adjudication of unsupported or disputed eligibility assessments. See OncoClaim in References.

11. **PA-RA-Bench** - Consider PA-RA-Bench for external evaluation of rheumatoid arthritis prior authorization workflows. Before using the dataset or including executable examples, verify and document its availability and permitted uses. For each case, record the payer policy version and effective date applicable on the request date. Extract and cite record evidence for each criterion, distinguish missing documentation from unmet criteria, and measure criterion-level agreement with reviewer judgments. Report false approvals and false denials separately against adjudicated decisions. Escalate incomplete or disputed cases to a reviewer and require human adjudication for all consequential decisions.

12. **Rheumatoid arthritis decision review** - In local evaluations informed by PA-RA-Bench, test scenarios with missing documentation and measure overall decision agreement against adjudicated outcomes. Trace each inappropriate denial to the relevant policy criterion and check for overlooked evidence or missing documentation treated as a failed criterion. Escalate every ambiguous case to a human reviewer before issuing a decision.

13. **Rheumatoid arthritis test scenarios** - With PA-RA-Bench as a candidate evaluation reference, test otherwise identical requests before and after a policy change. Verify the policy version applied on each request date. Repeat with a required document missing and with conflicting evidence. Check that each criterion cites the relevant record passages or identifies the evidence gap and that ambiguous cases reach a human reviewer. Against adjudicated reference decisions, count erroneous approvals, erroneous denials, and appropriate deferrals separately. Count a deferral as appropriate only when the reference decision also calls for deferral.

## Inputs / Outputs

**Inputs**

- Prior authorization case context, including requested service, diagnosis, patient history, payer policy, and coverage information.
- Existing clinical operations workflow, escalation rules, and human reviewer responsibilities.
- Target Azure environment assumptions, including Azure AI Foundry, Azure Container Apps, and Azure Developer CLI readiness.
- Compliance, audit, privacy, and governance requirements for AI-assisted healthcare review.

**Outputs**

- A concise architecture summary of the Microsoft multi-agent prior authorization pattern.
- A case-review workflow assigning responsibilities to Compliance, Clinical, Coverage, and Synthesis agents.
- A gate-based decision rubric with required evidence, confidence handling, and human escalation criteria.
- An implementation or evaluation checklist for Azure deployment and clinical operations adoption.
- An audit trail schema or checklist covering evidence, agent reasoning summaries, decisions, confidence scores, and reviewer actions.

## References

- Microsoft Prior Authorization Multi-Agent Solution Accelerator: https://github.com/microsoft/Prior-Authorization-Multi-Agent-Solution-Accelerator
- OncoClaim: an Expert-Informed LLM-based Clinical Decision Support System for Chemotherapeutic Agent Coverage Decisions. Methods: https://link.springer.com/article/10.1007/s10916-026-02497-9
- OncoClaim, PubMed record (PMID 43139994; published December 5, 2026): https://pubmed.ncbi.nlm.nih.gov/43139994/
- Benchmark for evaluating large language models in rheumatoid arthritis prior authorization: PA-RA-Bench. https://pubmed.ncbi.nlm.nih.gov/43226289/
