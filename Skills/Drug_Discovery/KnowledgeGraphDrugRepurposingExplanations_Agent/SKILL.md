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
name: 'knowledge-graph-drug-repurposing-explanations'
description: 'Audit a proposed drug repurposing mechanism by tracing knowledge graph paths from drug to disease, checking each claim against its source, and separating predictions, mechanistic evidence, and clinical findings.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Knowledge Graph-Grounded Drug Repurposing Explanations

## Overview

Trace a proposed drug–disease relationship through molecular targets and pathways, then check whether the cited evidence supports each step. The audit shows where the explanation departs from the graph, where studies disagree, and which parts of the proposed mechanism remain hypothetical.

## When to Use This Skill

- Explain why a computational screen nominated a drug for a new indication.
- Check a model-generated rationale for unsupported entities, reversed relationships, or missing causal steps.
- Compare competing mechanisms for the same drug–disease pair or investigate conflicting reports.
- Determine whether evidence for a molecular effect extends to outcomes in the proposed patient population.

## Core Capabilities

1. **Define the hypothesis.** Record the drug, proposed indication, disease subtype, and expected outcome. Split any supplied explanation into independently checkable claims. Keep the model score and original rationale separate from evidence collected during the audit.
2. **Resolve entity identities.** Map drug, target, pathway, and disease names to stable identifiers where available, such as ChEMBL, UniProt, Reactome, and MONDO accessions. Preserve distinctions between parent drug and metabolite, gene and protein, and disease and subtype. Leave ambiguous mappings unresolved.
3. **Trace the graph paths.** Assign an ID to each edge and record its subject, predicate, object, direction, effect sign if known, and source record. Preserve the recorded direction even when traversing an edge backward. If no graph is supplied, build a small edge list from accessible records and label it as reconstructed. Exclude the candidate treatment claim itself from the evidence used to explain it.
4. **Verify each claim.** Match the claim to its edge IDs, follow each record to the underlying study or curated assertion, and locate the relevant result, figure, table, or record field. Compare the entities, effect, species, tissue, exposure, and endpoint with the claim. Record what the source actually measured. If a study reports binding alone, retain `binds` and mark any claimed inhibition as unverified.
5. **Look for counterevidence.** Search using entity aliases and terms for opposite effects, null results, and failed replication. Group records derived from the same study. Compare study designs and contexts before calling findings contradictory. Report null results separately from opposite effects and retain unresolved disagreements with citations to both sides.
6. **Test the complete explanation.** Check whether each step supplies the direction of effect required by the next. Pathway membership alone leaves the effect on pathway activity unknown. Flag any inferred bridge across tissues, species, or disease subtypes. A path reconstructed after prediction can suggest a rationale. Attribute it to the model only if the prediction trace documents its use.
7. **Separate the conclusions.** State the computational hypothesis, the mechanistic steps established in the studied context, and the human clinical findings independently. Reserve an established mechanism for a causal sequence supported by direct evidence in the stated context. For clinical claims, check the indication, population, comparator, and reported outcome. Trial registration alone establishes only that a study was registered.

## Inputs / Outputs

**Inputs**

- Required drug and proposed disease or indication, supplied directly or identifiable in a prediction or explanation.
- Optional model output, graph snapshot and version, edge provenance, literature, target or pathway constraints, population, endpoint, and evidence cutoff date.

**Outputs**

- **Path map.** List normalized entities and ordered edge IDs for each proposed route. Distinguish supplied edges, reconstructed edges, and missing links. Return a partial path when the sources leave a gap.
- **Claim audit.** Use one row per claim and source. Include a row for each unsourced claim.

  | Claim ID and wording | Edge IDs | Source link or ID and locator | Evidence type and context | Observed result | Verdict and reason |
  | --- | --- | --- | --- | --- | --- |

  Use `supported` for a direct match, `partial` for narrower evidence, `contradicted` for an incompatible finding under comparable conditions, and `unverified` for insufficient or inaccessible evidence. Preserve separate rows when sources disagree.
- **Research summary.** Cite claim IDs beside each mechanistic statement. Identify the strongest supported step, the first unresolved link, competing explanations, and any relevant clinical results. Record sources searched, search date, and access limits. If evidence is missing, state what remains unknown and what finding would resolve it. Keep the conclusion within the scope of the evidence and avoid treatment recommendations.

## References

- [A knowledge graph-grounded framework for faithful mechanistic explanation in computational drug repurposing](https://pubmed.ncbi.nlm.nih.gov/43186569/) (PMID 43186569).
- [Systematic integration of biomedical knowledge prioritizes drugs for repurposing](https://pubmed.ncbi.nlm.nih.gov/28936969/) (PMID 28936969).
