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
name: 'biomcp-cross-database-evidence-retrieval'
description: 'Use the BioMCP CLI or MCP server to link PubMed articles, ClinicalTrials.gov studies, ClinVar assertions and openFDA labels in a reproducible evidence table with source dates, conflicts and gaps.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# BioMCP Cross-Database Biomedical Evidence Retrieval

## Overview

Use BioMCP to trace a biomedical question across publications, trial registrations, variant assertions and drug labels. Preserve the identifiers, dates and source fields behind each observation so a reviewer can repeat the search and distinguish documented links from possible matches.

## When to Use This Skill

- Find publications tied to a registered trial or trace a paper back to its study and eligibility criteria.
- Check which allele, condition and assertion type a variant record describes.
- Compare a study population with the wording in a specific product label.
- Reproduce a search, explain conflicting records or identify gaps in coverage.

## Core Capabilities

1. **Discover the interface.** Match commands and tool schemas to the installed CLI or connected server.
2. **Resolve identifiers.** Preserve the original input and verify each mapping before joining records.
3. **Search and retrieve.** Apply source-specific filters, follow pagination and open the underlying records.
4. **Reconcile evidence.** Distinguish duplicate reports, differences in scope, genuine conflicts and missing data.
5. **Document the result.** Return an evidence table and the query history needed to reproduce it.

### Check the interface

Use only public search terms and identifiers. Even a local BioMCP process can send queries to remote databases. Keep patient details and credentials out of requests and logs.

The examples use BioMCP v1.0.4. For a new local installation, if authorized, use `uv tool install 'biomcp-cli==1.0.4'`. For an existing installation, check `biomcp --help`, `biomcp version` and the relevant subcommand's `--help`. Use `biomcp source` to inspect the catalog. If another release exposes different flags or response fields, follow its help and record the version used.

For MCP, use an existing connection, the hosted endpoint `https://biomcp.org/mcp` or a local stdio client configured with `biomcp mcp-config` to run `biomcp serve`. Record the server version from initialization when available. Inspect `tools/list` and follow the advertised schemas.

In compact mode, send these inputs separately, each to the named tool in the first column. Replace the tool name with the discovery result if it differs.

| Tool | Input | Purpose |
| --- | --- | --- |
| `search_tools` | `{"query":"search clinical trials by condition"}` | Find candidate tools |
| `search_tools` | `{"name":"trial"}` | Inspect the selected input schema |
| `call_tool` | `{"name":"trial","arguments":{"action":"search","search":{"condition":"melanoma","intervention":"vemurafenib","limit":5}}}` | Retrieve a bounded page |

If the client lists entity tools directly, pass the inner `arguments` object to the selected tool. For a single `biomcp` tool, inspect its `args` schema. If MCP is unavailable, use the CLI and identify that route in the output.

### Normalize and link records

| Input | Checks before linking |
| --- | --- |
| Publication | Strip a DOI resolver prefix, preserve the original DOI and distinguish PMID from PMCID. Verify aliases against the article metadata. |
| Study | Normalize to uppercase `NCT` plus eight digits, retaining leading zeros. Check the paper's registration number or the registry's PMID and reference type. A background citation alone does not establish a results report. |
| Variant | Keep the gene symbol, transcript accession and version, HGVS change and assembly for genomic coordinates. Resolve candidate alleles before assigning a ClinVar Variation ID. Keep VCV variant aggregates, RCV condition records and SCV submissions distinct. |
| Drug | Record the submitted name, matched ingredient, formulation, product and label identifier. Check alternatives before selecting a label. |

Use `explicit` for a documented cross-reference, `candidate` for a match based on shared terms or protein change, and `unresolved` when multiple identities remain. Record the field supporting each link. A protein change alone can correspond to multiple nucleotide changes.

### Public example 1 — Trace BRIM-3 from the literature to the registry

Search both sources independently. Use the known public IDs below to check the links even if the search ranking changes.

```sh
biomcp --format json search article 'BRAF V600E melanoma' --source pubmed --drug vemurafenib --limit 5
biomcp --format json search trial --source ctgov --condition melanoma --intervention vemurafenib --limit 5
biomcp --format json get article 21639808 24508103
biomcp --format json get trial NCT01006980 --section references --section eligibility
```

Check both PubMed records for `NCT01006980`. Keep the initial report and extended follow-up as two publications linked to one trial. Separate V600E and V600K subgroup observations in the follow-up. For an outcome comparison, retrieve the trial's `outcomes` and `results` sections separately to distinguish planned measures from posted results.

### Public example 2 — Check the allele and product label

```sh
biomcp --format json search variant --gene BRAF --protein V600E
biomcp --format json get variant clinvar:13961 clinvar --clinvar-kind vcv
biomcp --format json variant assertions clinvar:13961 --source clinvar --kind scv --limit 5
biomcp --format json get drug vemurafenib --source openfda-label --section label --label-section indications_and_usage
```

Verify that Variation ID `13961` describes `NM_004333.6(BRAF):c.1799T>A (p.Val600Glu)`. Where a paper reports only BRAF V600E, label the link to this allele as a candidate. Keep V600K separate. Compare the selected label's indication wording with the study criteria and record the label version. A current label cannot establish the wording in effect when the trial enrolled.

### Page through results and report gaps

- Inspect `status`, `sources`, `incomplete`, `page` and `result.items` where present. Check which source answered and which sections returned data. Record any automatic query expansion.
- Select the pagination step in `next` for the current query or section. Preserve the supplied filters, offsets and tokens. Article searches may carry `--pool`, trial searches may carry `--next-page`, and individual record sections can page independently. In compact MCP mode, pass the step's `name` and `arguments` to `call_tool`.
- Stop at exhaustion, the agreed limit, a repeated continuation or the time budget. Flag unfinished searches as partial and include the last successful page and resume point. If a token expires, restart the original query as a separate run.
- Report `no_matches` only for a successful empty search. Use `not_found` for a confirmed missing ID, `not_reported` for an absent field and `unavailable` for failed or disabled sources. Respect retry delays and retry transient failures only within budget. Never turn a retrieval failure into a negative finding.
- Compare the same population, endpoint, analysis date and units before flagging a conflict. For ClinVar, compare submissions within the same condition and classification type. Separate germline pathogenicity, somatic clinical impact and oncogenicity. Preserve conflicting values, review status, evaluation dates and accessions side by side.

## Inputs / Outputs

**Inputs** include the research question, public identifiers or search terms, requested sources, date bounds, inclusion criteria and any page or record limit. Clarify an ambiguous allele or product when it would change the answer. Otherwise retain the alternatives.

**Query log** — Give each request a query ID. Record the interface and version, UTC retrieval time, exact command or tool arguments with secrets removed, source, filters, page information, counts, warnings and stop reason. Record the database release or last refresh separately from the record date. Use `unknown` when the source omits a date.

**Evidence table** — Return one row per source observation. Use the following columns in Markdown or CSV.

```csv
query_id,source,record_id,record_version,source_url,field,context,observation,related_id,link_basis,link_status,record_date_type,record_date,database_updated,retrieved_utc,status,conflict_group
```

Use publication date for articles, last update posted for trials, last evaluated for assertions and effective date for labels when supplied. Preserve date precision. Deduplicate repeated pages by source, versioned ID, field and context. Retain distinct submissions, analyses and conflicting observations.

**Review** — Check that each row traces to a query and source record, each requested source has a recorded outcome, and every unresolved link or coverage limit is visible. Summarize retrieved facts separately from interpretation. Do not infer individual eligibility, diagnose disease, assign a new variant classification or recommend treatment.

## References

- [BioMCP repository and setup](https://github.com/genomoncology/biomcp)
- [BioMCP v1.0.4 CLI commands](https://github.com/genomoncology/biomcp/blob/v1.0.4/docs/reference/commands.md) and [MCP tool schemas and modes](https://github.com/genomoncology/biomcp/blob/v1.0.4/docs/reference/mcp-tools.md)
- [BRIM-3 registry record, NCT01006980](https://clinicaltrials.gov/study/NCT01006980)
- [BRIM-3 initial report, PMID 21639808](https://pubmed.ncbi.nlm.nih.gov/21639808/) and [extended follow-up, PMID 24508103](https://pubmed.ncbi.nlm.nih.gov/24508103/)
- [ClinVar BRAF p.Val600Glu, Variation ID 13961](https://www.ncbi.nlm.nih.gov/clinvar/variation/13961/)
