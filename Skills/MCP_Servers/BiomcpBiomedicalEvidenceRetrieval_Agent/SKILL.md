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
name: 'biomcp-biomedical-evidence-retrieval'
description: 'Use the BioMCP CLI or MCP server to search PubMed, ClinicalTrials.gov, ClinVar and openFDA, normalize identifiers, deduplicate records and report findings with primary links and limitations.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Biomedical Evidence Retrieval with BioMCP

## Overview

Use BioMCP to turn a biomedical research question into reproducible searches and a source-linked evidence table. Keep publications, trial registrations, variant assertions and regulatory records separate so readers can tell which claims each source supports.

## When to Use This Skill

- Set up BioMCP for an agent or verify which sources and search filters an existing connection supports.
- Find publications and registered studies for a condition, intervention or biomarker.
- Check how ClinVar submitters classify a specific allele for a condition or compare FDA labeling with reported events.
- Reconcile overlapping searches or refresh a report while preserving record versions and query history.

## Core Capabilities

1. **Verify the interface.** Use an existing connection when available. For an authorized local installation with uv, run `uv tool install biomcp-cli`. Check `biomcp version`, `biomcp source list` and the relevant command help, such as `biomcp search trial --help`. Confirm each requested source responds with a small query before expanding the search.

   For local MCP, use `biomcp mcp-config` to obtain the client configuration for `biomcp serve`. The hosted endpoint is `https://biomcp.org/mcp`. Inspect the connected server's tool list. With the default compact catalog, call `search_tools` with `{"query":"clinical trials"}`, then with `{"name":"trial"}` to inspect its schema. Pass the following example to `call_tool`.

   ```json
   {"name":"trial","arguments":{"action":"search","search":{"condition":["melanoma"]}}}
   ```

   If the server exposes entity tools directly, send the inner `arguments` object to the named tool. Check each live schema before translating CLI flags to MCP fields.

2. **Normalize search terms.** Retain original terms alongside verified mappings. Preserve PMID digits, uppercase NCT identifiers and remove DOI resolver prefixes for matching. Map brands to ingredients while retaining product and formulation. For variants, record the gene, allele, transcript accession with version and genome assembly when available. If an rsID resolves to multiple alleles, match the requested change before selecting a ClinVar Variation ID. Leave unresolved candidates separate.

3. **Search the relevant sources.** Adapt these examples to the question. The limits bound the first page. The ClinVar example uses the BRAF V600E allele after checking the candidates returned for the rsID.

   ```bash
   biomcp search article --source pubmed --gene BRAF --variant V600E --disease melanoma --limit 5
   biomcp search trial --source ctgov --condition melanoma --variant "BRAF V600E" --status RECRUITING --limit 5
   biomcp get variant rs113488022
   biomcp variant assertions clinvar:13961 --source clinvar --limit 5
   biomcp search drug Zelboraf --source openfda-label --limit 5
   biomcp search adverse-event vemurafenib --reaction pyrexia --limit 5
   ```

   Inspect `status` and each entry in `sources` before interpreting `result`. Use the relevant continuation in `next` until pages run out or the agreed limit is reached. Record any truncation. Count zero matches only when the requested source answered successfully. Report failed, disabled or partial sources separately. Log changes to filters as new queries.

4. **Read and deduplicate records.** Follow the returned detail calls for records you cite. Merge repeat hits using the keys below, retaining every matching query ID. Keep differing versions traceable. Link a publication to a trial only when the records document the connection. Keep both records and avoid counting the same cohort twice.

   | Evidence | Matching key | What to extract and qualify |
   | --- | --- | --- |
   | PubMed literature | PMID, or verified DOI if PMID is missing | Study design, population, outcome and whether only the abstract was reviewed. Check for corrections or retractions. |
   | ClinicalTrials.gov registry | NCT ID | Phase, status, last update and whether results were posted. Separate planned outcomes from observed results. |
   | ClinVar assertions | Accession and version, condition and classification domain | Distinguish variation aggregates (VCV), condition records (RCV) and submissions (SCV). Preserve review status, evaluation date and conflicts within each domain. |
   | openFDA labeling | SPL set ID and version | Verify product, section, effective date and currency warnings. Use the label wording only for the stated indication and population. |
   | openFDA adverse events | FAERS report ID and version | Group revisions under the report ID. Reports can duplicate cases and lack an exposure denominator. Counts cannot establish incidence or causality. |

5. **Link and verify findings.** Cite each claim with the primary identifier and a direct record link. Prefer URLs supplied by the source. For missing links, substitute verified IDs into `https://pubmed.ncbi.nlm.nih.gov/{PMID}/`, `https://clinicaltrials.gov/study/{NCT_ID}` or `https://www.ncbi.nlm.nih.gov/clinvar/variation/{Variation_ID}/`. For openFDA, use `https://api.fda.gov/drug/label.json?search=set_id:{SET_ID}` or `https://api.fda.gov/drug/event.json?search=safetyreportid:{REPORT_ID}` and check the returned ID and version. Flag any link or version you could not verify.

## Inputs / Outputs

- **Inputs** include the research question, public identifiers or search terms, requested sources, date range, eligibility criteria and any limits on records or pages. Keep patient identifiers and credentials out of queries and logs.
- **Query log** records a query ID, UTC retrieval date, interface and available version, source, exact command or MCP arguments, filters, sort order, page limits, pages read, returned counts and source warnings or failures.
- **Evidence table** contains one row per retained record with query IDs, evidence type, primary ID and version, source URL, record date, retrieval date, finding and limitation. Mark missing values explicitly.
- **Summary** groups findings by evidence type, explains disagreements and gives counts before and after deduplication. Identify unsearched sources and gaps in coverage. A successful empty search supports only a statement about the terms, filters and retrieval date used.

## References

- [BioMCP source repository and installation instructions](https://github.com/genomoncology/biomcp)
- [BioMCP tool schemas and MCP invocation examples](https://github.com/genomoncology/biomcp/blob/main/docs/reference/mcp-tools.md)
- [BioMCP command reference](https://biomcp.org/reference/commands/) and [result interpretation](https://biomcp.org/results/)
- [ClinVar allele selection and assertion retrieval](https://biomcp.org/how-to/clinvar-classification/)
- [openFDA drug labels](https://biomcp.org/sources/openfda/) and [FAERS report retrieval](https://biomcp.org/how-to/faers-reports/)
