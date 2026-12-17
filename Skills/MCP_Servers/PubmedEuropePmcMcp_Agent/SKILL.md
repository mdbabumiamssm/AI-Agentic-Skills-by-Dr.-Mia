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
name: 'pubmed-europe-pmc-mcp'
description: 'Configure the PubMed MCP server to search PubMed and Europe PMC, verify article identifiers, retrieve permitted full text, trace citations and MeSH terms, and export deduplicated records with provenance.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# PubMed and Europe PMC Literature Retrieval via MCP

## Overview

Use a version-pinned Model Context Protocol (MCP) server to search PubMed and Europe PMC and retrieve article metadata, citation links, MeSH terms, and accessible full text. Preserve the link from each publication to its source records so reviewers can reproduce the search and check which version supports a claim.

## When to Use This Skill

- Connect an MCP client to the server or verify an existing installation.
- Build a literature search that includes indexed articles, recent records, or preprints.
- Resolve a mixed list of PMIDs, PMCIDs, DOIs, or incomplete references.
- Follow citations, check publication notices, or locate permitted full text.
- Prepare a deduplicated bibliography or evidence table with an audit trail.

## Core Capabilities

1. **Configure the client.** Choose one transport and verify the server version.

   Use Node.js 24 or later with `npx`. For clients that support `mcpServers`, merge this STDIO entry into the existing configuration.

   ```json
   {
     "mcpServers": {
       "pubmed": {
         "command": "npx",
         "args": ["-y", "@cyanheads/pubmed-mcp-server@2.12.8"],
         "env": { "MCP_TRANSPORT_TYPE": "stdio" }
       }
     }
   }
   ```

   For local Streamable HTTP, start the same release in a separate process.

   ```sh
   MCP_TRANSPORT_TYPE=http MCP_HTTP_HOST=127.0.0.1 MCP_HTTP_PORT=3010 \
     npx -y @cyanheads/pubmed-mcp-server@2.12.8
   ```

   Select Streamable HTTP in the client and enter `http://127.0.0.1:3010/mcp`. Keep the unauthenticated server on loopback. Supply optional `NCBI_API_KEY` and `NCBI_ADMIN_EMAIL` through the server environment. Set `UNPAYWALL_EMAIL` to a valid contact address only when using that fallback. Exclude credentials and contact settings from exports.

   Connect through the client, inspect `initialize` for the server version, then call `tools/list`. Compare each example with the advertised input schema before using `tools/call`. If Europe PMC tools are missing, check whether `EUROPEPMC_ENABLED=false`. Report missing coverage or a version mismatch before relying on the results.

2. **Run read-only smoke tests.** Use these public records separately from the research corpus.

   | Publication | PMID | PMCID | DOI |
   | --- | --- | --- | --- |
   | PRISMA statement, PLOS Medicine (2009) | 19621072 | PMC2707599 | 10.1371/journal.pmed.1000097 |
   | Why most published research findings are false (2005) | 16060722 | PMC1182327 | 10.1371/journal.pmed.0020124 |

   - Call `pubmed_search_articles` with `{"query":"19621072[pmid] OR 16060722[pmid]","maxResults":1,"offset":0}`. Repeat at offset 1. The two pages together must contain both PMIDs without repetition, in either order.
   - Call `pubmed_fetch_articles` with `{"pmids":["19621072","16060722"],"includeMesh":true}`. Match each record by PMID and compare its title, year, DOI, and PMCID with the table and linked PubMed entries. Retain any correction notices.
   - Call `pubmed_europepmc_search` with `{"query":"DOI:\"10.1371/journal.pmed.1000097\""}`. Find the corresponding `MED` hit and pass its pair to `pubmed_europepmc_fetch` as `{"records":[{"source":"MED","epmcId":"19621072"}]}`. Confirm the DOI and title agree.
   - If full text is in scope, apply step 6 and test `pubmed_fetch_fulltext` with `{"pmcids":["PMC2707599"]}`. Verify article identity and readable body content. Record unavailable access separately from metadata test results.

   Mark each check passed, failed, or skipped with a reason. Stop the affected workflow on an identity mismatch. A transport error leaves the test inconclusive.

3. **Construct the search.** Group synonyms with `OR` and join concepts with `AND`. Use `pubmed_lookup_mesh` to inspect scope notes and select the appropriate returned `searchTerm`. Include title and abstract synonyms for records awaiting indexing.

   | Tool | Example query |
   | --- | --- |
   | `pubmed_search_articles` | `("Hypertension"[mh] OR hypertension[tiab] OR "high blood pressure"[tiab]) AND exercise[tiab]` |
   | `pubmed_europepmc_search` | `(TITLE_ABS:hypertension OR TITLE_ABS:"high blood pressure") AND TITLE_ABS:exercise` |

   Record each database's query, sources, sort, dates, and filters independently. The examples differ in indexing coverage. Use PubMed `maxResults: 0` to preview the count. Check `effectiveQuery`, `appliedFilters`, and `notice` for ignored tags or altered phrases. Log revisions separately. Apply access filters only if access is an inclusion criterion.

4. **Page and fetch records.** Keep the query and sort fixed within each search. Save each page and its continuation position together before advancing.

   - **PubMed** — Start at `offset: 0` with a positive `maxResults` up to 1,000. Advance by the number of PMIDs returned before deduplication. Stop at `totalCount` or the requested cap. For totals above 9,999, partition by nonoverlapping publication dates using `dateRange`, recount each partition, and restart offsets at zero. Flag any remaining inaccessible range.
   - **Europe PMC** — Start with the default cursor and request up to 100 hits per page. Copy `nextCursorMark` verbatim into the next `cursorMark`. End when exhausted or capped. If a cursor repeats, a page repeats, or results end before the expected total, stop and flag any unexplained shortfall.
   - Fetch up to 200 PMIDs per `pubmed_fetch_articles` call. For Europe PMC, pass up to 25 original `{source, epmcId}` pairs to `pubmed_europepmc_fetch` for complete abstracts. Track `unavailablePmids` and `notFound` separately. Requeue deferred items without duplicating completed records.

5. **Reconcile identifiers and remove duplicates.** Keep raw identifiers alongside comparison keys. Store PMIDs as digit strings, retain the uppercase `PMC` prefix on PMCIDs, and strip resolver prefixes and lowercase DOIs for comparison. Preserve DOI suffix punctuation. Treat only `MED` Europe PMC identifiers directly as PMIDs.

   - Use `pubmed_convert_ids` in groups of up to 50 identifiers of one `idType`. The converter covers PMC records only. On a DOI miss, search `<doi>[doi]` in PubMed or `DOI:"<doi>"` in Europe PMC. Try `pubmed_lookup_citation` for incomplete references.
   - Resolve each candidate against the original database record and, when available, the DOI landing page. Compare title, first author, journal, publication dates, and all supplied identifiers. Document online versus print dates. Leave missing identifiers null.
   - Merge repeated source keys or records with a verified shared PMID, PMCID, or DOI and consistent metadata. Retain every source key, query, rank, and merge reason. Send title-only matches, conflicting identifiers, and ambiguous citations to review.
   - Link preprints, published versions, corrections, and retractions as separate records. Inspect `versionLinks` and `notices`. Withhold unresolved identities and retracted findings from evidence synthesis. Review corrections and expressions of concern before using affected claims.

6. **Check access and follow citations.** Inspect source access flags, the article's license statement, and provider terms for the intended retrieval and reuse. A PMCID, readable page, or `hasFullTextXml` flag alone does not establish redistribution rights.

   - For permitted retrieval, send up to ten distinct identifiers per call to `pubmed_fetch_fulltext` using `pmids`, `pmcids`, or `dois`. The server tries PMC, Europe PMC, then configured Unpaywall. Record `viaSource`, URL, version, license, and retrieval time. Check `truncation` and confirm that the needed passage is present before citing it.
   - If access is denied or reuse rights are unclear, retain permitted metadata and links, omit restricted text, and record the limitation. Never bypass access controls. Preserve `reason` and `triedTiers` for misses. Label abstract-only evidence explicitly.
   - Use `pubmed_find_related` with a verified seed PMID. For `references`, the seed cites the hit. For `cited_by`, the hit cites the seed. Store `similar` separately from citation edges. Record provider and direction, then verify new records through step 5.

7. **Handle rate limits and partial runs.** Let the server pace requests. Coordinate processes sharing an IP address or key within NCBI's standard limits of 3 requests per second without a key or 10 with one.

   If a 429 persists after server retries, pause requests to that provider and honor `Retry-After`. Otherwise use exponential backoff with jitter for transient failures. Retry only the failed page or items, at most twice more within the time budget. Correct invalid arguments or permissions before retrying. On exhaustion, export partial results with the last successful position, pending work, and errors. Never count a failed request as zero hits.

## Inputs / Outputs

**Inputs** include a research question or seed identifiers, target databases, date and language limits, eligible publication types, result cap, intended full-text use, and preferred export format. Use only public search terms and omit identifiable patient information.

**Outputs** should preserve the following information in the requested format. Use JSON Lines for nested records if no format is specified.

- **Run manifest** with run ID, UTC timestamps, server version, transport, smoke-test outcomes, source-specific queries and filters, page positions, totals, errors, and completion status.
- **Publication records** with stable local key, original source hits, normalized identifiers, title, authors, journal, dates, MeSH terms, version links, notices, access status, source URLs, and verification decision.
- **Audit trail** with duplicate-to-retained key mappings, review reasons, unresolved requests, and directed citation edges. For RIS or BibTeX, use `pubmed_format_citations` for verified PMIDs and retain a separate mapping to the provenance records.

Before delivery, reconcile raw hits with retained records, merged occurrences, and separately held or excluded hits. Check that every exported citation resolves to a verified record and that every claim points to the reviewed version and passage. Label capped or incomplete searches explicitly.

## References

- [PubMed MCP server repository](https://github.com/cyanheads/pubmed-mcp-server)
- [Pinned release v2.12.8](https://github.com/cyanheads/pubmed-mcp-server/releases/tag/v2.12.8)
- [PubMed search help](https://pubmed.ncbi.nlm.nih.gov/help/)
- [PMC Open Access Subset and license guidance](https://pmc.ncbi.nlm.nih.gov/tools/openftlist/)
- [Preferred reporting items for systematic reviews and meta-analyses — the PRISMA statement](https://pubmed.ncbi.nlm.nih.gov/19621072/)
- [Why most published research findings are false](https://pubmed.ncbi.nlm.nih.gov/16060722/)
