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

---
name: mcp-registry-2026
description: Design and curate Model Context Protocol tool surfaces, server registries, and shared resource access. Use when agents need portable tool/resource interoperability across clients, runtimes, or providers.
measurable_outcome: Define an MCP server strategy, transport choice, and validation path for a concrete tool surface within 30 minutes.
allowed-tools:
  - read_file
  - run_shell_command
---

# MCP Registry (2026)

## Core Capabilities

- **Progressive tool loading** — Generate TypeScript interfaces and wrappers only for MCP tools on an explicit allowlist. Load each tool’s interface and wrapper on demand.
  - Verify generated types against the server’s current input and declared output schemas. After server changes, regenerate the wrappers and interfaces and recheck them before use.
  - Enforce the allowlist at execution time, scope credentials and resource access to the task, and propagate tool and transport errors to the caller.
  - Before relying on advertised token savings, benchmark the same tasks with progressive loading and direct tool exposure. Compare context tokens, end-to-end latency, task success rate, and time spent maintaining generated wrappers after server changes.
- **Federated tool discovery** — GeneFoundry Router exposes 30 biomedical MCP servers through one Streamable HTTP endpoint. It namespaces tools as `<namespace>_<tool>` to avoid naming collisions and ranks search results with BM25.
  - Record each identifier’s upstream server and original tool name. Before invocation, check the gateway’s input and declared output schemas for compatibility with the upstream definitions. If a server is unavailable, flag its tools, report the outage, and keep healthy servers searchable.
  - Test `search_tools` with “search gnomAD genes for BRCA1” (expect `gnomad_search_genes`) and “find genes for HPO phenotype HP:0001250” (expect `hpo_get_genes_for_phenotype`). Report top-1 accuracy as exact matches out of two, count duplicate names across the full catalog before and after namespacing, and measure median search latency in milliseconds over repeated queries, excluding tool execution.

## Workflow

1. Read `references/sources.md` and confirm the current MCP concepts, transports, registry surface, and server patterns.
2. Decide whether the need is server discovery, new server authoring, local stdio integration, or remote HTTP deployment.
3. Define the tool and resource contracts before wiring them into any one framework.
4. Record authentication, approval, and network-boundary assumptions explicitly for every server surface.
5. Add a smoke test that checks discovery, one tool invocation, and one failure mode such as auth rejection or transport disconnect.

## When to Use

- Multiple agent clients should share the same tools or resources.
- Tool access must remain portable across providers or frameworks.
- You need a principled boundary between agent orchestration and tool execution.
- A local or remote MCP server needs to be selected, registered, or exposed safely.

## Output Requirements

- Return the MCP transport choice and why.
- State whether the server is local, remote, or mixed.
- Include one auth or approval assumption.
- Include one validation step for registry discovery or tool invocation.

## References

- [mcp-execution](https://github.com/bug-ops/mcp-execution)
- [GeneFoundry Router](https://github.com/berntpopp/genefoundry-router)

<!-- AUTHOR_SIGNATURE: 9a7f3c2e-MD-BABU-MIA-2026-MSSM-SECURE -->
