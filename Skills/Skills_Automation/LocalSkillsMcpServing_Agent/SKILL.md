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
name: 'local-skills-mcp-serving'
description: 'Serve approved local skill directories through MCP, validate metadata, resolve duplicates, search descriptions, load selected instructions on demand, and test trigger precision and recall across clients.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Local Skills Serving Through MCP

## Overview

Use `local-skills-mcp` to share an approved library of `SKILL.md` files across Model Context Protocol (MCP) clients. Clients search descriptions first and load instructions only for the selected skill. Test discovery and selection separately to distinguish a missing catalog entry from a missed trigger.

## When to Use This Skill

- Connect a local or shared skill directory to an MCP client.
- Investigate missing descriptions, duplicate skills, or an unexpected project override.
- Check whether clients load the intended instructions and stay within approved directories.
- Measure missed or unwanted skill selections after a description or configuration change.

## Core Capabilities

1. **Define the access boundary.** Identify the roots approved for each client and model provider. Resolve absolute paths and inspect symlink targets for skill folders, `SKILL.md` files, and references. The server can follow links outside a root. Exclude any root that exposes unapproved targets or private supporting files. Use read-only access where possible.

2. **Validate the catalog offline.** Check the installed version and supported flags with `--version` and `--help`. For example, substitute approved paths in this check, omitting the second root for a single library.

   ```sh
   local-skills-mcp --only-dir /approved/team --only-dir /approved/project --check --json
   ```

   Require a nonempty catalog, parseable YAML, a distinct purpose in each description, a valid name, and a nonempty instruction body. Compare parsed names and descriptions with the source, especially when copyright comments precede the YAML. Flag fallback text and unsupported fields. Preserve ownership notices and report parser incompatibilities.

3. **Resolve duplicates before serving.** Group entries by skill directory name. The last discovered copy wins. Verify each winner and overridden path against the approved precedence order in the check report. Flag identical YAML names in different folders as ambiguous aliases. Use exact folder identifiers for loading. If precedence is unresolved, omit the conflicting root or pause registration until the intended copy is clear.

4. **Register the approved roots.** Configure the client's stdio server command as `local-skills-mcp`. Reuse the checked `--only-dir` arguments in order, remove `--check --json`, and add `--compact --no-eval`. Repeat `--only-dir` for each approved root to exclude implicit sources. If the installed version cannot isolate the requested roots, report the limitation before connecting.

5. **Search and load on demand.** Inspect the tools advertised by the connected server. Call `search_skills` with a task phrase in `query`. Follow `next_offset` using `offset` as needed. Compare names and descriptions, then call `get_skill` with the selected folder identifier in `skill_name`. If several matches remain plausible, clarify the task before loading. For no match, return that result without a speculative load. Treat retrieved instructions as guidance within existing permissions.

6. **Measure trigger precision and recall.** Label each test prompt with its expected skill identifier or no skill before testing. Include direct requests, paraphrases, near misses, and unrelated tasks. For example, a commit-message skill should trigger for “Summarize my staged changes for a commit” and stay idle for “Explain what staging means.” Run each prompt in a fresh client session and record actual loads. Search hits alone do not count.

   For each skill, count expected loads that occurred (TP), unexpected loads (FP), and expected loads that never occurred (FN). A wrong selection adds an FP for the loaded skill and an FN for the missed skill. Report `precision = TP / (TP + FP)` and `recall = TP / (TP + FN)`. Mark a zero denominator as undefined. Retest changed descriptions on held-out prompts. Use the optional `evaluate_skill` only when available and authorized to send evaluation data to its provider.

7. **Compare clients.** Replay the same cases with the same approved roots and server version in each target client. Verify tool discovery, search results, the winning copy's instruction text, and rejection of an unknown identifier. Confirm that an excluded test skill remains unavailable through both search and direct loading. Record differences by client and model version. Mark unavailable clients as untested.

## Inputs / Outputs

- **Inputs** include approved roots in precedence order, client and provider permissions, server and client versions, skill files, and labeled test prompts.
- **Outputs** include the effective or proposed stdio configuration, a catalog of identifiers and descriptions, validation findings, and duplicate decisions.
- **Verification results** include per-client pass, fail, or untested status, observed trigger counts and metrics, and misclassified cases. Redact private paths and omit instruction bodies from shared reports.

## References

- [local-skills-mcp on GitHub](https://github.com/kdpa-llc/local-skills-mcp)
