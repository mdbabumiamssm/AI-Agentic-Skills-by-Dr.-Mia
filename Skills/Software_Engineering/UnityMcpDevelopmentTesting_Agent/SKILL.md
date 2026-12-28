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
name: 'unity-mcp-development-testing'
description: 'Connect a coding agent to an authorized Unity project through Unity-MCP, discover permitted Editor tools, make reversible changes, inspect compilation, run tests, and verify scene behavior.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Unity MCP Development and Testing

## Overview

Use Unity-MCP to inspect a live Unity project, make a scoped change, and check the result in the Editor. Capture the starting state so you can distinguish new failures from existing issues and reverse your own edits without disturbing other work.

## When to Use This Skill

- Connect a coding agent to a specific Unity Editor instance or diagnose missing tools.
- Change a C# script, component, scene object, or prefab and check its references.
- Investigate compiler diagnostics or run relevant EditMode and PlayMode tests.
- Reproduce a scene interaction and compare the observed behavior with an acceptance criterion.

## Core Capabilities

1. **Check project compatibility.** Resolve the authorized project root and read `ProjectSettings/ProjectVersion.txt`, `Packages/manifest.json`, and, when present, `Packages/packages-lock.json`. Match the Editor to the recorded version. Check the resolved `com.ivanmurzak.unity.mcp` release against its Unity requirements, the CLI version, and any required extensions. If incompatible, report the mismatch before opening the project in a different Editor or changing dependencies.

2. **Connect the intended agent.** Reuse the approved connection where possible. For authorized local setup, check `unity-mcp-cli setup-mcp --help` for the client identifier and configuration scope. With `AGENT` and `PROJECT` set to the selected client and absolute project path, use `unity-mcp-cli setup-mcp "$AGENT" "$PROJECT" --transport stdio` if supported. Select Custom mode in Unity's AI Game Dev window for local use. Keep credentials out of reports and use token authentication on shared machines. Require explicit permission for installs, configuration changes, or cloud relay use.

3. **Discover and limit tools.** Check `unity-mcp-cli tools --help` and `unity-mcp-cli run-tool --help` for project selection and argument syntax. List the connected Editor's tools and inspect their schemas. Where available, use `unity-tool-list`, `rql-schema`, and `rql-query` to confirm the project, active scene, and Editor state. Stop writes if the target is ambiguous. Allow only the requested operations on named targets. Treat mutation, saving, test execution, Play Mode, and arbitrary C# execution as separate permissions. Never bypass a disabled tool with shell commands or `csharp-exec`.

4. **Make a reversible edit.** Record existing diffs, unsaved scenes, prefab overrides, relevant Console messages, and the target's original values. Resolve the object by scene path and hierarchy, then check its component and asset references. Decide whether the change belongs on one instance or the shared prefab. Use a narrow script patch or a schema-checked Editor operation such as `rql-mutate`. Preserve asset GUIDs and paired `.meta` files. Avoid bulk saves, unrelated imports, and applying overrides to a shared asset without permission. If saving would include unrelated unsaved work, leave it untouched and report the conflict.

5. **Inspect compilation.** After a script change, wait for import, compilation, and any domain reload to finish. Reconfirm the connection and inspect fresh Console diagnostics without clearing the baseline. Where supported, `unity-mcp-cli compile "$PROJECT"` can start a headless Editor if none is running. Check completion status and record errors by file, line, and message. Resolve in-scope errors before testing. Treat a lost connection or incomplete compile as unverified.

6. **Run available tests.** Discover relevant fixtures through the installed test tools or the RQL `tests` source. Use `tests-run` in an open Editor when available. Choose EditMode for editor logic and PlayMode for runtime interactions. For a closed project, an authorized batch alternative is `unity-mcp-cli test "$PROJECT" --mode PlayMode` or its `EditMode` equivalent. Avoid starting a second Editor on the same project. Follow the run to completion and record the filter, counts, and first failure. Report zero matches, unavailable suites, and timeouts separately from passes.

7. **Verify the scene and review the diff.** Define the initial state, action, and expected observable result before entering Play Mode. For example, activate a pickup once and check that the score increases once and the pickup becomes inactive. Inspect actual component values and new exceptions. Capture a Game view image when appearance matters. Exit Play Mode if you started it, then verify that the intended serialized changes persist. Compare the final diff with the baseline. If rollback is needed, reverse only your edits using recorded values or a scoped inverse patch and recheck the affected references.

## Inputs / Outputs

**Inputs**

- Authorized project path, coding agent, approved connection, and permitted tools and actions.
- Requested change or reproduction steps, target paths or objects, expected behavior, and any test filters.

**Outputs**

- Verified project and Editor identity, package and CLI versions, connection status, and relevant tool availability.
- Changed paths and properties, saved or unsaved state, and reversal instructions or rollback result.
- Compilation status, test results by mode, expected and observed scene behavior, and any remaining blockers. Mark each unperformed check as skipped or blocked with its reason.

## References

- [Unity-MCP project and setup guide](https://github.com/IvanMurzak/Unity-MCP)
- [Unity-MCP CLI commands and Editor behavior](https://github.com/IvanMurzak/Unity-MCP/blob/main/cli/README.md)
- [Unity-MCP default tools and version changes](https://github.com/IvanMurzak/Unity-MCP/blob/main/docs/default-mcp-tools.md)
