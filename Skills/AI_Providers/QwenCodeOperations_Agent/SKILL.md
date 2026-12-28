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
name: 'qwen-code-operations'
description: 'Install, configure, and troubleshoot Qwen Code for repository tasks, provider switching, MCP tools, skills, subagents, and regression checks through the interactive CLI, headless CLI, or TypeScript SDK.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Qwen Code Operations

## Overview

Use Qwen Code to make or review a scoped coding change and verify it with a repeatable test. Check the installed release, active provider, repository instructions, and effective permissions so that differences between local and automated runs can be traced to a specific setting or behavior.

## When to Use This Skill

- A new installation, upgrade, or provider change needs a working model request.
- Qwen Code misses repository instructions, a skill, a subagent, or an MCP tool.
- A coding task works interactively but fails under automation or the TypeScript SDK.
- A reviewer needs evidence of what changed, which tools ran, and which checks passed.

## Core Capabilities

1. **Verify the executable and release.** From a trusted directory, run `command -v qwen`, `qwen --version`, and `qwen --help`. Record the path and version in each environment. Use `/help` inside Qwen for slash commands. The examples use the v0.32.0 CLI as a reference. Consult the installed release’s help and matching tag before relying on a flag, default, or output field.

   For an npm installation, check `node --version` and `npm view @qwen-code/qwen-code@0.32.0 engines` against the chosen version. The reference setup uses Node.js 22 or newer. If installation is requested, substitute the selected release in `npm install -g @qwen-code/qwen-code@0.32.0`. Recheck the resolved path and version. If the expected release is missing, inspect `PATH` and the existing install method before installing another copy.

2. **Select the provider and prove connectivity.** Start `qwen` and use `/auth` for account or API access. Inspect `/model` and confirm the intended model and endpoint before supplying repository content. For unattended use, inject the key through the runner's secret store. Keep token values out of prompts, command arguments, tracked settings, and reports.

   For an OpenAI-compatible Qwen endpoint, merge the following fields into `~/.qwen/settings.json` when configuration changes are in scope. Replace both model IDs and the example URL with values valid for the account, region, and plan. Set `QWEN_PROVIDER_KEY` in the launch environment. Preserve unrelated entries.

   ```json
   {
     "modelProviders": {
       "openai": [
         {
           "id": "MODEL_ID",
           "baseUrl": "https://provider.example/v1",
           "envKey": "QWEN_PROVIDER_KEY"
         }
       ]
     },
     "security": { "auth": { "selectedType": "openai" } },
     "model": { "name": "MODEL_ID" }
   }
   ```

   For Anthropic or Gemini, replace the `openai` key and `selectedType` value with `anthropic` or `gemini`. Use the corresponding endpoint, model ID, and key variable. Inspect project overrides in `.qwen/settings.json`. Test in an empty, approved workspace with `qwen --approval-mode plan -p 'Reply with only READY. Use no tools.'`. Require exit zero and the response `READY`. On failure, check key availability without printing it, then verify protocol, endpoint, model access, and the reported error before retrying.

3. **Resolve repository instructions and permissions.** Start at the intended repository root. Record `git status --short` and inspect existing diffs so user changes remain distinguishable. Read applicable `AGENTS.md`, `QWEN.md`, `~/.qwen/QWEN.md`, and `.qwen/QWEN.local.md` instructions and inspect project settings, hooks, and server definitions before trusting the folder. Use `/memory` to inspect project context. Confirm a concrete rule, such as the test command, against its source. Use `/init` only when asked to generate project instructions.

   Use `--approval-mode plan` for inspection. For supervised changes, select `--approval-mode default` and review proposed paths, commands, and side effects. Check `/permissions` for existing grants and denials. Enforce hard limits through permission rules and runner isolation. Prompt instructions alone cannot enforce them. If a tool is denied, record the blocked operation and use an authorized alternative without broadening permissions.

4. **Connect a scoped MCP tool.** Review the server owner, endpoint or local executable, required credentials, and data it will receive. Check `qwen mcp add --help`. For an approved HTTP service, set `MCP_URL` to its endpoint and substitute its actual read-only tool name and a unique server name in this example.

   ```bash
   qwen mcp add --scope project --transport http --include-tools lookup docs "$MCP_URL"
   qwen mcp list
   ```

   For stdio, inspect `command`, `args`, and `env` under `mcpServers` instead. Keep `trust` disabled. Verify the expected tool in `/mcp`, request one harmless lookup of a known item, and compare the tool trace and returned value with the source. For a missing tool, check scope, pending server approval, authentication, and tool filters. Remove only the temporary registration with `qwen mcp remove --scope project docs` if that example was used for testing.

5. **Check discovery and delegation.** Inspect `.qwen/skills/<name>/SKILL.md` and `~/.qwen/skills/<name>/SKILL.md` for valid YAML `name` and `description` fields, duplicate names, and unexpected hooks. Find the skill in `/skills` and invoke `/<name>` on a harmless matching task. Confirm the expected behavior separately from its appearance in the picker.

   When delegation is requested, inspect `/agents manage` and the matching definition under `.qwen/agents/` or `~/.qwen/agents/`. For review, use a parent in plan mode and a reviewer restricted to necessary read tools. Check both modes because a permissive parent can override a child setting. Ask the named reviewer to identify a failing input and cite the relevant line in the target file. Wait for completion, verify the reported input independently, and keep edits with one designated writer.

6. **Reproduce an interactive coding fix.** In a new private scratch directory inside an approved workspace, create the following fixture and run the assertion with Node.js. Use a fresh directory for each replay. The initial failure should show that only `2` survives. With the original fixture, the automated checks below should also fail on `[2]` if run before the fix.

   ```bash
   printf '%s\n' 'module.exports = xs => xs.filter(Boolean)' > compact.cjs
   check_compact() {
     node -e '
       const assert = require("node:assert/strict")
       const compact = require("./compact.cjs")
       const xs = [0, false, "", null, undefined, 2]
       assert.deepEqual(compact(xs), [0, false, "", 2])
       assert.deepEqual(xs, [0, false, "", null, undefined, 2])
       assert.deepEqual(compact([]), [])
     '
   }
   check_compact
   ```

   Launch `qwen --approval-mode default` in that directory and give this task.

   > Edit only compact.cjs. Remove only null and undefined from the input array. Preserve order, all other values, the original array, and the CommonJS export. Do not run commands.

   Inspect the proposed edit before approving it and confirm only `compact.cjs` changed. Review the resulting code before executing it. Run `check_compact` again in the same shell and require exit zero. In a real repository, use the project's focused regression test and review `git diff --check`, the diff, and status against the baseline.

7. **Check the same behavior headlessly.** Run this Bash check in the corrected fixture directory. Use a runner with a timeout, read-only access to the fixture, and no unrelated credentials or integrations. Keep stderr separate from the JSON stream.

   ```bash
   (
     set -o pipefail
     qwen --approval-mode plan --output-format json \
       -p 'Read compact.cjs without executing it. For [0,false,"",null,undefined,2] return only the resulting JSON array. Do not edit files.' |
       node -e '
         const assert = require("node:assert/strict")
         const events = JSON.parse(require("node:fs").readFileSync(0, "utf8"))
         assert.ok(Array.isArray(events))
         const last = events.at(-1)
         assert.equal(last?.type, "result")
         assert.equal(last.subtype, "success")
         assert.equal(last.is_error, false)
         if ("terminal_reason" in last) assert.equal(last.terminal_reason, "completed")
         assert.deepEqual(JSON.parse(last.result), [0, false, "", 2])
       '
   )
   ```

   Require exit zero and an unchanged fixture. The outer array contains CLI events and the inner array is the model's answer. For `stream-json`, parse each line separately. Treat missing results, refusals, truncation, or invalid JSON as failures. Use the local assertions to verify actual code behavior even when the model predicts the correct output.

8. **Verify the TypeScript SDK path.** In an authorized Node project, check `npm ls @qwen-code/sdk` and use the locked version. For a new integration, set `SDK_VERSION` to the selected release and run `npm install --save-exact "@qwen-code/sdk@$SDK_VERSION"` if dependency changes are authorized. The SDK uses its bundled CLI by default. To compare with the terminal, set `QWEN_BIN` to the verified absolute executable path and `FIXTURE_DIR` to the corrected fixture directory. Run this ES module from the SDK project with `node --input-type=module` on standard input.

   ```js
   import assert from 'node:assert/strict'
   import { query } from '@qwen-code/sdk'

   const { FIXTURE_DIR: cwd, QWEN_BIN: pathToQwenExecutable } = process.env
   assert.ok(cwd && pathToQwenExecutable)
   const session = query({
     prompt: 'Read compact.cjs without executing it. For [0,false,"",null,undefined,2] return only the resulting JSON array. Do not edit files.',
     options: { cwd, pathToQwenExecutable, permissionMode: 'plan', coreTools: ['read_file'] }
   })
   let result
   for await (const event of session) {
     if (event.type === 'result') result = event
   }
   assert.equal(result?.subtype, 'success')
   assert.equal(result.is_error, false)
   if ('terminal_reason' in result) assert.equal(result.terminal_reason, 'completed')
   assert.deepEqual(JSON.parse(result.result), [0, false, '', 2])
   ```

   Apply a runner timeout and propagate exceptions to the job. Check MCP access separately from `coreTools`. SDK `allowedTools` grants automatic approval for matches. Avoid using it to restrict tool registration. On disagreement, compare CLI paths, SDK versions, working directories, model selection, and permission events before changing the code.

## Inputs / Outputs

- **Inputs** include the requested task, authorized workspace and paths, permitted actions, CLI and optional SDK versions, provider and model identifiers, secret variable names, relevant instructions, and acceptance tests.
- **Outputs** include a scoped diff or review findings, a redacted record of the active configuration and tools used, test commands with expected and actual results, and a pass, fail, or skipped status for each requested mode.
- **Completion** requires the requested behavior, passing independent checks, and no unexplained changes. Identify any blocked check and its cause. Retain only necessary redacted evidence and remove only scratch artifacts created for the test.

## References

- [Qwen Code repository](https://github.com/QwenLM/qwen-code) and [CLI release v0.32.0](https://github.com/QwenLM/qwen-code/releases/tag/v0.32.0)
- [Provider authentication](https://qwenlm.github.io/qwen-code-docs/en/users/configuration/auth/) and [configuration settings](https://qwenlm.github.io/qwen-code-docs/en/users/configuration/settings/)
- [Repository instructions and memory](https://qwenlm.github.io/qwen-code-docs/en/users/features/memory/) and [approval modes](https://qwenlm.github.io/qwen-code-docs/en/users/features/approval-mode/)
- [MCP servers](https://qwenlm.github.io/qwen-code-docs/en/users/features/mcp/), [agent skills](https://qwenlm.github.io/qwen-code-docs/en/users/features/skills/), and [subagents](https://qwenlm.github.io/qwen-code-docs/en/users/features/sub-agents/)
- [Headless output](https://qwenlm.github.io/qwen-code-docs/en/users/features/headless/), [TypeScript SDK](https://qwenlm.github.io/qwen-code-docs/en/developers/sdk-typescript/), and [result message types](https://github.com/QwenLM/qwen-code/blob/v0.32.0/packages/sdk-typescript/src/types/protocol.ts)
