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
name: 'skillshare-cross-agent-synchronization'
description: 'Configure canonical skill sources and synchronize supported AI CLI installations with Skillshare, including conflict review, audits, and recovery from failed synchronization.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Skillshare Cross-Agent Synchronization

## Overview

Use Skillshare to distribute a canonical collection of skills to configured AI tools and keep project or user-wide installations consistent. This workflow combines explicit scope selection, change previews, conflict review, security auditing, and recovery without assuming that every resource supports the same targets or commands. Commands below are grounded in the upstream documentation; check the installed command help when versions differ.

## When to Use This Skill

- Establish one canonical skill source for multiple supported AI CLI installations.
- Onboard a teammate or another machine to an existing shared collection.
- Review local target changes before collecting them into the source.
- Preview and audit updates before distributing them.
- Diagnose partial synchronization failures or restore affected target content.

## Core Capabilities

1. **Select scope and canonical sources.** Inspect existing configuration before initializing anything. Global configuration normally resides at `~/.config/skillshare/config.yaml` on macOS/Linux, respecting `XDG_CONFIG_HOME`; Windows uses `%AppData%\skillshare\`. Project configuration is `.skillshare/config.yaml` or `skillshare/config.yaml`, with the hidden location taking precedence. Read configured source paths rather than assuming defaults. Use `-g` for global or `-p` for project operations consistently.

   Run `skillshare status --json`, `skillshare list --json`, and `skillshare doctor --json` with the selected scope. Check `skillshare <command> --help` for installed flags. If the CLI is missing, report the prerequisite and use the upstream installation guide only when installation is within the request.

   For a new global setup with an explicitly chosen source, preview before applying:

   ```bash
   skillshare init --source /absolute/path/to/skills --targets "claude,codex" --no-copy --no-git --no-skill --dry-run
   skillshare init --source /absolute/path/to/skills --targets "claude,codex" --no-copy --no-git --no-skill
   ```

   Replace the example source and targets with the intended values. Initialization can perform the first sync: inspect existing targets and preserve local content before applying it. Bare noninteractive global `init` imports existing skills, selects detected tools, enables Git, installs the built-in skill, and syncs; use explicit flags to control those effects. For a project, preview `skillshare init -p --targets "claude,codex" --dry-run` before applying the same command without `--dry-run`. Project init does not support `--source`, `--copy-from`, or `--git`.

2. **Choose supported targets and synchronization behavior.** Use configured target names and installed help rather than inventing agent paths. Default `merge` mode creates per-skill links and preserves local target skills; `copy` maintains real copies with a managed-entry manifest; `symlink` links the entire target directory to the source. Editing a merge/symlink target also edits its source, whereas editing a copied target does not.

   When links are unsuitable, upstream supports `skillshare target <name> --mode copy`, followed by a preview and sync in the intended scope. Review filters and naming warnings: under `target_naming: standard`, a skill's name must match its directory and satisfy upstream naming rules or it can be skipped. Do not rename a repository's skills silently to make synchronization pass.

3. **Review conflicts and preserve recoverable state.** Inspect `skillshare diff --json` and `skillshare sync --dry-run` in the chosen scope. Identify additions, replacements, removals, collisions, and skipped resources. For useful target-local skills, preview `skillshare collect <target> --dry-run` before collecting them into the source; review same-name differences first. Do not add `--force` merely to suppress a prompt or make a conflict disappear.

   Preserve the source and configuration through the repository's existing checkpoint or backup process before replacements. For global skill targets, use `skillshare backup -g` and record available snapshots with `skillshare backup --list -g`. These backups contain local target content, skip merge-mode links, and do not back up the canonical source. A target containing only links may produce no backup. Project skill targets do not support plain `backup -p`; preserve project-local edits separately. Native agent backups support both scopes via `backup agents` and `backup -p agents`.

4. **Audit and apply a bounded synchronization.** Run the audit before distributing reviewed source changes. The following global example is a sequence with review gates, not an instruction to continue after a failed command:

   ```bash
   skillshare audit -g --format json
   skillshare diff -g --json
   skillshare sync -g --dry-run
   skillshare sync -g --json
   skillshare status -g --json
   skillshare diff -g --json
   skillshare doctor -g --json
   ```

   Substitute `-p` throughout for project skills. Inspect findings and scan completeness, not just exit status: audit returns `0` for findings below its threshold, `1` for threshold findings, and `2` for scan, usage, or configuration errors. Declining a large-scan confirmation can return `0` without scanning. Resolve blocking findings or report them; do not silently skip auditing or override its gate. A clean audit is not a guarantee of runtime safety.

   Plain `sync` distributes skills. Use `sync agents` for native agents and `sync mcp --dry-run` before applying MCP settings. `sync --all` includes skills, agents, extras, MCP, and hooks, but **excludes plugins**. Plugins require their own preview, `skillshare sync plugins --dry-run --json`, and supported native-client workflow. Consult the resource-specific upstream instructions before expanding beyond skills; keep credentials out of reports and use environment references for MCP secrets.

5. **Support team and cross-machine distribution.** For project onboarding, restore the team's configured dependencies with `skillshare install -p`, review/audit them, then preview and run `skillshare sync -p`. Use the existing project Git workflow for sharing when requested. For an existing local collection, upstream supports `skillshare link <path> --enable` followed by sync; verify the intended path and scope first.

   Global `skillshare push` publishes source changes, and `skillshare pull` pulls and synchronizes targets. Use them only within the requested sharing scope, with their dry-run previews. Inspect `git_root` (`skills`, `agents`, `extras`, or `root`): it determines what is versioned. Do not assume a pull transports all local configuration, plugins, or credentials. Non-metadata merge conflicts stop the pull and undo its merge; resolve the named files in the source repository before retrying.

6. **Diagnose failures and recover selectively.** A sync can update some targets while others fail and return a nonzero status. Record per-target outcomes, inspect `doctor`, and correct the reported source, permissions, path, naming, or mode problem before another dry run. Do not interpret a failed overall command as an automatic rollback, or retry unchanged failures indefinitely.

   For damaged global skill target content, inspect snapshots and preview `skillshare restore <target> --from <timestamp> --dry-run`; apply the corresponding restore only after selecting the intended snapshot. Repair or restore the canonical source separately when necessary, then preview and sync to recreate managed links. Native agents use `restore agents <target>` with the matching scope. MCP uses `mcp restore <backup-id>` and separate backups; target-folder restore is not a universal recovery command. Uninstalled skills use `skillshare trash restore <name>`, followed by review and sync.

   Stop dependent writes when a conflict remains unresolved, no suitable recovery state exists, or a retry reproduces the same unexplained failure. Report completed, failed, and skipped targets with the next concrete corrective action.

## Inputs / Outputs

**Inputs:** Intended global or project scope; canonical local path or repository source; installed Skillshare version; configured receiving tools and modes; desired skill selection; existing target edits; audit policy; and available source checkpoints and target backups.

**Outputs:** A reviewed synchronization plan, audit findings and coverage, per-target apply results, and a concise verification or recovery report. Include the effective scope, source, target modes, unresolved differences, skipped resources, and any snapshot identifiers used; exclude secrets.

**Completion criteria:** Every intended target reports a successful sync, expected skills are present, and post-sync status/diff/doctor results show no unexplained changes or errors. Explicitly document intentional exclusions and warnings. Treat the 15-minute outcome as a workflow target, not an upstream performance benchmark; if blocked, report the precise blocker instead of claiming success.

## References

- [Skillshare source repository and README](https://github.com/runkids/skillshare).
- [Upstream CLI skill and resource-specific guidance](https://github.com/runkids/skillshare/blob/main/skills/skillshare/SKILL.md).
- [Initialization flags and noninteractive behavior](https://github.com/runkids/skillshare/blob/main/skills/skillshare/references/init.md).
- [Synchronization, conflicts, collection, and Git sharing](https://github.com/runkids/skillshare/blob/main/skills/skillshare/references/sync.md).
- [Audit behavior, coverage, and exit codes](https://github.com/runkids/skillshare/blob/main/skills/skillshare/references/audit.md).
- [Backup and recovery scope](https://github.com/runkids/skillshare/blob/main/skills/skillshare/references/backup.md).
