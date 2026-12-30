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
name: 'skillshare-cross-cli-skill-synchronization'
description: 'Use Skillshare to compare installed skills with a canonical collection, protect local edits, preview changes for selected AI CLI clients, and verify each installation across machines.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Cross-CLI Skill Synchronization with Skillshare

## Overview

Distribute a reviewed skill collection to selected clients such as Claude Code and Codex. Compare each installation with the last approved revision before syncing so a local fix survives the next release. Repeat the checks on each machine against the same source revision.

## When to Use This Skill

- A team wants to share one collection across several CLI clients or onboard a new machine.
- Two clients show different versions of a skill, or a local edit appears to have disappeared.
- A release, rename, filter change, or client migration could replace or remove installed skills.

## Core Capabilities

1. **Pin the tool and source.** These commands were checked against [Skillshare v0.38.10](https://github.com/runkids/skillshare/releases/tag/v0.38.10). Run `skillshare version` on each host. If it differs, use the pinned binary or recheck that release before writing. Record the approved source commit and read any project dependency pins from `.skillshare/skills.lock.json`.

2. **Map the collection.** From the project root, inspect `.skillshare/config.yaml` and resolve `sources.skills` (default `.skillshare/skills/`). For global scope, use `-g` throughout the live workflow and inspect the global config and source instead. Keep the rehearsal in project mode.

   ```bash
   skillshare status -p --json
   skillshare target list -p --json
   skillshare list -p --json
   ```

3. **Select clients in the configuration.** For example, `targets: [claude, codex]` selects two clients in a new project configuration. Match resolved paths and all clients sharing those paths to the approved list. Keep source and target trees separate. **A named diff limits inspection only.** Sync covers all enabled skill targets in scope. If other clients would be affected, stop at preview or use a separately scoped configuration.

   - Use `copy` for independent files or `merge` for per-skill links. Check `include` and `exclude` against flattened names such as `team__review`. A filter change can prune existing entries.
   - Whole-directory `symlink` mode exposes the entire source and ignores these filters. Both link modes expose edits immediately. Stage and review changes outside live linked trees.

4. **Screen the collection.** Inspect hidden files, frontmatter, scripts, executable bits, hook definitions, and link destinations as data. Block links escaping the approved tree and unreviewed executable content. Keep credentials, private keys, and `.env` files outside distributed trees. Run `skillshare audit -p --format json` locally and resolve incomplete scans or blocking findings. Omit `--all`, hook sync, and plugin installation.

5. **Check the source revision.** In each Git checkout, compare `git rev-parse HEAD` with the approved commit and inspect `git status --short --untracked-files=all`. With approved upstream access, run `skillshare check -p "$skill" --json` for an installed dependency. Review statuses even if the command succeeds. Use `skillshare check -p "$skill" --diff` separately in private to inspect edits since installation.

6. **Detect client edits.** Run `skillshare diff -p "$client" --stat` for each client. Compare each skill's declared version, if present, with the approved version and verify where links resolve. In copy mode, [Skillshare can skip checking the destination contents](https://github.com/runkids/skillshare/blob/v0.38.10/cmd/skillshare/diff.go#L709-L772) when the source is unchanged. Independently compare the actual files with the last verified delivery and the proposed one.

   ```bash
   diff -qr --no-dereference -- "$previous" "$installed"
   diff -qr --no-dereference -- "$candidate" "$installed"
   ```

   Run these GNU diff checks separately. Exit 0 means identical contents, 1 means differences, and higher codes indicate a failed inspection. Include supporting files, account for configured exclusions and name rewrites, and compare permissions separately.

7. **Resolve conflicts.** Preserve unique edits privately before any replacement. Use the last verified delivery as the common base. Leave unrelated local skills intact and avoid blanket `--force` operations.

   | Observation | Action |
   |---|---|
   | First install into an empty path | Verify the proposed skill name and destination. |
   | Installed copy matches the base | Review the proposed update or removal. |
   | Only the client changed | Keep the customization outside managed paths or review it for inclusion in the source. |
   | Both sides changed differently | Merge against the base away from live targets, then review and audit again. |
   | Existing copy without a base, unexplained difference, or name collision | Pause the affected rollout until ownership and the intended content are clear. |

8. **Review the complete plan.** Run `skillshare diff -p --stat` and `skillshare sync -p --dry-run`. Reconcile every addition, replacement, rename, and prune with the approved list. Stop on missing mounts, unexpectedly empty sources, unexplained skips, or unapproved removals. For a preview request, return the plan here.

9. **Apply an authorized rollout.** Check destination space before large snapshots. Preserve the prior configuration, affected files, link destinations, and each target's `.skillshare-manifest.json` in a private recovery location outside the collection. Recheck source, targets, and preview. If unchanged, run `skillshare sync -p` and inspect warnings and failures per client.

10. **Verify or recover.** Repeat status, diff, independent file checks, and dry run. Expect no pending skill changes. Confirm each client lists the intended skills once, reads their resources, and retains its local skills. Avoid triggering hooks and mark unavailable clients unverified. On partial failure, preserve intervening edits, remove only confirmed new entries from this run, restore affected files, links, configuration and manifests from the snapshot, and recheck against the previous revision.

### Reversible test in an isolated collection

Use Bash in an approved scratch parent outside any live collection on a filesystem that supports symlinks. The test gives the pinned CLI a private home and two mock clients. It checks that preview leaves both target paths empty, introduces a local edit in the copy, then restores it. The exit trap removes only this test directory.

```bash
(
  set -euo pipefail
  umask 077
  cli=$(type -P skillshare)
  [[ "$cli" = /* ]]
  lab=$(mktemp -d "$PWD/skillshare-test.XXXXXXXX")
  trap 'cd / && rm -r -- "$lab"' EXIT
  cd "$lab"
  mkdir -p home tmp .skillshare/skills/probe
  run_isolated_skillshare() {
    env -i HOME="$lab/home" TMPDIR="$lab/tmp" PATH=/usr/bin:/bin "$cli" "$@"
  }
  run_isolated_skillshare version | grep -Eq '(^|[[:space:]])v?0\.38\.10$'
  cat > .skillshare/config.yaml <<'YAML'
targets:
  - name: reader-a
    skills: {path: ./copies, mode: copy}
  - name: reader-b
    skills: {path: ./links, mode: merge}
YAML
  src=.skillshare/skills/probe/SKILL.md
  dst=copies/probe/SKILL.md
  printf '%s\n' '---' 'name: probe' 'description: Check local delivery.' '---' '# Probe' > "$src"
  run_isolated_skillshare target list -p --json
  run_isolated_skillshare sync -p --dry-run
  [[ ! -e copies/probe && ! -L copies/probe && ! -e links/probe && ! -L links/probe ]]
  run_isolated_skillshare sync -p
  [[ -L links/probe && links/probe -ef .skillshare/skills/probe ]]
  cmp "$src" links/probe/SKILL.md
  [[ -f "$dst" && ! -L copies/probe && ! -L "$dst" && ! "$dst" -ef "$src" ]]
  cmp "$src" "$dst"
  printf '\nLocal edit\n' >> "$dst"
  result=0
  cmp -s "$src" "$dst" || result=$?
  [[ "$result" == 1 ]]
  cp "$src" "$dst"
  cmp "$src" "$dst"
  run_isolated_skillshare diff -p --stat
  run_isolated_skillshare sync -p --dry-run
)
```

Pass only if the block exits successfully, the target list contains just `reader-a` and `reader-b`, and the final diff and preview show no pending changes.

## Inputs / Outputs

- **Inputs** include the approved source revision, project or global scope, client names and paths per host, filters, last verified delivery, and authorization for preview or application. Set `$skill` and `$client` to names from the inventory. Set `$previous`, `$candidate`, and `$installed` to the respective skill directories.
- **Outputs** include a redacted per-host and per-client record of the CLI version, source and installed revisions or file hashes, planned and applied changes, conflicts, verification results, and recovery location. Omit secrets and raw patches. Mark unknown versions explicitly. Record the verified delivery as the next baseline only after checks pass.

## References

- [Skillshare repository](https://github.com/runkids/skillshare) and [v0.38.10 release](https://github.com/runkids/skillshare/releases/tag/v0.38.10)
- [Project sources and lockfiles](https://github.com/runkids/skillshare/blob/v0.38.10/website/docs/understand/project-skills.md) and [target configuration](https://github.com/runkids/skillshare/blob/v0.38.10/website/docs/reference/commands/target.md)
- [Installed version checks](https://github.com/runkids/skillshare/blob/v0.38.10/website/docs/reference/commands/check.md) and [skill audits](https://github.com/runkids/skillshare/blob/v0.38.10/website/docs/reference/commands/audit.md)
- [Difference reports](https://github.com/runkids/skillshare/blob/v0.38.10/website/docs/reference/commands/diff.md), [sync options](https://github.com/runkids/skillshare/blob/v0.38.10/website/docs/reference/commands/sync.md), and [copy behavior](https://github.com/runkids/skillshare/blob/v0.38.10/internal/sync/copy.go#L114-L235)
