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
name: 'companyos-git-managed-agent-workspaces'
description: 'Set up, review, promote, or roll back Git-managed CompanyOS workspaces while verifying agent and skill permissions, connector access, secret separation, and memory sharing across teams.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# CompanyOS Git-Managed Agent Workspaces

## Overview

Use the workspace Git repository to review changes to CompanyOS agents, skills, connectors, and shared instructions. Compare the proposed configuration with live permissions and memory access so a release preserves each team's approved boundaries. For a review-only request, report findings and leave the workspace unchanged.

## When to Use This Skill

- Create a CompanyOS workspace or connect to an existing workspace repository.
- Review a change to an agent, shared skill, trigger, connector, or credential reference.
- Check whether one team can retrieve or change another team's memory through an agent.
- Promote a reviewed revision between environments or recover from an access regression.

## Core Capabilities

1. **Establish the workspace and baseline.** Confirm the workspace ID, environment, and authorized operation. Reuse the linked checkout when available. For authorized setup, use `kortix init <directory>` for a new workspace or `kortix workspaces clone <workspace_id> <directory>` for an existing one. Check the workspace link before any remote action. Record the active revision, branch, and `git status --short`. Preserve unrelated edits and make proposed changes on a review branch.

2. **Review the effective configuration.** Follow imports from `kortix.yaml` to the affected agents, skills, and triggers. Compare the candidate with the deployed commit, including consumers of shared skills. Trace each entry point through the caller, executing agent, delegated agents, and destination. Check role limits, inherited grants, tool rules, and who can merge changes. Run `kortix validate` from the workspace root and resolve errors before promotion.

3. **Constrain connector access.** For each execution path, record the connector account, permitted resources, and operations. Compare agent permissions with the provider account's actual grants. Allow only required actions, hold approval-sensitive actions for review, and block prohibited ones. Flag wildcard grants, unexpected account fallbacks, or scheduled runs that can reach more data than the approved interactive workflow.

4. **Separate secrets by environment.** Keep credential names and references in Git. Store values in the target workspace's Secrets and authenticate accounts through Connectors. Check bindings by name and account identity without displaying values. Scan the proposed changes with redaction enabled, including headers, examples, and memory. If a credential appears, stop promotion, report its location without the value, and arrange revocation or rotation before retrying.

5. **Map memory to its intended audience.** Check who can read the repository and its history before adding facts to `memory/MEMORY.md` or linked pages. Keep team-only material in a location with enforced membership, such as a restricted Drive folder. Inspect inherited sharing, agent access, and where summaries are written. If all teams can clone the repository, separate directories cannot protect private notes.

6. **Verify access before and after the change.** Run the same checks against the baseline and candidate using synthetic records, fresh sessions, and representative non-admin identities. Use an isolated test destination or a supported policy simulation for writes. Repeat in both team directions and through any changed delegation or trigger path.

   | Check | Expected evidence |
   | --- | --- |
   | Authorized connector read | The intended agent retrieves the designated test record using the expected account. |
   | Restricted resource or operation | The policy denies access or holds the action for required approval. Confirm no write occurred. |
   | Team-private memory | Team A can retrieve its unique marker. Team B cannot read, search for, summarize, or overwrite it. Verify the marker remains intact. |
   | Deliberately shared memory | Both teams retrieve a separate shared marker. Only designated editors can change it. |

   Confirm denials with policy decisions or audit events. A missing record, timeout, or agent refusal alone leaves access unverified. Record expected and observed results, remove only test data created for the check, and block promotion on unexplained differences or unverified restrictions.

7. **Promote the reviewed revision.** With release authorization, test in staging and use the workspace change-request process to promote the reviewed content. Check the target's connector accounts, secret references, and sharing rules separately. Avoid `kortix ship` as a validation shortcut because it stages all changes and can push them. Verify the active target revision in a fresh session and repeat the access checks before declaring success.

8. **Roll back a regression.** If access widens unexpectedly, pause affected triggers within authorization and contain the exposed grant. Revert the offending change through review or restore a known-good revision that still respects current restrictions. Reconcile runtime triggers, provider grants, Drive sharing, and persistent memory separately. A Git revert cannot undo external writes or disclosures. Recheck the active revision and access matrix before resuming affected runs.

## Inputs / Outputs

**Inputs**

- Workspace ID or linked checkout, target environment, requested operation, and baseline and candidate revisions when available.
- Approved team and agent access rules, connector account identifiers, secret reference names, and intended memory audiences.
- Test identities, synthetic fixtures, and the applicable review and release process for live verification.

**Outputs**

- A scoped configuration diff or review findings with affected paths, agents, and changes in effective access.
- A redacted comparison of expected and observed results by environment, identity, resource, and action. Mark each check as passed, failed, or unverified.
- A release or rollback decision with the active revision, recovery revision, remaining risks, and any checks still blocked. Distinguish proposed actions from completed ones.

## References

- [CompanyOS source repository](https://github.com/kortix-ai/CompanyOS)
- [Kortix developer guide to workspace setup, configuration, and CLI commands](https://kortix.com/docs/developers)
- [Kortix guide to agent permissions, connectors, and memory](https://kortix.com/docs/guide)
