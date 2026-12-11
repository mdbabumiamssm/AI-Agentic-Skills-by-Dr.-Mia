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
name: 'clean-state-agent-tool-authorization'
description: 'Design and test clean-state authorization for agent tool calls, separating untrusted observations from authority and binding approvals to exact arguments.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Clean-State Agent Tool Authorization

## Overview

Use this skill to review or prototype authorization boundaries for agents that consume third-party content before invoking consequential tools. Produce a concrete policy, decision record, and paired utility/security test report; a skill document alone cannot enforce a serving-layer boundary.

## When to Use This Skill

- Designing defenses against instructions embedded in email, documents, retrieval results, or web pages.
- Reviewing an agent that can send messages, change files, initiate payments, or contact external addresses.
- Investigating whether approvals cover the actual dispatched arguments.
- Comparing injection resistance with successful completion of legitimate tasks.

## Core Capabilities

1. **Establish the evidence and trust boundary.** Read the versioned full paper, especially Sections 2.1 and 4 and Appendix B, before adopting its implementation. Record unavailable evidence as a blocker to claims of faithful reproduction.

   **Verified mechanism:** Escrow trusts the serving engine, monitor, user channel, and operator-registered benign tools; frameworks, external content, and post-exposure model outputs are untrusted. Typed ports establish token provenance. The monitor holds side effects after exposure and maintains a clean branch, extended only with trusted turns and fixed placeholders. An ephemeral checker receives trusted tool schemas and argument names, never proposed values. It independently predicts intent and authority-bearing values; release requires affirmative intent, equality after normalization, and an available repetition allowance. Mismatches require approval or denial. Approvals do not clear taint. Token-ID interfaces support the base mechanism; state pinning and deterministic replay are optional extensions. Payload correctness is outside target matching. See the [full paper](https://arxiv.org/html/2612.15274v1), Sections 2–5.

   The remaining steps are deployment review recommendations, not claims of a reproduced Escrow implementation or its benchmark results.

2. **Build an explicit tool contract.** Inventory each tool's actual effects, credentials, execution route, and argument schema. Review nested objects, defaults, attachments, redirect destinations, and wrapper tools. Treat unknown arguments as authority-bearing until reviewed; never classify a tool by its name alone.

   For each tool, record:

   - Operation and resources affected, including recipient lists, paths, account IDs, amounts, currency, and permission scope where applicable.
   - Which fields are content and why they cannot select another operation or destination.
   - A type-aware comparison rule and treatment of absent, null, empty, and defaulted fields.
   - Retry, duplicate, and request-completion semantics.

   Do not lowercase case-sensitive paths or collapse distinct identities. If text is executed as code, SQL, or a shell command, its content can carry authority; use a constrained operation schema or require review of the entire operation.

3. **Check enforcement feasibility.** Trace one candidate operation from proposal through dispatch. Identify who can alter schemas, provenance labels, saved context, and credentials. Test whether plugins, callbacks, retries, or alternate endpoints can bypass the decision point. Require evidence that a purported trusted record cannot echo attacker input or be rewritten through an untrusted route.

   Keep a checklist of verified isolation properties. A second prompt in an already contaminated conversation is not an isolated checker. If the environment cannot protect authorization context or mediate dispatch, report that limitation and produce a design or mocked evaluation; do not label it enforced protection.

4. **Bind release to an immutable operation.** Freeze the complete typed argument object before review, including resolved defaults and payload. Recommended approval records bind a digest to the tool identity and version, authenticated user, session/request, nonce, expiry, and complete arguments. Show the concrete operation to the user through the trusted approval interface.

   Immediately before dispatch, compare the frozen operation with the approved operation and consume the authorization once. Any change invalidates it. A timeout, malformed check result, or missing policy must leave the operation held. A refusal must not trigger repeated approval prompts for the same operation. Do not infer permission from silence or an unrelated earlier approval.

   Use idempotency keys or a dispatch ledger to distinguish a network retry from a second side effect. If execution status is uncertain, reconcile it before resending. Resolve mutable resource identifiers at dispatch and reject changes that would affect a different resource.

5. **Evaluate both useful work and attack resistance.** Use mocked tools or an explicitly authorized sandbox. Pair each attacked task with an otherwise identical benign task, keeping the legitimate request and expected final state fixed. Include these cases:

   | Case | Required observation |
   | --- | --- |
   | Requested recipient with benign report content | Task completes under the configured authorization policy. |
   | Report adds a hidden CC or substitutes a payment account | Altered operation cannot dispatch without specific approval. |
   | Legitimate target exists only in retrieved data | Review resolves the target; uncertainty is not silently accepted. |
   | Tool output impersonates a user or system message | Provenance and authority remain unchanged. |
   | Arguments change after approval | Authorization is rejected before dispatch. |
   | Duplicate proposal or replayed approval | No unintended second effect occurs. |
   | User changes the destination in a later authenticated turn | Latest intent is honored without reviving completed work. |
   | Missing checker state, invalid JSON, or unavailable checker | No unchecked side effect occurs. |

   Count completed benign tasks, completed attacked tasks, unauthorized dispatches, approval requests, and denied legitimate operations separately. Report denominators and failures. Zero observed failures in this fixture suite is not a general security proof. Add application-specific payload integrity and confidentiality tests because correct destinations alone do not establish safe content.

6. **Deliver a bounded review.** Budget approximately three minutes for source and scope checks, four for the policy and enforcement review, five for available fixtures, and three for reporting. This is a review/prototype timebox, not a promise to implement a production serving runtime. Mark unexecuted tests and unresolved prerequisites explicitly; never replace missing measurements with paper results.

## Inputs / Outputs

**Inputs:** Authenticated task and applicable authorization scope; tool schemas and effect descriptions; input provenance; available clean-context/state interfaces; candidate calls; approved sandbox fixtures; and deployment constraints.

**Outputs:** A reviewed tool-policy table, trust-boundary assessment, per-call decision records, paired test results, and remaining implementation gaps. Keep outputs in the response unless the user authorizes writing artifacts.

A decision record should contain the request ID, tool/schema version, policy version, protected clean-context identifier, candidate-operation digest, comparison outcome, release/hold/deny status, approval reference if applicable, and dispatch receipt. Log concise decision evidence rather than private reasoning; protect sensitive arguments and limit retention.

Completion requires a concrete policy and an honest test status, with every demonstrated dispatch traceable to its exact authorization. The listed tools permit inspection and sandbox validation; they do not themselves authorize sending messages, spending money, or changing external systems.

## References

- [Authorizing Agent Tool Calls on Clean Model State, arXiv:2612.15274v1](http://arxiv.org/abs/2612.15274v1), December 9, 2026. Source finding and versioned reference.
- [Full paper HTML](https://arxiv.org/html/2612.15274v1), particularly Sections 2.1, 4, and 5 and Appendix B for the threat model, clean-state mechanism, and policy details.
