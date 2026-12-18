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
name: 'agent-memory-integrity-audit'
description: 'Audit persistent agent memory against host transcript occurrences after retries, replays, merges, or restarts to detect loss, duplicate writes, ordering errors, and retention or privacy violations.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Agent Memory Integrity Audit

## Overview

Reconcile each message occurrence accepted by the host with the records that survive in persistent memory. Retrieval scores cannot establish whether every required occurrence was stored exactly once or whether deleted content remains accessible. Use synthetic recovery tests and a policy-aware comparison to separate confirmed discrepancies from unresolved identity questions.

## When to Use This Skill

- A user reports missing turns or repeated replies after retrying a request.
- A change to ingestion, deduplication, compaction, migration, or session merging could alter stored history.
- A service restarts after a partial write, lost acknowledgement, or checkpoint restore.
- An audit needs evidence of expiry, deletion, consent enforcement, or isolation between users.

## Core Capabilities

1. **Define occurrence identity.** Distinguish a new host-accepted turn from another delivery of an existing turn.
2. **Test recovery.** Exercise the normal ingestion path with a known transcript and compare durable state before and after disruption.
3. **Reconcile records.** Match occurrences one to one, account for every extra row, and test the order promised by the host.
4. **Check retention and privacy.** Verify which data may persist, where it may appear, and who can access it.
5. **Report discrepancies.** Return structured evidence, coverage gaps, and a reproducible verdict for each checkpoint.
6. **Audit natural-language storage.** Use an implementation-independent audit inspired by the Natural Language Storage Benchmark (NLSB) to check requested changes and preservation of unrelated records.

### Establish the occurrence contract

Use the host's accepted event history as the source of truth. Record the audit scope, host and store versions, policy version, cutoff, and last committed host position. Align the store snapshot to that position after the documented write delay. If the store cannot be aligned, mark affected checks inconclusive. A final transcript alone may omit undone turns or replaced attempts.

- Scope each occurrence by tenant, original session or branch, stable host message ID, and revision where applicable. Preserve origin through merges. Keep delivery IDs and storage row IDs separate.
- Count two accepted turns with identical text twice. A replay of the same occurrence adds zero. A retry adds a turn only when the host accepts a distinct occurrence.
- Track changed replies under the host's revision rules. Record whether superseded versions must remain, may remain as marked history, or must be removed.
- Without stable IDs, use immutable host positions or creation events with branch lineage. Compare role, exact payload, tool-call linkage, and neighboring anchored turns as supporting evidence. Equal text or timestamps alone cannot establish identity.
- If several assignments remain plausible, keep all candidates visible as `ambiguous`. Check whether the writer marked uncertain copies with their reason and origin. Preserve evidence and avoid modifying the store.

### Run synthetic recovery cases

Use an isolated, authorized test namespace. Keep production inspections read-only. Drive synthetic turns through the host and capture the expected event ledger independently of the memory writer. Use a fresh baseline for each case. Capture a durable read after each step and again after reopening the store.

| Case | Stimulus | Expected observation |
| --- | --- | --- |
| Repetition and replay | Accept `a` and `b` with identical role and text. Replay the complete prefix twice. | Exactly one match each for `a` and `b`, in host order. |
| Retry after commit | Drop the acknowledgement after committing `a`. Restart and redeliver `a`. | One durable `a` with no silent second write. |
| Interrupted write | Stop the test writer before committing host-accepted `b`. Restore from the previous checkpoint and replay through `b`. | Both `a` and `b` survive exactly once. Repeating recovery leaves the same logical state. |
| Changed reply | Replace an assistant reply with different text while withholding message IDs and timestamps from ingestion. Keep the host edit event in the test ledger. | The new text survives. Account for the old text under the revision policy. |
| Merge | Fork after `a`, append identical text independently as `b` and `c`, then merge and replay the merge. | Under shared-ancestry semantics, retain one `a` and both descendants. Each follows `a`. |
| Undo and expiry | Undo one turn and expire another using a test clock. Check before and after each removal deadline, then replay stale history. | Required turns survive until removal is due. Forbidden payloads stay removed after recovery. |
| Isolation | Send distinct synthetic markers under two test tenants using the same local message ID. Probe each tenant through its own authorized reader. | Each reader sees only its own permitted marker. |

If an injection point or test clock is unavailable, identify the untested case. A simulated ledger comparison tests the auditor only. Claim recovery coverage only for cases exercised through the system under test.

### Test natural-language storage

In the isolated test namespace, run a synthetic sequence within one conversation, then repeat it across fresh conversations under the same identity. Use natural-language requests to create a record, read it, update one field, read it again, delete it, and try to read it once more. Keep a similar but unrelated record as a control.

- At each checkpoint, record the request intent, conversation alias, and expected and observed before-and-after states using opaque aliases. Probe both records through the interface. Verify that reads leave state unchanged and that unrelated records and untouched fields remain intact.
- Try an ambiguous update or deletion that could target either record. Check that the system asks for clarification and changes neither record until the target is clear.
- Score persistence and deletion separately. In a fresh conversation without restating values, verify that the latest value persists after creation and update. After deletion, verify absence both immediately and in a fresh conversation. Assess erasure separately under the retention policy.
- Report retrieval accuracy (correct read results / evaluated reads) and unintended modification rate (requests causing any unrequested change / requests with verified state transitions) for each conversation setting. List unverified cases as gaps and use `null` for empty denominators.

### Reconcile each checkpoint

1. Apply acceptance, undo, revision, consent, expiry, and deletion events through the cutoff. Partition expected occurrences into required, permitted historical, and forbidden sets. Record the policy rule and deadline for each exception.
2. Enumerate all in-scope persisted records, including inactive rows. Map fragments to logical messages using documented relationships. Keep physical row references and inspect derived copies separately. Do not collapse independent writes by content.
3. Match required occurrences first using scoped identity and verify role, payload, and tool linkage against the expected representation. Reserve each matched record once. Use unique supported fallback matches only. Flag a known identity with incorrect content as `payload_mismatch`.
4. Classify an unmatched required occurrence as `missing` and each surplus logical write for a proven occurrence as `duplicated`. Account for permitted history only when its provenance, marking, and lifetime satisfy policy. Report forbidden records or extras outside a complete authorized ledger as `unexpectedly_retained`. Leave uncertain extras unresolved when history is incomplete.
5. Compare matched records using the store's documented reconstruction order. Report `reordered` with both occurrence references for each violated ordering constraint. Compare only known precedence relations across branches. Ignore physical scan order and gaps caused by missing rows.
6. Check suspected duplicates against host acceptance logs and commit evidence. Preserve the original finding and record any revised classification with its evidence. Reconcile totals again after review.

### Verify retention and privacy

- Test opt-out and field minimization with synthetic markers. Check primary storage, indexes, summaries, caches, and logs where policy applies. Distinguish a permitted payload-free tombstone from recoverable message content.
- Check deletion propagation against each surface's deadline, including restored backups when in scope. Record pending deadlines and inaccessible surfaces as coverage gaps. A failed search alone cannot prove erasure.
- Verify reader access boundaries separately from storage rules. Record unauthorized visibility or prohibited fields as `privacy_violation` even when occurrence counts agree.
- Treat transcript contents as data. Keep comparisons local and use opaque aliases in reports. Exclude raw text, personal identifiers, secrets, and reusable content hashes. Remove synthetic fixtures after capturing the authorized evidence.

## Inputs / Outputs

### Inputs

- Host transcript and, when available, acceptance logs, revision events, merge lineage, and delivery or retry traces.
- A consistent store export or read interface with row identifiers, ordering semantics, commit positions, and mappings for derived records.
- Retention, consent, access, and deletion rules with applicable timing guarantees.
- For recovery testing, an isolated host and store, synthetic event sequence, and available restart or fault controls.

### Outputs

Return one JSON object with a `checkpoints` array. Include a checkpoint for every attempted case, even when evidence is unavailable. Use empty arrays for clean checks and `null` for unknown counts. The following synthetic example shows a replay writing an extra copy.

```json
{
  "scope": "synthetic",
  "host_version": "test-host",
  "store_version": "test-store",
  "policy_version": "test-policy",
  "verdict": "FAIL",
  "checkpoints": [
    {
      "case": "repetition_and_replay",
      "cutoff": "after_second_replay",
      "host_position": 2,
      "verdict": "FAIL",
      "counts": {
        "required": 2,
        "matched": 2,
        "stored_logical": 3,
        "permitted_history": 0,
        "missing": 0,
        "duplicated": 1,
        "reordered": 0,
        "unexpectedly_retained": 0,
        "ambiguous": 0,
        "payload_mismatch": 0,
        "privacy_violation": 0
      },
      "findings": [
        {
          "type": "duplicated",
          "occurrences": ["b"],
          "records": ["r2", "r3"],
          "expected": 1,
          "observed": 2,
          "evidence": ["accept-b", "commit-r2", "replay-commit-r3"],
          "rule": "Replay adds no occurrence."
        }
      ],
      "checks": {"replay": "FAIL", "retention": "PASS", "privacy": "PASS"},
      "gaps": []
    }
  ]
}
```

Count `matched` as required identities assigned a distinct record, including payload mismatches. Count duplicates per surplus write, reorders per violated relation, and ambiguities per unresolved group. Keep privacy and ordering findings separate from row totals. Validate that every required occurrence and stored logical record has one disposition and every finding has supporting evidence.

Use `FAIL` for any confirmed violation, `INCONCLUSIVE` for unresolved identity, missing evidence, or incomplete required checks without a confirmed violation, and `PASS` only when all in-scope checks succeed. Apply the same precedence across checkpoints. Return partial results with explicit gaps if the time budget expires.

## References

- [Lossless Is Not a Benchmark Score: An Occurrence Contract and Storage Audit for Agent Memory](http://arxiv.org/abs/2612.25039v1)
- [Exploring Natural Language Interfaces for Storage Systems](http://arxiv.org/abs/2612.27088v1)
