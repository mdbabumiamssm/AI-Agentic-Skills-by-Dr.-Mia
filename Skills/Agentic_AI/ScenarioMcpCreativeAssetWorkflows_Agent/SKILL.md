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
name: 'scenario-mcp-creative-asset-workflows'
description: 'Use Scenario MCP to select models, estimate costs, obtain spending approval, and generate and verify consistent image, video, audio, and 3D assets from authorized references.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Scenario MCP Creative Asset Workflows

## Overview

Turn a creative brief into a priced production plan and, when authorized, a verified set of Scenario assets. Track which references, model settings, and paid operations produced each deliverable so a team can review consistency and repeat the work.

## When to Use This Skill

- Compare Scenario models or quote a batch before committing credits.
- Generate images, video clips, audio, or 3D models for a shared character, product, or brand.
- Carry an approved design into another medium, such as animating a keyframe or building a textured mesh from concept views.
- Audit an existing batch, resume an interrupted job, or reproduce a selected variant.

## Core Capabilities

1. **Define acceptance criteria.** Give each deliverable an ID, quantity, format, destination, and observable checks. Separate fixed traits such as silhouette, logo placement, and voice from allowed changes such as pose, lighting, or tempo. Identify which outputs must pass review before later stages use them.

2. **Discover available operations.** Use an already configured, authorized MCP client accessible through the allowed tools. Confirm the Scenario workspace and inspect its exposed operations, input schemas, model catalog, pricing options, and job retrieval methods. Distinguish read-only queries from uploads, generation, and other mutations. If access is missing, return a local plan with unknowns marked and identify the missing capability. Never invent tool names or silently switch providers.

3. **Check reference rights and external access.** For each reference, record its origin, permitted transformations, intended distribution, and any required likeness or voice consent. Confirm permission to send the specific prompts and files to the named service and workspace before transmitting them, including for quotes. Prefer authorized existing asset IDs and send only necessary inputs. If permission is unclear, hold the affected step and describe what needs clearance. Obtain separate authorization for training, public sharing, or transfer to another service. Keep credentials and temporary access links out of prompts, logs, and manifests.

4. **Select a model for each stage.** Filter by supported input type, reference controls, required output specifications, and usage restrictions. Compare viable candidates on quoted cost and the controls that protect fixed traits. For example, when animating an approved still, verify that the model accepts a starting frame. Record the chosen model ID, available revision, and selection reason. Flag any unmet requirement before proceeding.

5. **Price the complete request.** Use a confirmed non-billable quote operation or current documented rates for the exact settings. Record the source, time, billing unit, and quote expiry if supplied. Multiply billable quantities by their rates and sum all stages, including previews, variants, upscaling, conversions, and any planned retries. Count batch quotes once. Keep credits and currency separate unless the service supplies a conversion. Mark unknown charges explicitly and stop before spending if the total cannot be bounded.

6. **Confirm the spending limit.** Present the workspace, models, quantities, external inputs, estimated total, maximum charge, and retry allowance. Proceed with billable work only under explicit approval covering that scope and cap, including any applicable approval already given. A balance alone grants no spending authority. Before each submission, check that settled charges plus outstanding commitments plus the next maximum charge fit the cap. Refresh expired quotes and seek renewed approval for changes outside the approved scope or limit.

7. **Run and reconcile jobs.** Submit only approved stages. When an approved preview is part of the plan, compare it with the reference before expanding the batch. Save each returned job ID immediately and poll within the service limits. After a timeout, reconcile job history and charges before retrying. If submission status remains uncertain, report it as pending and do not resubmit. Stop retries when the allowance is exhausted. Preserve accepted outputs when revising failed items.

8. **Verify the delivered assets.** Match returned IDs and counts to the brief, retrieve outputs into the authorized destination, and confirm each file opens or decodes. Compare the batch against the approved reference and against adjacent shots or variants. Record observed differences and mark checks that could not be performed as unverified.

   | Medium | Technical checks | Consistency checks |
   | --- | --- | --- |
   | Image | Dimensions, format, transparency | Facial features, palette, exact lettering and logos |
   | Video | Duration, resolution, frame rate, playback | Identity and motion across cuts, flicker, continuity with the keyframe |
   | Audio | Duration, sample rate, channels, clipping | Voice or instrument character, timing, audible seams |
   | 3D | Import, scale, axes, mesh integrity, linked textures | Silhouette from multiple views, proportions, materials |

9. **Record the production history.** Link each output to its parent assets and job. Reconcile actual charges against estimates, retaining unresolved charges as pending. Preserve the exact authorized settings for a repeat run and flag unavailable revisions, hidden defaults, or unsupported seeds. A repeat run may produce different bytes. Use checksums to identify the accepted files.

## Inputs / Outputs

**Inputs**

- Creative brief, deliverable specifications, fixed traits, allowed variations, and review criteria.
- Reference files or asset IDs, rights and consent records, approved external destinations, and workspace access through the configured client.
- Budget unit and ceiling, approved scope, retry policy, and any prior manifest or job IDs.

**Outputs**

- A stage-by-stage estimate with model choices, assumptions, approval status, and any blockers. For a quote-only request, end here without submitting jobs.
- Verified assets or authorized asset IDs, with failed, pending, and unverified items listed separately. Report actual and outstanding charges in their original units.
- A reproducible manifest in JSON or YAML. Use one record per output variant, linked to a shared job record so the batch cost is counted once. Return it inline when no file destination is authorized.

| Manifest record | Fields to preserve |
| --- | --- |
| Run | Run ID, UTC timestamp, workspace, brief version, acceptance criteria, approved scope and cap, approval reference |
| Reference | Stable ID or local path, file checksum when available, origin, permitted use, consent reference, transfer clearance |
| Job | Stage, parent IDs, operation, model ID and revision, exact prompt and exclusions or secure versioned pointers, effective parameters, seed if supported, job ID, attempt, status |
| Cost | Job ID, quote source and time, expiry, quantity, rate, unit, estimate, maximum, actual charge or pending status |
| Output | Variant ID, job ID, asset ID, local path if saved, SHA-256 for downloaded files, observed media properties, check results, deviations, review decision |

Use explicit unknown values for unavailable fields. Before a rerun, verify reference checksums, rediscover the model and settings, and check current pricing and authorization.

## References

- [Scenario skills for creative asset workflows](https://github.com/scenario-labs/skills)
