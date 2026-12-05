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
name: 'nethack-long-horizon-agent-evaluation'
description: 'Evaluate long-horizon agents in NetHack+ with controlled difficulty, checkpointed exploration, balanced progression metrics, and separate throughput measurements.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# NetHack Long-Horizon Agent Evaluation

## Overview

Use NetHack+ to evaluate long-horizon agent behavior under explicit environment settings and resource budgets. The source finding describes configurable mechanics, state restoration, and Gym and Verifiers integrations; this skill turns those capabilities into a reproducible pilot with auditable trajectories and separate performance and throughput reports. Treat a 15-minute execution as a bounded smoke evaluation, not a reproduction of the full research study.

## When to Use This Skill

- Compare agents or harnesses while controlling difficulty and observation access.
- Test whether checkpointed exploration improves on single-life or best-of-k play.
- Diagnose rapid descent without corresponding experience progression.
- Measure engine throughput independently of model latency and tool overhead.
- Prepare a reproducible NetHack+ evaluation configuration before a larger study.

## Core Capabilities

1. **Verify interfaces and pin dependencies.** Read the paper-linked NetHack-Hub README and the selected release documentation before constructing commands. Record repository commits, engine build, dependency versions, harness, model identifier, and metric implementation revision. The repository identifies `nethack_core` as its engine namespace and exposes `nethack-plus single`, `explore`, `summary`, and `compare`. Verify installed help before using flags; do not assume a package named `nethack-plus` on a registry is the intended implementation.

   For direct Verifiers use, check the documented compatibility: the inspected README specifies `vf-eval` with Verifiers 0.4.0 and notes a command change in 0.4.1. For Gym use, inspect the actual registered environment, constructor, reset/step return contract, seed handling, and checkpoint API. Do not invent a Gym ID or save/restore method name. If dependencies or interfaces cannot be verified, return a blocked preflight report with missing prerequisites instead of fabricated results.

2. **Control experimental conditions.** Export effective settings rather than relying on defaults. Record seed list, character configuration, difficulty overrides, observation format, action interface, vision mode, harness memory policy, and stopping rules. Change one factor per ablation unless a factorial design is explicitly requested. Keep development seeds separate from held-out evaluation seeds when optimizing prompts or memory.

   Explicitly resolve vision settings: the inspected repository documents fog-of-war as the CLI default but map revelation as the direct environment default. Recheck these defaults against the pinned version and record the effective value. Hidden engine state may support scoring and checkpoint validation, but must not enter a fog-of-war agent's observations.

3. **Run a bounded evaluation workflow.** Use approximately minutes 0–3 for preflight and configuration, 3–6 for reset/action/checkpoint smoke checks, 6–12 for a small pilot, and 12–15 for aggregation. These are operational time allocations, not benchmark claims. Declare limits for primitive game turns, model calls, attempts, tokens, cost, and wall time before launch. Stop at the first exhausted limit and distinguish truncation from death or ascension. If compilation or unavailable credentials consume the window, report the blocker and completed checks without claiming an evaluation passed.

   Run at least one reset and valid action; confirm observation shape, reward fields, termination handling, and cleanup. Prefer an existing validated installation. Launch paid remote evaluations only within the user's authorized budget. Preserve raw outcomes, including errors and incomplete runs.

4. **Audit checkpointed exploration.** Save game state together with the agent context required to resume. Attach checkpoint ID, parent ID, attempt ID, seed, game turn, settings hash, and state summary. Test restoration against observable state invariants; require deterministic replay only when the declared RNG policy supports it.

   The paper's PAE protocol restores checkpoint context, restricts cross-attempt information to orchestrator summaries and guidance, and does not restore the RNG stream. Match those rules when claiming PAE reproduction; label other variants explicitly. Log checkpoint selection and guidance. Never merge progress from mutually exclusive branches into a fictional trajectory.

   Compare single-life, best-of-k independent lives, and checkpointed search using the same declared attempt budget and comparable per-attempt caps. Report total calls, turns, tokens, elapsed time, and cost because equal attempt counts do not guarantee equal compute. Include checkpoint creation and orchestration costs.

5. **Compute balanced progression correctly.** The paper defines `BAL_min = min(p_d(d), p_x(x))` and `BAL_max = max(p_d(d), p_x(x))`, with maximum depth and experience attained along a rollout and human-derived progression mappings. Load the official mapping and aggregation implementation from the pinned source; do not substitute raw depth/experience minima or arbitrary normalization. Record score units explicitly. If the mapping is unavailable, report raw depth and experience and mark both BAL scores unavailable.

   Keep scores per attempt and complete trajectory lineage. Specify how best-of-k or search-run results are selected, and retain the selected attempt identity. Report sample count, per-seed values, mean, median, and variability where sample size permits. Do not treat correlated checkpoint branches as independent seeds. Include death, ascension, truncation, and failure counts so partial progress is not confused with game completion.

6. **Separate systems speed from task outcomes.** Measure primitive environment transitions per second under a fixed action workload, hardware, worker count, batch size, and reset policy. Report warm-up exclusion and timing boundaries. Measure end-to-end agent latency separately, including inference, tool calls, and checkpoint operations. A macro action or LLM call can contain multiple primitive transitions and must not be counted as one equivalent engine step.

   The supplied finding reports 2.1x NLE throughput at 64 games per thread and 30-attempt full-vision PAE results of 11.4% BAL_min and 34.7% BAL_max. These are source-reported results, not acceptance thresholds or expected local outcomes. Reproduction claims require matching the source protocol, metric revision, visibility, budgets, and aggregation; otherwise describe the run as a pilot or adaptation.

## Inputs / Outputs

**Inputs**

- Verified NetHack+ source or installed build, selected Gym or Verifiers interface, and available compute.
- Agent/model and harness configuration, action and observation interfaces, and any authorized inference credentials.
- Seed list, difficulty and vision settings, checkpoint/RNG policy, and evaluation mode.
- Wall-time, attempt, turn, model-call, token, and cost limits; output destination and official scoring implementation.

**Outputs**

- A run manifest containing effective configuration, versions, seeds, budgets, source links, and exact invocation.
- A trajectory log containing attempt/parent/checkpoint identifiers, actions, game turns, depth, experience, termination reason, and resource usage.
- A checkpoint index and restoration-check result when checkpointing is enabled.
- A results table with per-seed progression metrics, sample counts, resource totals, and separately labeled engine throughput and end-to-end timing.
- A short report stating `passed`, `partial`, or `blocked`, completed checks, missing evidence, and any protocol deviations.

**Completion criteria:** Within 15 minutes, produce either a validated bounded pilot report or an explicit partial/blocked report. Mark the pilot passed only when reset/action handling succeeds, required restoration checks pass, and every reported metric is traceable to logs and a verified scorer. Missing metrics remain unavailable rather than zero. A pilot does not establish statistical superiority or successful full-study reproduction.

## References

- [NetHack+: A Configurable Environment for Long-Horizon Agent Research, arXiv:2612.06161v1](http://arxiv.org/abs/2612.06161v1) — source finding and reported benchmark claims.
- [Paper methods and evaluation protocol](https://arxiv.org/html/2612.06161v1) — metric definitions, checkpoint context, and RNG policy.
- [NetHack-Hub](https://github.com/liujonathan24/NetHack-hub) — paper-linked implementation; README documents interfaces, dependency compatibility, and vision defaults. Pin a revision before execution because the main branch can change.
