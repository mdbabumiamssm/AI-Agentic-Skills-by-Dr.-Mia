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
name: 'grounded-computer-use-policy-evaluation'
description: 'Audit computer-use actions against visible screen evidence, design counterfactual grounding evaluations, and assess Grounded Policy Learning using sensitivity, task completion, and invalid-action measures.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Grounded Computer Use Policy Evaluation

## Overview

Evaluate whether a computer-use agent selects actions supported by the current screen rather than merely following an expected task sequence. Use the Grounded Policy Learning (GPL) finding to guide counterfactual audits and compare grounding with task completion and invalid actions. Produce a bounded evaluation report or a reproducible evaluation specification; full training and benchmark runs are outside the 15-minute workflow.

## When to Use This Skill

- An agent clicks missing controls, types into an unconfirmed field, or reports success after an ineffective action.
- A policy appears to repeat memorized action sequences despite changes to the interface.
- A team needs paired screenshot evaluations that isolate reliance on current visual evidence.
- A proposed GPL experiment needs verification of available code, data, metrics, and baseline comparability.
- Task success improves, but the effect on unsupported or invalid actions remains unknown.

## Core Capabilities

1. **Verify evidence and implementation availability.** Read the versioned paper, its experimental appendices, and the linked repository before specifying a reproduction. Record access date, paper version, repository commit when obtainable, dataset versions, and missing artifacts. On 2026-12-03, the linked repository README provided GPL-Data access and CUASense evaluation commands, but did not document a GPL training command. Treat that as a verified documentation boundary, not proof that training code cannot exist elsewhere. Recheck availability at execution time. See the paper and repository in References.

2. **Audit action grounding.** For each sampled step, align the instruction, previous actions, current screenshot, proposed action, and subsequent observation. Record the visible target, its location, state, and relevant text. Classify support as supported, contradicted, or indeterminate; a target being offscreen or unreadable warrants uncertainty rather than an invented location. Assess keyboard actions through visible focus, active application, and applicable context. Separate intended effect from observed effect, and do not infer success solely from a plausible action.

3. **Construct controlled counterfactuals.** Hold the instruction and prior actions fixed. For a text counterfactual, change one screen-description sentence using an adjacent-state description while preserving the screenshot. For an image counterfactual, change one interface element using a realistic alternative state while preserving other content. Keep the two intervention types separate. Log the changed region or sentence, source provenance, unchanged fields, and why the original proposed action loses support. These are GPL-inspired local audit cases unless the official construction and validation procedure is followed.

4. **Measure meaningful screen dependence.** For action evaluation, compare original and edited screenshots with identical histories and decoding settings. Independently label the acceptable next actions for each state before inspecting policy outputs. Use repeated identical-screen samples to estimate sampling variability, and include irrelevant-edit controls where actions should remain stable. Reject edits that create impossible layouts, obvious editing artifacts, or ambiguous expected behavior. A changed action is useful only if it fits the changed state.

5. **Compare complementary outcomes.** Report task success, unsupported actions, invalid actions, and sensitivity separately. Define local unsupported-action rate as contradicted actions divided by actions with determinate grounding labels; report indeterminate counts separately. Define local invalid-action rate as actions violating declared interface or action-schema preconditions divided by all evaluated proposed actions. Declare these local operational definitions before scoring; neither is an official GPL metric. Use a fixed task set and evaluator for task success, retain failures and timeouts, and report numerator, denominator, exclusions, and uncertainty for every comparison.

6. **Use CUASense faithfully.** Use the official scorer for Screen Sensitivity Index (SSI), which corrects for repeated-sampling variability; do not rename a raw action-change percentage as SSI. The repository documents eight responses per context, temperature 1.0, and top-p 0.9. Record parser behavior and action-equivalence rules from the selected implementation. If the scorer or model endpoint is unavailable, provide a specification or explicitly labeled local diagnostic instead of a fabricated benchmark result. Sensitivity alone does not establish action correctness.

7. **Assess GPL against matched baselines.** Compare the unchanged base policy with a GPL checkpoint when available, keeping prompts, screenshot history, action schema, model serving, task budgets, and evaluator settings matched. Include existing task-completion and invalid-action baseline measurements; use an available outcome-reward policy as an additional comparator only when its configuration is documented. A local history-only or withheld-current-screen probe can diagnose shortcuts, but label it as a diagnostic ablation and acknowledge distribution shift. Split by source trajectory before creating variants to prevent related screens leaking across training and evaluation.

8. **Gate training prescriptions on verification.** Before suggesting executable training steps, verify the objective equations, pair orientation, reference-policy handling, token masking, data schema, optimizer configuration, checkpoints, dependencies, and hardware requirements against actual artifacts. The paper describes preference-based learning; do not substitute a generic online-RL recipe. If anything required is unavailable, identify the gap and provide an evaluation-only plan. Treat reported improvements as study-specific evidence, not expected gains for a new application.

9. **Evaluate MolmoWeb2 as an open visual web agent.** Verify access to a supervised fine-tuning (SFT) checkpoint and its same-size reinforcement learning (RL) successor, the evaluation harness, and task data. Record their versions and flag missing artifacts before running comparisons. Use only authorized tasks in a resettable browser environment. Restore the same browser and site state before each run and match task sets, step budgets, decoding settings, and scoring. Measure task completion, grounding errors, repetition loops without progress, and successful recovery after mistakes, including backtracking. Score correct refusals of harmful requests separately from false refusals of benign requests. Report per-step and end-to-end latency, GPU model and count, and peak memory use.

### Bounded workflow

- **Minutes 0–3:** Establish the target policy, available traces, task evaluator, and artifact status. Select a small, explicitly described sample; record selection bias.
- **Minutes 3–7:** Annotate visible evidence and action support. Identify ineffective actions and unsupported completion claims from subsequent observations.
- **Minutes 7–11:** Specify or inspect paired counterfactual cases and controls. Run a small audit only if the inputs and inference endpoint are already available; never imply that screenshots were inspected when only text logs were accessible.
- **Minutes 11–15:** Summarize counts, baseline comparability, limitations, and the next justified experiment. Mark unexecuted work as planned and missing metrics as unavailable.

### Interpretation and stopping rules

- Higher sensitivity with worse task success or more invalid actions does not demonstrate a better policy. Inspect whether changes are appropriate to the edited state.
- Keep text-description consistency, image grounding, and observed action effectiveness as separate findings. Fluent descriptions can still misstate the screen.
- Match the official experimental protocol when claiming reproduction. The paper reports OSWorld-Verified evaluation on 361 tasks, greedy decoding, and a 50-step limit; verify remaining settings in Appendix A.2 before execution.
- Stop short of training recommendations when essential implementation details cannot be checked. Deliver a concrete list of missing artifacts and an executable evaluation plan where possible.
- If traces or screenshots are absent, return a specification with required inputs and explicit unavailable results. Do not claim a completed empirical audit.

## Inputs / Outputs

**Inputs:** Task instructions; timestamped screenshots; action histories and action schemas; proposed actions and any screen descriptions; post-action observations; task outcomes and evaluator definitions; model/checkpoint identifiers; decoding settings; optional counterfactual pairs, inference endpoint, and GPL artifacts.

**Outputs:** A compact report containing:

- Artifact verification status with source links, versions, and unresolved implementation gaps.
- An evidence table with `case_id`, `trajectory_id`, `screen_ref`, `action`, `visible_evidence`, `support_label`, `invalid_reason`, and `observed_effect`.
- A pair manifest with `pair_id`, original and variant references, edit type, changed region or sentence, fixed context, acceptable actions, and quality-review status.
- A comparison table with policy identifiers, sample sizes, task-success counts, unsupported-action counts, invalid-action counts, indeterminate counts, and official SSI only when computed correctly.
- A decision grounded in observed tradeoffs, plus a reproduction or evaluation plan with missing prerequisites explicitly marked.

**Valid completion:** Every empirical claim has an input reference or source; local diagnostics are distinguished from official metrics; missing data are explicit; paired cases preserve their declared controls; and the report states whether it is an executed audit or a specification. Return the report inline unless the user requests saved artifacts.

## References

- [Grounded Policy Learning for Computer Use Agents, arXiv:2612.04357v1](http://arxiv.org/abs/2612.04357v1) — source finding; Hyunseo Yang, Byungwoo Jeon, Jinheon Baek, and Jinwoo Shin.
- [Versioned full text](https://arxiv.org/html/2612.04357v1) — Sections 3–4 and Appendices A and C for learning and evaluation details.
- [Official GPL repository](https://github.com/yanghyeonseo/GPL) — linked by the paper; verify current data access, CUASense implementation, and documented execution protocol before use.
- [MolmoWeb2: Advancing Open Visual Web Agents with Reinforcement Learning, arXiv:2612.27067v1](http://arxiv.org/abs/2612.27067v1)
