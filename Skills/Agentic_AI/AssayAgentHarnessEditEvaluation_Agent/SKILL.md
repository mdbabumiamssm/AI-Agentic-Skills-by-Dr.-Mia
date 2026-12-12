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
name: 'assay-agent-harness-edit-evaluation'
description: 'Evaluate prompt, tool, memory, and control-flow edits using failure localization, activation checks, paired counterfactual runs, and held-out confirmation.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# ASSAY Agent Harness Edit Evaluation

## Overview

Evaluate whether a harness edit repairs the failure it targets around a frozen model. ASSAY locates divergence in trajectory prefix trees, compares edited and baseline continuations from the same activation state, and confirms improvements on held-out states. This skill adds an engineering audit and independent regression checks so that a successful rerun alone cannot justify promotion.

## When to Use This Skill

- A prompt, tool wrapper, memory rule, or agent-loop change appears to fix a failed task.
- Repeated executions produce inconsistent results and the improvement may be sampling noise.
- A candidate succeeds without evidence that its changed logic executed.
- An automated harness-evolution process needs a reproducible acceptance gate.
- Several individually useful edits must be checked together before release.

## Core Capabilities

1. **Establish the protocol before implementation.** Read Sections 3.2–3.4 and Appendix A of the [full paper](https://arxiv.org/html/2612.17171v1). Extract tree scoring, screening quotas, local posterior calculations, task weighting, admission statistics, predictive stopping, and boundary extension rules into the evaluation plan. Resolve missing formulas before coding; if full text is unavailable, return a blocked plan rather than claim faithful reproduction.

2. **Locate and formulate hypotheses.** Pair each failed discovery trajectory with its closest passing prefix; rank divergence cases. Express each edit as a trigger, intervention, and proposed mechanism. Screen triggers offline and reject invalid or duplicate candidates. The trigger must use only information available at execution time.

3. **Run the paper's local comparison.** Test at most 20 activation states with two on/off pairs each; stop after 10 states for nonpositive mean effect. Forward at most three candidates meeting local posterior probability ≥0.9, positive task-weighted effect, and at least four states.

4. **Apply held-out admission.** Use one pair per task, batches of five, and a 20-state plan. Apply Appendix A.4's joint-outcome posterior, predictive stopping, and conditional extension to 120 states. Admission requires probability ≥0.9, positive effect, and at least four states. This is a Bayesian rule, not a frequentist error guarantee. These procedural details follow the [paper's methods and appendix](https://arxiv.org/html/2612.17171v1).

5. **Audit execution and regressions.** Use the implementation safeguards below as engineering additions to the paper protocol. Keep their results distinct from the paper's admission decision and report departures from the published procedure explicitly.

### Engineering execution safeguards

**Freeze the experiment.** Record the baseline revision, candidate diff, executor version, decoding settings, tool versions, evaluator version, task partitions, and resource limits. Retain discovery, admission, and independent regression partitions with explicit task identifiers. Keep admission traces inaccessible to candidate generation; if an edit changes after seeing admission results, allocate fresh confirmation data and record the reuse history.

**Make the hypothesis reviewable.** Record the suspected failure, observable trigger, exact changed behavior, predicted outcome, and evidence that would contradict the prediction. Distinguish uncertainty about the failure location from uncertainty about the candidate effect. Do not let a trigger inspect future observations, hidden answers, or evaluator-only fields.

**Verify restoration.** Define a checkpoint manifest covering conversation history, memory, environment state, pending action, tool outputs, and randomness configuration. Restore both arms independently and compare manifests before continuing. Keep full observations for replay even if tree indexing uses a shortened representation. Detect index collisions instead of treating similar text as proof of identical execution state.

**Instrument activation.** Log candidate identifier, trigger result, first activation step, and the resulting change to the action or context. Check that the edited arm applies the intended diff and that the baseline arm excludes it. Record nonactivation separately; never count it as evidence of repair. Keep model settings, continuation limits, and scoring identical across arms, and record the seed policy without assuming equal seeds force equal generated behavior.

**Handle invalid pairs.** Restore mutable resources between arms so one continuation cannot affect the other. Treat restoration mismatch, missing activation evidence, evaluator failure, and infrastructure timeout as invalid evidence rather than silently converting them into wins or losses. Record exclusions and replacement rules before collecting results. If reliable branching is unavailable, label whole-task comparisons as an alternative evaluation and leave the localized causal claim unverified.

**Retain independent regressions.** Run the final proposed harness on tasks excluded from proposal generation and admission, including previously passing workflows and tasks outside the trigger's intended scope. Set acceptable degradation and resource-cost tolerances before observing these results. Test combined edits together because separate candidate decisions do not establish compatibility. A regression-gate failure blocks release even when the statistical admission gate passes; retain the baseline and explain the failing cases.

**Bound the session.** Spend the first few minutes validating inputs and protocol, then execute only the paired batches that fit the remaining budget while reserving time to report. Within 15 minutes, return either a supported decision or an explicit incomplete/blocked result with completed evidence and next required work. Do not weaken sample requirements or treat the time limit as evidence of effectiveness. A complete experiment may require a separately budgeted continuation.

## Inputs / Outputs

### Inputs

- Baseline harness and candidate patch, or permission to formulate a candidate within a stated scope.
- Successful and failed traces with task IDs, observations, actions, outcomes, and execution settings.
- A restorable environment or deterministic replay adapter, plus an outcome evaluator.
- Discovery and admission task partitions and an untouched regression suite.
- Time, rollout, token, and cost budgets; predefined regression tolerances.
- Accessible full paper and a protocol extraction with section/equation references.

### Outputs

Return a compact evaluation record in the requested destination; do not create ancillary artifacts unless requested:

```text
candidate: identifier, baseline revision, diff, hypothesis
protocol: source version, equation references, settings, deviations
partitions: discovery/admission/regression IDs and leakage checks
localization: trace references, suspected divergence, uncertainty
replay: checkpoint identity, restoration checks, invalid-pair reasons
activation: trigger evidence, intervention evidence, coverage
pairs: task, state, phase, seed, baseline outcome, edited outcome
statistics: counts, effect, posterior result, stopping reason
regressions: standalone and combined-harness results, tolerance checks
resources: elapsed time, rollouts, tokens, cost when available
decision: retain / reject / inconclusive / blocked
next_step: missing evidence or release recommendation
```

Use `retain` only when the declared statistical and regression gates pass. Use `reject` for a completed negative decision or failed regression gate, `inconclusive` for insufficient valid evidence, and `blocked` for missing prerequisites. Separate measured outcomes from the proposed explanation; evidence of benefit alone does not validate every detail of the diagnosis. Do not deploy or merge the candidate merely because the evaluation recommends retention.

## References

- [ASSAY: Testing Harness Edits Where the Agent Fails, arXiv:2612.17171v1](http://arxiv.org/abs/2612.17171v1), December 10, 2026. Source finding.
- [Full paper: Sections 3.2–3.4 and Appendix A](https://arxiv.org/html/2612.17171v1). Authoritative experimental procedure; consult before implementing statistical gates.
