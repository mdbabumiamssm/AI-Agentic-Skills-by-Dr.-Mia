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
name: 'anytime-valid-paired-llm-evaluation'
description: 'Design sequential paired LLM evaluations with task-level evidence, predictable generation depth, cost-aware allocation, and anytime-valid stopping.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Anytime-Valid Paired LLM Evaluation

## Overview

Compare two LLMs while treating each task as the experimental unit and allocating repeated generations according to cost. Produce an auditable evaluation protocol or replay report that distinguishes statistical evidence, computational expense, and unresolved assumptions.

## When to Use This Skill

- Multiple responses are generated for each evaluation prompt.
- Evaluation may stop early when evidence is sufficient.
- Task setup and additional generations have different costs.
- A paired comparison needs an audit for pseudoreplication or adaptive sampling errors.

## Core Capabilities

1. **Specify the paired experiment.** Record model versions, prompt templates, decoding settings, scorer version, task population, pairing mechanism, and score bounds. Fix the comparison direction, null margin, significance level, budget, admissible depths, and missing-response policy before evaluation. Distinguish expected per-generation quality from pass-at-k or best-of-k; changing the target metric requires a fresh method check.

2. **Apply the verified method contract.** The following notation and rules follow Section 3 and Appendix A.3 of the [full method](https://arxiv.org/html/2612.17256v1).

   Assume independent population-sampled tasks and conditionally i.i.d. repetitions. Set X_gi=S_Agi−S_Bgi in [-1,1], Y_g=mean_i(X_gi), and test H0: Delta<=Delta0, where Delta is the population mean task effect. Require -1<Delta0<1.

   Before observing task g, choose J_g and lambda_g using completed tasks only. With d=max(Delta_hat−Delta0,0), use:

   ```text
   v_hat(J) = tau_hat² + sigma_hat²/J
   lambda_g = clip(d / (v_hat(J_g) + d² + gamma_g),
                   0, (1-epsilon)/(1+Delta0))
   E_0 = 1
   E_g = E_(g-1) * (1 + lambda_g*(Y_g-Delta0))
   ```

   Here tau² and sigma² denote between-task and within-task variance, epsilon is in (0,1), and gamma_g is positive and vanishing. Validity requires E[Y_g(J)|history]<=Delta0 under H0 for every allowed J.

   For C(J)=c0+c1*J, general depth minimizes C(J)*v_hat(J); effect-aware depth minimizes C(J)*(v_hat(J)+d²). The latter uses a quadratic approximation with an admissible unconstrained bet. Reject at E_g>=1/alpha. See Appendix C.1–C.2 for estimators and integer selection.

3. **Verify implementation before execution.** Fetch the versioned full text and reconcile equations (1)–(5), Appendix A.3, and Appendix C.1–C.2 with the proposed implementation. Record equation-to-code mappings, variance floors, initialization, regularization, clipping, and tie handling. If the full method cannot be retrieved, deliver a blocked implementation checklist; do not reconstruct undocumented details from the abstract.

   Declare startup estimates explicitly. A conservative implementation option is zero betting until enough completed tasks support the estimators; label this as an implementation choice. Ensure the pilot includes repeated observations if within-task variance must be estimated. Handle zero denominators and nonfinite estimates before choosing any bet. Enumerate the allowed finite depth grid rather than relying on unqualified rounding. Measure c1 as the cost of a complete paired repetition, including both models and scoring.

4. **Execute an auditable sequential loop.** Reserve enough budget for the whole next task; record the selected depth, bet, and history cutoff before dispatch. Apply the predefined failure policy to timeouts and missing pairs. Update evidence once the task is complete, using log1p for numerical stability. Record actual costs separately from planning estimates. Never shorten a task after seeing favorable responses, select the next prompt using its hidden score, or silently discard failed generations.

   Stop on threshold crossing, exhausted budget, exhausted eligible tasks, or a declared operational limit. Report non-rejection as inconclusive, not equivalence. Preserve the first crossing even if later evidence declines. A finite benchmark traversed without replacement needs a separate conditional-mean justification; random ordering alone does not establish the population-sampling assumption. Reused cached responses do not create new independent observations.

5. **Validate statistical and software behavior.** Before costly generation, replay a small bounded fixture. Check score bounds, exactly one update per completed task, positive factors, and identical replay results. Changing task g's outcomes must not change its precommitted depth or bet. Test all-zero differences, minimum and maximum scores, a one-repetition task, unavailable variance estimates, and insufficient remaining budget. For a new implementation, simulate independent null trajectories with task clustering and report rejection frequency with Monte Carlo uncertainty; simulation supports debugging but does not replace the validity argument.

6. **Report uncertainty and limitations.** Report task count separately from generation count, an equally weighted descriptive task mean, current and maximum log-evidence, threshold, stopping reason, depth history, and spending. Do not interpret an e-value as a posterior probability. Do not attach an ordinary fixed-horizon confidence interval to an adaptively stopped result and call it anytime valid. Supply a confidence sequence only when its construction or test inversion has been separately verified; otherwise state that no sequential interval was computed.

   Account for multiple model comparisons or directions with a prespecified error allocation. Keep policy tuning separate from validation. For repeated simulation comparisons, report uncertainty across independent trajectories and use paired trajectory differences when randomization is shared. Label retrospective best-policy selection as descriptive. Flag task drift, scorer changes, outcome-dependent failures, and dependent generations as assumption concerns instead of asserting unconditional validity.

## Inputs / Outputs

**Inputs:** Paired task identifiers and scores or a generation specification; model and scorer configurations; task-sampling protocol; alpha and Delta0; budget and cost units; depth grid and pilot settings; random seeds; and access to the versioned method.

**Outputs:** A protocol with an assumption checklist and equation mapping; a task-level audit ledger containing history cutoff, depth, bet, paired count, task mean, log-evidence, and cost; and a decision report with uncertainty limitations. When data or method access is missing, return a clearly marked protocol or blocked report rather than fabricated results.

**Completion target:** Within 15 minutes, review inputs and produce a valid protocol or a small existing-data replay with the required report. Large live-generation runs may exceed this window; record their pending status without claiming that evaluation has finished.

## References

- Tatiana Bielakova. [Anytime-Valid LLM Evaluation with Cost-Aware Adaptive Generation Depth, arXiv:2612.17256v1](http://arxiv.org/abs/2612.17256v1), 2026. [Full method and appendices](https://arxiv.org/html/2612.17256v1); equation and assumption verification source.
