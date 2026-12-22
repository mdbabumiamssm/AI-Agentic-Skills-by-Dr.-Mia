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
name: 'frontend-art-direction-and-visual-validation'
description: 'Use visual references to design responsive interfaces, then inspect browser screenshots and test interactions across viewports to find and fix hierarchy, layout, and accessibility defects.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Frontend Art Direction and Visual Validation

## Overview

Translate a visual brief into concrete choices about what people should notice first, read next, and be able to do. Compare those choices with the rendered interface at several viewport sizes, then use browser interaction tests to catch problems a screenshot cannot reveal.

## When to Use This Skill

- Build or redesign a page, component, or user flow from a brief, mockup, or reference image.
- Resolve competing calls to action, inconsistent typography, or a layout that obscures important content.
- Investigate clipping, awkward wrapping, inaccessible controls, or regressions after a responsive layout change.
- Review a rendered interface against an approved design before handoff.

## Core Capabilities

1. **Establish the visual direction.** Identify the audience, primary task, and intended reading order. Start with supplied references and existing product screens. For each useful example, name the feature to carry forward and its purpose. If references are missing, derive a direction from the content and existing design system and state the assumption.

2. **Specify constraints before styling.** Map headings, body text, labels, and actions to typefaces, fallbacks, sizes, weights, and line heights. Define content width, gutters, spacing, alignment, image crops, and color roles. Reuse existing design tokens where they fit. Turn subjective goals into visible checks. For example, a subdued secondary action should remain legible while the primary action draws attention first.

3. **Build for changing content and space.** Use semantic elements and keep the reading and keyboard order logical as columns stack. Let text wrap and containers grow. Choose layout transitions where real content begins to crowd or overlap. Try long labels, missing images, and relevant empty, loading, or error states. For a review-only request, inspect the existing implementation and recommend changes without editing it.

4. **Capture comparable browser views.** Open the target route in a browser using the available preview or test tooling. For an existing interface, capture a baseline before editing. Use the requested viewport sizes or select narrow, intermediate, and wide views. Check both sides of a layout transition. Record dimensions in CSS pixels, content, and interaction state. Wait for fonts, images, and layout to settle before capturing each screenshot.

5. **Inspect the screenshots.** Compare the initial viewport with the intended reading order, then inspect the full page for broken alignment, uneven spacing, clipped content, and unintended horizontal scrolling. Compare equivalent states side by side. When a difference appears, inspect computed styles and element bounds to distinguish a layout fault from a missing asset or unexpected font fallback.

6. **Exercise the primary task.** Use keyboard and pointer input, plus touch where available. Check focus visibility and order, control names, activation, error recovery, and focus return after closing overlays. Inspect the accessibility tree and measure foreground and background contrast against the project's accessibility target. Enlarge text and check that controls remain reachable and labels readable.

7. **Correct and recheck.** Prioritize blocked tasks, hidden content, and accessibility failures before cosmetic refinements. Fix the underlying constraint at the narrowest appropriate scope. For example, if a wrapped label disappears, inspect the container's fixed height before reducing the type size. Repeat the failing interaction and recapture the same view with the same content. Check adjacent widths and other affected states for regressions.

## Inputs / Outputs

**Inputs**

- The page, component, or flow in scope, its primary task, and any requested acceptance criteria.
- Available reference images, brand guidance, design tokens, assets, and representative content.
- A runnable project or preview URL, relevant states, and target browsers or viewport sizes when specified.

**Outputs**

- A short visual brief linking reference features to typography, layout, and responsive behavior.
- The revised interface or, for a review, prioritized findings with reproduction steps and proposed corrections.
- A verification record listing each route, viewport, state, expected behavior, observed result, and retest outcome. Link available before-and-after screenshots to the corresponding findings.
- Identify unresolved defects and untested conditions. If a browser or screenshot viewer is unavailable, report which checks remain unverified and keep source-level observations separate from rendered results.

## References

- [taste-skill](https://github.com/Leonxlnx/taste-skill) covers frontend art direction, visual references, and browser review.
