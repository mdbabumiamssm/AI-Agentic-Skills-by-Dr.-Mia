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
name: 'text-to-sql-semantic-regression-testing'
description: 'Test generated SQL against a reference filter by recombining observed column values into boundary cases that expose missing or overly restrictive conditions even when the original rows match.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Semantic Regression Testing for Text-to-SQL Agents

## Overview

A generated query can return the expected rows when two conditions happen to hold together in the original data. Build test rows from the reference filter before inspecting predictions, then compare both row membership and final answers in isolated fixtures. Report the exact domain on which agreement was established.

## When to Use This Skill

- A text-to-SQL prediction passes an execution test, but the data may hide a missing condition.
- A model, prompt, or schema change may have shifted a threshold or changed an inclusive bound.
- A benchmark needs reusable cases that distinguish filters independently of any particular prediction.

## Core Capabilities

1. **Define the supported filter class.** Parse the reference SQL in its native dialect and bind parameters. For a single table, intersect comparisons of each column to typed constants using `=`, `<`, `<=`, `>`, `>=`, or `BETWEEN` joined by `AND`. Equality gives a singleton when the value is present. An unconstrained column spans its entire domain.

   Use the boundary argument only when both filters reduce to one interval per column over the same finite, totally ordered, non-null domains. Test nullable cases separately under SQL three-valued logic. Treat disjunctions, noncontiguous sets, column-to-column comparisons, joins, subqueries, and expressions without a verified interval reduction as empirical tests only.

2. **Freeze the reference domains.** Collect distinct observed values per eligible column from the original snapshot, including columns the reference leaves unrestricted. Use database ordering, collation, precision, and time zone. Keep synthetic values out of these domains. Record any excluded columns and limit subsequent claims to the tested dimensions.

   For each column, retain the observed values satisfying its reference bounds. The Cartesian product of these retained sets gives the qualifying combinations before cross-column constraints. An empty result on the original table alone does not establish that this product is empty.

3. **Derive the test rows.** Plan cases from the reference and snapshot alone. Count an original row toward coverage only after checking its membership. Reuse rows across obligations and deduplicate identical cases.

   - **Nonempty qualifying product.** Choose a qualifying combination as an anchor. For each column, cover its first and last accepted values with qualifying rows. A single qualifying row may cover several endpoints. Add rows for uncovered endpoints by changing the anchor or combining compatible endpoints.
   - **Outside each bound.** For each nearest observed predecessor below or successor above the accepted interval, require one rejected row with that value and all other columns inside their intervals. Reuse an existing row only if it violates that bound alone. A side with no outside value cannot expose further widening on this domain.
   - **Empty qualifying product.** Any untested combination could be the sole value accepted by a competing conjunction of equalities. Enumerate all remaining combinations when feasible. Otherwise use a deterministic budget, record the untested count or its upper bound, and mark coverage partial.
   - **Nulls.** Where permitted, exercise observed `NULL` values separately. Record `TRUE`, `FALSE`, or `UNKNOWN` for each predicate when diagnosing a difference. Only `TRUE` passes `WHERE`.

4. **Preserve database constraints.** Use a disposable database with the original schema, relevant parent rows, and matching engine settings. Keep primary keys, uniqueness, foreign keys, checks, generated columns, and documented business rules intact. Supply fresh fixture identifiers only for untested identity fields. Never change a tested value to make a case fit.

   Validate each row in isolation. When a key conflicts, try a separate valid fixture or replace a row in the disposable copy while preserving dependencies. If necessary, vary other in-range values to satisfy the same test obligation. Record infeasible or unresolved cases and their reasons. Never disable constraints or write to the source database.

5. **Compare membership and answers independently.** Accept only side-effect-free queries and run them with read-only privileges, a timeout, and identical bindings. Compare the original snapshot first, then restore the same baseline for each synthetic case. Use the same fixture state for both queries and discard it after comparison.

   Compare final results as multisets, preserving duplicates and nulls. Check sequence when ordering is required and flag unresolved ties affecting `LIMIT`. For supported filters, also run separate selections of stable row identifiers using each original `WHERE` clause before projection, aggregation, `DISTINCT`, or limiting. Without stable keys, track the test row in a separate fixture. If membership cannot be isolated reliably, report only the observable answer difference.

6. **Diagnose and replay counterexamples.** A candidate-only row indicates over-selection. Check for an omitted condition, a widened bound, or an unintended alternative. A reference-only row indicates under-selection. Check for an extra condition, a tightened bound, or an excluded endpoint. Report both directions when present. Confirm the suspected cause against the parsed predicates and a paired control before naming it. Separate execution errors and answer-only discrepancies from filter failures.

   For example, suppose the original rows are `(region, amount) = ('East', 100), ('West', 80)`. The reference uses `region = 'East' AND amount >= 100`. A candidate using only `region = 'East'` selects the same original row. Recombine the observed values into `('East', 80)` to expose the missing amount condition. Use `('West', 100)` to test the region condition independently.

7. **State the evidence level.** Report any reproducible mismatch as a counterexample. Otherwise distinguish agreement on the snapshot, agreement on the executed cases, and certified filter membership agreement over the specified finite product.

   For a nonempty product of accepted intervals, matching positive endpoints forces each candidate interval to contain the reference interval. Matching isolated negatives blocks expansion past either end. Apply this argument only after verifying both filter classes and every required witness. For an empty qualifying product, require exhaustive membership checks. If constraints leave gaps, restrict conclusions to proven coverage or enumerate the feasible domain explicitly. No finite-domain result establishes equivalence on unseen values or across arbitrary SQL queries.

## Inputs / Outputs

**Inputs**

- Natural-language question when available, trusted reference SQL, generated SQL or model variants, and bound parameters.
- Authorized data snapshot, schema and constraints, database dialect and settings, and a way to identify tested rows.
- Optional limits on runtime and case count. Reserve time within the 15-minute workflow for reporting incomplete coverage.

**Outputs**

- A reusable fixture plan with snapshot identifier, ordered domains, reference bounds, case IDs, typed values, expected membership, and the obligation each case covers.
- A comparison report per candidate with baseline and synthetic results, extra and missing rows, final answer differences, suspected predicates, and minimal reproducible counterexamples.
- A coverage summary listing original, added, skipped, and untested cases, reasons for gaps, and the strongest justified conclusion. If execution is unavailable, label the plan unexecuted and leave actual results unknown.

## References

- [Right Rows, Wrong Rule? Testing Text-to-SQL Filters by Recombining Observed Values](http://arxiv.org/abs/2612.41206v1) (arXiv:2612.41206v1, 2026).
