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
name: 'astronomer-airflow-dbt-agent-workflows'
description: 'Inspect Airflow DAGs, trace dbt dependencies, review pipeline changes, validate task settings and diagnose failed runs with Astronomer’s af CLI or Airflow MCP server.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# Astronomer Airflow and dbt Agent Workflows

## Overview

Use Astronomer’s Airflow tools to compare the deployed DAG with the dbt resources it actually selects. Trace a failure or proposed change from a task to affected models and consumers, then recommend the smallest correction supported by the evidence.

## When to Use This Skill

- A DAG is missing, has an unexpected schedule or shows different dependencies after deployment.
- A dbt model, source, test or selector changed and the reviewer needs to know which Airflow tasks and consumers are affected.
- A pull request changes task defaults, branching, retries, pools or Cosmos rendering.
- A run failed and the operator needs the responsible task, mapped instance, attempt and supporting log evidence.

## Core Capabilities

1. **Inspect a DAG.** Identify the deployment, schedule, pause state, import errors and task edges.
2. **Trace dbt dependencies.** Connect task selectors to manifest IDs and follow upstream inputs and downstream consumers.
3. **Review a change.** Compare the base and candidate graphs and explain new execution paths, omissions and replay risks.
4. **Validate configuration.** Check effective task settings against the intended scheduling, failure and resource constraints.
5. **Diagnose a run.** Separate tasks that raised errors from tasks blocked by failed dependencies.

### Establish read-only access

The command and tool names below correspond to [astro-airflow-mcp 0.9.2](https://github.com/astronomer/agents/releases/tag/astro-airflow-mcp-0.9.2) at commit `51f51d6e789f0d74ba5c1a56e7ff9bc959434b9a`. The pin covers `af` and the MCP server. Record the project's Airflow, provider, Cosmos and dbt versions separately.

- Confirm the authorized deployment and base URL before any remote call. Set `AIRFLOW_API_URL` explicitly, use a read-only identity supplied by the environment and set `AF_READ_ONLY=true` in the CLI or server process. Keep TLS verification enabled. Never print credentials, variable values or unredacted logs.
- Use `af --version` to check the executable. To use the pinned CLI through uv, replace `af` below with `uvx --from 'astro-airflow-mcp==0.9.2' af`. Check the relevant subcommand's `--help` if versions differ.
- An authorized Model Context Protocol (MCP) client can launch `uvx --from 'astro-airflow-mcp==0.9.2' astro-airflow-mcp --transport stdio`. For a dedicated diagnostic server, set `ASTRO_MCP_ALLOWED_TOOLS` before startup to the comma-separated names needed below. The allowlist limits tools only. Keep Airflow permissions restrictive.
- Check the client's `tools/list` names and input schemas before using `tools/call`. If the server is unavailable, use the approved CLI or supplied artifacts. Respect access denials and flag missing evidence.

### Choose a diagnostic operation

Use one interface per observation. The MCP column lists tool names and the input fields to send. Bind the quoted shell variables to the corresponding identifiers from the request or a verified response.

| Question | CLI | MCP tool and fields |
| --- | --- | --- |
| Did the DAG import? | `af dags errors` | `list_import_errors()` |
| What code and tasks are deployed? | `af dags explore "$DAG"` | `explore_dag(dag_id)` |
| What settings does the task use? | `af tasks get "$DAG" "$TASK"` | `get_task(dag_id, task_id)` |
| Which run matches the incident? | `af runs list --dag-id "$DAG"` | `list_dag_runs(dag_id)` |
| Which instances failed? | `af runs diagnose "$DAG" "$RUN"` | `diagnose_dag_run(dag_id, dag_run_id)` |
| What happened on this attempt? | `af tasks logs "$DAG" "$RUN" "$TASK" --try "$TRY" --map-index "$INDEX"` | `get_task_logs(dag_id, dag_run_id, task_id, try_number, map_index)` |

For example, the MCP `tools/call` parameters for the second attempt of a mapped task could be `{"name":"get_task_logs","arguments":{"dag_id":"orders","dag_run_id":"manual__example","task_id":"load","try_number":2,"map_index":0}}`.

Inspect each response for embedded errors even when the process exits successfully. `explore_dag` fetches metadata, tasks and source independently. Request run history separately. Match the exact `dag_run_id` and data interval before reading logs.

### Review the DAG and dbt graph

1. Record the deployed revision and the proposed base and head revisions. Compare schedule, time zone, catchup, concurrency and the added or removed task IDs and edges. Flag renames that break downstream references or change how historic runs can be replayed.
2. Resolve DAG and task group defaults, then apply task overrides. Check retries, retry delay, execution timeout, trigger rule, pool slots, queue and connection IDs against the intended environment. At a branch join, test the expected outcome when one parent succeeds and another is skipped. Verify that retries cannot duplicate writes to the same partition.
3. Locate the dbt invocation or Cosmos `DbtDag` or `DbtTaskGroup`. Record the project, target, load mode, selectors, exclusions and test placement. For `dbt_ls_file` inspect the saved selection. Check generated task IDs and group prefixes against the rendered graph before associating a task with a model.
4. Use a revision-matched [dbt manifest](https://docs.getdbt.com/reference/artifacts/manifest-json). Resolve `ref()` and `source()` through the model's `depends_on.nodes` and look up IDs in `nodes` and `sources`. Walk `parent_map` for prerequisites and `child_map` for consumers, tracking visited IDs. Include tests and exposures where present. Mark resources outside the task's selection separately.
5. Compare both graphs using identical inputs. For each material difference, cite the file and line or artifact key, the affected task and model IDs, the likely consequence and a focused validation. A missing or stale manifest limits the conclusion to what the source establishes.

### Diagnose a failed run

- Read `summary.state_counts` and `summary.failed_tasks`. The latter includes `failed` and `upstream_failed`. Follow dependencies back to each independently failed task. The full-detail `task_instances` sample is capped at 100. Check `task_instances_truncated` and treat a missing summary or retrieval error as incomplete evidence.
- Use the failing instance's `try_number` and `map_index` to fetch logs. Attempts start at 1 and unmapped tasks use `-1`. For example, a failure on try 2 at index 0 requires `--try 2 --map-index 0`. Preserve zero as a valid index.
- Locate the first actionable exception and compare it with an earlier successful run for the same task. For dbt, match [run_results.json](https://docs.getdbt.com/reference/artifacts/run-results-json) to the invocation and join `results[].unique_id` to the manifest. Separate a failed model or test from skipped descendants. Report conflicting or missing evidence and the next read that could resolve it.

### Reproduce locally

**Tool checks.** From a clean checkout of `astronomer/agents` at the pinned revision, use uv and Python 3.10 or later in an isolated environment without Airflow credentials. The selected tests use local fixtures and require no live deployment.

```bash
(
  set -eu
  test "$(git rev-parse HEAD)" = "51f51d6e789f0d74ba5c1a56e7ff9bc959434b9a"
  cd astro-airflow-mcp
  export AF_TELEMETRY_DISABLED=1
  uv run --locked af tasks logs --help
  uv run --locked pytest -q tests/test_utils.py tests/test_tool_policy.py
)
```

Expect help to show `--try` and `--map-index` and pytest to pass the failure extraction and MCP allowlist tests. A revision mismatch stops the check before setup.

**Pipeline checks.** Use separate disposable copies of the base and candidate with the same locked dependencies, local fixtures and no production credentials or network access to production. DAG imports and project tests can execute arbitrary project code. Preserve incident artifacts before generating new ones.

- In an Astro project with the Astro CLI and local container runtime available, run `astro dev parse` and the project's isolated tests with `astro dev pytest`. Expect successful imports and passing assertions for the intended DAG ID, dependencies and effective settings. Report missing assertions as coverage gaps.
- From the dbt Core project root with packages installed, set `LOCAL_TARGET` to a configured sandbox target and `MODEL` to the model under review. Use [dbt parse](https://docs.getdbt.com/reference/commands/parse) and [dbt ls](https://docs.getdbt.com/reference/commands/list) with [graph operators](https://docs.getdbt.com/reference/node-selection/graph-operators). Run `dbt parse --no-partial-parse --target "$LOCAL_TARGET"` followed by `dbt ls --target "$LOCAL_TARGET" --select "+$MODEL+" --output json`. Expect a valid manifest and a nonempty selection containing the intended model. Compare ancestor and descendant IDs between revisions and repeat with the task's actual selection and exclusions.
- Record each command, revision, outcome and any skipped check. Parsing and selection leave warehouse execution and data correctness unverified.

### Separate production changes from diagnosis

Stop at a recommendation for inspection and review requests. Triggering, clearing, pausing, unpausing, deleting, deploying, backfilling and writing warehouse data require explicit authorization covering the exact environment, action and affected scope.

For an authorized change, verify the current state, affected runs or partitions, duplicate-write risk and recovery plan. Use a separate authorized execution context. The pinned `af runs trigger` can unpause a paused DAG by default. Use `--no-auto-unpause` to keep the pause state intact. Execute only the approved action once, verify the resulting state through read-only access and stop on unexpected scope or an ambiguous response. Reconcile state before considering a retry.

## Inputs / Outputs

**Inputs** include the requested operation, environment and DAG ID. For incidents, use the run ID or time window with time zone, task ID, map index, attempt and sanitized logs as available. For reviews, use the diff, project configuration, selectors, version pins and matching dbt artifacts.

**Output** is a concise review or incident report identifying the scope and revisions, observed task-to-model dependencies, affected consumers, findings ranked by impact, supporting evidence and remaining uncertainties. Include local check results, the recommended correction and how to verify it. State whether production changed and give any authorized action's observed outcome. Mark unperformed checks as unverified.

## References

- [Astronomer agents](https://github.com/astronomer/agents)
- [Pinned CLI commands](https://github.com/astronomer/agents/tree/51f51d6e789f0d74ba5c1a56e7ff9bc959434b9a/astro-airflow-mcp/src/astro_airflow_mcp/cli), [MCP tool definitions](https://github.com/astronomer/agents/tree/51f51d6e789f0d74ba5c1a56e7ff9bc959434b9a/astro-airflow-mcp/src/astro_airflow_mcp/tools) and [diagnostic summary logic](https://github.com/astronomer/agents/blob/51f51d6e789f0d74ba5c1a56e7ff9bc959434b9a/astro-airflow-mcp/src/astro_airflow_mcp/utils.py)
- [Pinned local tests](https://github.com/astronomer/agents/tree/51f51d6e789f0d74ba5c1a56e7ff9bc959434b9a/astro-airflow-mcp/tests), [DAG validation](https://github.com/astronomer/agents/blob/51f51d6e789f0d74ba5c1a56e7ff9bc959434b9a/skills/testing-dags/SKILL.md) and [Cosmos with dbt Core](https://github.com/astronomer/agents/blob/51f51d6e789f0d74ba5c1a56e7ff9bc959434b9a/skills/cosmos-dbt-core/SKILL.md)
