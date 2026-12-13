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
name: 'genoffice-local-document-automation'
description: 'Use the GenOffice CLI to create or edit local DOCX, XLSX, and PPTX files, preserve originals, check formulas and rendered layouts, and test compatibility after reopening and saving.'
measurable_outcome: 'Execute skill workflow successfully with valid output within 15 minutes.'
allowed-tools:
  - read_file
  - run_shell_command
  - web_fetch
---

# GenOffice Local Document Automation

## Overview

Use the local `genoffice` CLI to produce editable Office files from source material or revise existing documents. Compare the saved result with the requested changes and the original to catch lost formatting, broken calculations, and compatibility issues before delivery.

## When to Use This Skill

- Turn notes, structured data, or a slide outline into a DOCX report, XLSX workbook, or PPTX presentation.
- Update selected paragraphs, cell ranges, or slides while preserving the rest of a template.
- Convert supported PDF, Markdown, or HTML content into a requested deliverable or generate a PDF preview.
- Investigate layout changes, formula errors, or lost content after an Office file passes through another editor.

## Core Capabilities

1. **Confirm local support.** Run `genoffice --version` and `genoffice help`. Check the installed command's help for accepted input formats, conversion directions, operation schemas, and output paths. If the CLI or required operation is unavailable, identify the missing capability. Keep document contents local unless the user authorizes an external service.

2. **Preserve the source.** Inspect an existing file with `genoffice info "source.docx" --json`, substituting the actual path. Record the structure and features that must survive. Resolve the destination path, check for collisions, and make a separate working copy before any in-place operation. Keep an untouched original even when the requested final path replaces the source.

3. **Create or edit precisely.** Use explicit output paths for new files. For revisions, read the target region from the working copy, confirm its contents, and apply the smallest supported edit. Refresh positions after insertions or deletions. Check the exit status and read back the affected region before retrying a failed operation.

   ```bash
   genoffice create --type docx --from "notes.md" --out "report.docx"
   genoffice create --type xlsx --from "table.json" --out "sales.xlsx"
   genoffice create --type pptx --spec "deck/pages" --outline "deck/outline.json" --out "briefing.pptx"
   ```

4. **Check DOCX structure and pagination.** Use `genoffice docs read "report.docx" --range 0-9 --json` with the relevant block range. Verify headings, list numbering, tables, links, and any tracked revisions. Render with `genoffice render "report.docx" --out "report-preview/"`. Inspect changed pages and adjacent page breaks for clipped tables, separated headings, and shifted headers or footers.

5. **Verify XLSX formulas and results.** Compare sheet names, cell types, number formats, and formula text before and after editing. Check range endpoints, absolute references, and cross-sheet links. Recalculate in a compatible local spreadsheet engine and independently compute representative totals from the inputs. Check dependent cells for new errors such as `#REF!`, `#DIV/0!`, and `#VALUE!`. If recalculation is unavailable, report cached results as unverified. Inspect the rendered ranges or print preview for truncated values and displaced charts.

6. **Inspect PPTX slides.** Run `genoffice slides audit "briefing.pptx" --json` and `genoffice slides render "briefing.pptx" --out "slide-preview/"`. Inspect each rendered slide for overlap, overflow, font substitution, and image cropping. Reopen the deck to verify slide order, speaker notes, and the editability of required charts and text.

7. **Test round-trip compatibility.** Open a duplicate of the candidate in the intended receiving editor, save it in the same format, close it, and reopen it. Compare the duplicate with the candidate using the relevant checks above. Investigate repair prompts, missing objects, changed calculations, or unexpected reflow. Correct the working file and repeat affected checks. If the intended editor is unavailable, name the editor actually tested and flag the remaining compatibility gap.

## Inputs / Outputs

- **Inputs** include local source paths or creation content, the requested changes, the destination format and path, and any features or expected results that must be preserved. Use the intended receiving editor and version when specified.
- **Outputs** include the editable deliverable or requested conversion and a concise account of changes, checks performed, and unresolved issues. Identify the preserved original for revisions. Keep test copies and previews separate from deliverables unless requested.

## References

- [GenOffice repository and CLI quickstart](https://github.com/genspark-ai/genoffice)
- [GenOffice CLI reference](https://github.com/genspark-ai/genoffice/blob/HEAD/packages/cli/README.md)
