---
name: design-doc-audit
description: 'Audit whether the `.design/` docs are up to date. Use when the user asks to audit `.design` or `.design/reference`, verify priorities or blockers against package state, find stale backlog items, clean stale docs, or check whether planning notes still match the live package.'
argument-hint: '[optional: report-only, apply-cleanup, or a specific doc or section to audit]'
user-invocable: true
---

# Design Doc Audit

Check maintainer guidance against the current package. Default to a report unless the user asks for edits. For cleanup, fix verified drift and separate proposed priority or scientific changes for review.

1. Start with [.design/README.md](../../../.design/README.md) and [maintenance](../../../.design/MAINTENANCE.md). Read the target, its immediate readers and the code or tests that settle the question.
2. For a whole-project audit, compare [principles](../../../.design/principles.md), [architecture](../../../.design/architecture.md), [current focus and roadmap](../../../.design/roadmap.md#current-focus) and [open questions](../../../.design/ideas.md). Follow [technical references](../../../.design/README.md#technical-references) as needed.
3. Apply the [checklist](references/audit-checklist.md). Give findings in order of consequence with the source, evidence and smallest correction. Name unresolved questions.
4. When editing, remove superseded material after retaining each useful constraint once. Git holds previous versions. Check links, explicit paths and any instructions that direct readers to changed pages.

Avoid changing the active target, reordering research or discarding an open question without a clear user decision.
