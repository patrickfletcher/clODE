---
name: public-surface-sync
description: 'Align public-facing surfaces. Use when the user asks to refresh README.md, docs/, `paper/paper.md`, package-index copy, or public wording so the repository tells one current, evidence-backed story.'
argument-hint: '[optional: README, docs, paper, or a wording/topic area to focus on]'
user-invocable: true
---

# Public Surface Sync

Keep README, docs pages, the paper, and related public wording aligned without collapsing their distinct jobs.

## When To Use

- The user asks to align or refresh `README.md`, `docs/`, and `paper/paper.md`.
- The user wants public-facing wording audited against the current package state.
- The user wants the package narrative, docs-home copy, or paper framing updated together.
- A feature or workflow change means multiple public surfaces now need the same current-package story.

## Where to start

Use [writing for users](../../../.design/MAINTENANCE.md#writing-for-users) to identify the reader and the page that owns the answer. Consult only the guidance needed for the change.

- [Site organization and build checks](../../../.design/MAINTENANCE.md#documentation-site)
- [Research claims and paper evidence](../../../.design/reference/validation.md#evidence-for-a-paper)
- [Current capabilities and boundaries](../../../.design/architecture.md)

For work on the maintainer guides themselves, use `design-doc-audit`.

## Procedure

1. Identify the claim and the affected pages. Check it against the current package, a runnable example or a discriminating test.
2. Explain the claim in its primary home. Link from other pages where readers need the detail. Omit implementation history.
3. Limit edits to the affected surfaces. Update the [maintenance guidance](../../../.design/MAINTENANCE.md) if page responsibilities change.
4. Check links, rendering and any changed examples. Verify that the README works on the package index, the guides support the task and the paper's claims stay within the evidence.
