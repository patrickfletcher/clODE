---
name: design-doc-audit
description: Audit clODE project context, guidance and priorities for drift, duplication or broken references.
argument-hint: '[report-only or apply-cleanup] [topic or page]'
user-invocable: true
---

# Audit the maintainer guide

Report findings unless the user requests cleanup. Preserve research priorities, scientific choices and open questions unless the user resolves them.

1. From the [maintainer guide](../../../.design/README.md), follow a real question to its answer. Check the target, its readers and the code or tests behind claims about behavior, ownership and limitations. Distinguish released behavior from changes in the checkout.
2. For a project review, compare [principles](../../../.design/principles.md), [architecture](../../../.design/architecture.md), [roadmap](../../../.design/roadmap.md#work-streams), [API decisions](../../../.design/api.md#decisions), [known issues](../../../.design/known-issues.md) and [open questions](../../../.design/ideas.md). Can a contributor find a concrete next change and a way to check it? Test whether **Ready** rows really are and whether **Waits** rows name the right job. Reproduce a known issue before calling it current or fixed. Preserve unresolved parts of partially completed work. Account for every idea that a rewrite would drop.
3. For cleanup, use the [maintenance guide](../../../.design/MAINTENANCE.md) to keep each constraint once. Check links, literal paths and affected [agent instructions](../../../.design/MAINTENANCE.md#agent-guidance) in a fresh checkout.

Lead with the most consequential findings. Give evidence, the smallest correction and any decisions still open.
