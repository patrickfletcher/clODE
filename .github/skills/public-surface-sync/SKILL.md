---
name: public-surface-sync
description: Check or align a clODE claim across the README, PyPI description, user guides, examples, changelog or paper.
argument-hint: '[claim or affected pages]'
user-invocable: true
---

# Align public documentation

1. Identify the claim, package version and affected readers. Check [current capabilities](../../../.design/architecture.md) against the intended installation and a runnable example or test.
2. Use [writing for users](../../../.design/MAINTENANCE.md#writing-for-users) to choose where to explain the claim. Link from other affected pages. Put migration details in the [changelog](../../../CHANGELOG.md). Update the maintenance guide if page responsibilities change.
3. Check links, rendering and changed examples. For the README, verify absolute links and [run the example](../../../tools/check_readme.py) outside the checkout. For the site, follow the [build checks](../../../.design/MAINTENANCE.md#documentation-site). For the paper, compare each claim with its [evidence](../../../.design/reference/validation.md#evidence-for-a-paper).
