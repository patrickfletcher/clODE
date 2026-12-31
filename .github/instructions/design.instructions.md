---
applyTo: ".design/**,AGENTS.md,.github/copilot-instructions.md,.github/instructions/**,.github/skills/**"
description: Maintain clODE design notes and agent guidance.
---

# Maintainer guidance

Use the [maintenance guide](../../.design/MAINTENANCE.md#what-to-update) to place each fact once and check affected readers. [Lasting pages](../../.design/README.md#technical-references) state rules and never link to [working pages](../../.design/README.md#unfinished-work). Track status only in the [roadmap](../../.design/roadmap.md). Keep [open, settled and parked decisions](../../.design/decisions.md) apart. An entry in [ideas](../../.design/ideas.md) leaves only when it moves or the user cuts it.

Run `python tools/check_design.py` after editing.

For a [design audit](../skills/design-doc-audit/SKILL.md) or [inbox triage](../skills/design-ideas-inbox/SKILL.md), follow the corresponding skill.
