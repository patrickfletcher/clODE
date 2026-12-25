---
description: Use for all clODE work. Route to the smallest relevant repo-local design context first.
---

# Start Here

Start with the [maintainer guide](../../.design/README.md) and follow the links relevant to the task. Current code and tests establish behavior. Use the maintained design notes for intent and Git for history.

# Skills

- Use the `design-ideas-inbox` skill when routing `.design/ideas.md` `## Inbox` items.
- Use the `design-doc-audit` skill when checking `.design` for stale priorities, blockers, duplication, or drift.

# Repo Rules

- Follow [package ownership](../../.design/architecture.md#follow-a-problem-through-the-package) for new implementation work. Preserve the [compatibility modules](../../.design/architecture.md#compatibility).
- Before changing OpenCL kernels, read the [numerical safeguards](../../.design/reference/numerics.md).
- When behavior, ownership or priorities change, [update the relevant page](../../.design/MAINTENANCE.md#what-to-update) in the same PR.
- Public-facing docs should describe current behavior, supported workflows, and tradeoffs without development-history narration.

# Python environment

Use the repository's `.venv` for clODE work (`.venv/bin/python` on POSIX or `.venv\Scripts\python.exe` on Windows). See `CONTRIBUTING.md` for setup and the distinction between driver-independent smoke checks and OpenCL-backed tests and docs.
