# Working in clODE

For a local fix, start with the affected code and tests. For design questions, use the [maintainer guide](.design/README.md). Check behavior against the version in question. The [roadmap](.design/roadmap.md) says what is ready, what waits and what still needs a decision.

- Follow the [file-specific instructions](.github/instructions/) whose `applyTo` patterns match the paths you change. Recheck if the task crosses into another area.
- Before editing `clode/kernels/` or changing numerical tolerances, read the [numerical safeguards](.design/reference/numerics.md).
- Use the repository's [development environment](CONTRIBUTING.md#development-setup) (`.venv/bin/python` or `.\.venv\Scripts\python.exe`). See [test selection](test/README.md) for commands and OpenCL requirements.
- Record a bug you can reproduce but won't fix now in [known issues](.design/known-issues.md). Leave [open API decisions](.design/api.md#open) to the user.
- Applications such as Gridtool live in their own repositories. Plan only [what they need from clODE](.design/plans/applications.md) here.
- Keep every entry in [ideas](.design/ideas.md) unless the user cuts it.
- When behavior, ownership or priorities change, [update the relevant guidance](.design/MAINTENANCE.md#what-to-update) in the same change.

Use the project skills for [design audits](.github/skills/design-doc-audit/SKILL.md), [idea triage](.github/skills/design-ideas-inbox/SKILL.md) and [aligning public documentation](.github/skills/public-surface-sync/SKILL.md).
