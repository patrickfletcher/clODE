# Working in clODE

For a local fix, start with the affected code and tests. For anything larger, the [maintainer guide](.design/README.md#taking-on-a-task) says which section to read for each kind of task. Check behavior against the version in question.

- Follow the [file-specific instructions](.github/instructions/) whose `applyTo` patterns match the paths you change. Recheck if the task crosses into another area.
- Before editing `clode/kernels/` or changing numerical tolerances, read the [numerical safeguards](.design/reference/numerics.md).
- Use the repository's [development environment](CONTRIBUTING.md#development-setup) (`.venv/bin/python` or `.\.venv\Scripts\python.exe`). See [test selection](test/README.md) for commands and OpenCL requirements.
- Record a bug you can reproduce but won't fix now in [known issues](.design/known-issues.md). Leave [open decisions](.design/decisions.md#open) to the user and [parked ones](.design/decisions.md#parked) alone.
- Applications such as Gridtool live in their own repositories. Plan only [what they need from clODE](.design/plans/applications.md) here.
- An idea leaves [ideas](.design/ideas.md) only when it moves to another page or the user cuts it.
- When behavior, ownership or priorities change, [update the relevant guidance](.design/MAINTENANCE.md#what-to-update) in the same change. After editing Markdown, run `python tools/check_design.py`.

Use the project skills for [design audits](.github/skills/design-doc-audit/SKILL.md), [idea triage](.github/skills/design-ideas-inbox/SKILL.md) and [aligning public documentation](.github/skills/public-surface-sync/SKILL.md).
