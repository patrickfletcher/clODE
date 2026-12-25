# Writing for clODE users

Put each answer where the reader needs it. Link to the detailed explanation from other entry points. Describe supported behavior in the guides and keep proposals in the [roadmap](../development_roadmap.md).

| Reader | Starting point | What to keep there |
| --- | --- | --- |
| Someone evaluating the package | [README](../../README.md) on GitHub and PyPI | Purpose, requirements, install command, one runnable result, absolute links and license |
| A researcher running an experiment | [Documentation](../../docs/index.md) | Workflow choices, input assumptions, measurement rules, limitations and checks. See [site structure](docs_layout_plan.md). |
| Someone upgrading | [Changelog](../../CHANGELOG.md) | Changes in public behavior, compatibility and migration examples |
| A contributor | [Contributing](../../CONTRIBUTING.md) | Development setup, tests, docs, releases and routes into the design notes |
| A scientific reviewer | [Paper](../../paper/paper.md) | Research need, comparison, validation and citations. See [evidence for a paper](joss_audit.md). |

For a public change, follow its effects through the relevant pages only. Check claims against a named installation, tests or reproducible examples. Verify the README outside the source tree. Record the device and precision behind numerical or speed comparisons. Use Git to recover superseded wording.
