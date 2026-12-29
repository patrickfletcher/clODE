# Maintaining project knowledge

Keep what helps someone make a decision, change the software safely or interpret a result. Give each answer one home and link to it. Keep the [entry point](README.md) short.

## What to update

| Change | Where it belongs |
| --- | --- |
| Scientific meaning or supported behavior | The implementation, a test that would catch the error and the relevant user guide. Keep any lasting implementation constraint in the matching [technical reference](README.md#technical-references). |
| Package capability, ownership or compatibility | [Architecture](architecture.md) |
| Project boundary or decision criterion | [Principles](principles.md) |
| Research priorities | [Current focus](roadmap.md#current-focus). Change it when the research needs or priorities change. |
| Work we intend to pursue | In the relevant [work stream](roadmap.md#development-direction), identify a useful first change, what it depends on and how to judge it. Keep open API decisions visible. Small fixes can go straight to a patch and a check. |
| Uncommitted possibility | [Ideas](ideas.md). Merge duplicates. Move selected work to the roadmap and leave only unresolved alternatives here. |
| Path or working practice | Update its readers, including [agent guidance](#agent-guidance). Check literal paths as well as links. |

When work lands, remove the completed item, record supported behavior where readers need it and update any remaining dependencies. For example, keep the [readback rule](reference/opencl.md#output-validity-and-readback) with the test that exposes the risk of widening unwritten trajectory slots. The debugging timeline belongs in Git.

## Agent guidance

Keep shared instructions in [AGENTS.md](../AGENTS.md). [Copilot](../.github/copilot-instructions.md) points there. Put file-specific checks in [instructions](../.github/instructions/) with an `applyTo` pattern and recurring procedures in [skills](../.github/skills/). Link to the relevant technical rule instead of copying it.

When changing a rule, check a path it should match and one it should skip. A kernel edit needs the numerical safeguards even if the task began in Python. A docstring typo should stay local.

## Writing for users

| Reader | Starting point | What belongs there |
| --- | --- | --- |
| Evaluating the package | [README](../README.md) on GitHub and PyPI | Purpose, requirements, install command, one runnable result, absolute links and license |
| Running an experiment | [User guides](../docs/index.md) | Supported choices, input assumptions, measurement rules, limitations and checks |
| Upgrading | [Changelog](../CHANGELOG.md) | User-visible changes, compatibility and migration examples |
| Contributing | [Contributing](../CONTRIBUTING.md) | Setup, tests, releases and routes into the design notes |
| Evaluating scientific claims | [Paper](../paper/paper.md) | Need, comparisons, validation and citations. Check the [evidence for a paper](reference/validation.md#evidence-for-a-paper). |

Describe supported behavior and omit development history. Check release claims against the intended installation and run the README example outside the source tree. Update only affected pages.

### Documentation site

Use the [home page](../docs/index.md) to orient readers. Organize [navigation](../mkdocs.yml) by task and preserve working URLs and anchors. Keep contributor notes, internal plans and generated files out of the navigation.

- [Installation](../docs/install.md) covers Python, the OpenCL runtime, advisories and a verification command. [Getting started](../docs/getting_started.md) should run with the installed package and no repository fixtures.
- [Feature extraction](../docs/feature_extraction.md) helps choose and configure an observer. [Observer rules](../docs/observers.md) define events, intervals, denominators and missing values. [Continue a solve](../docs/continuation.md) explains repeated calls and diagnostics across simulators.
- Keep the [example list](../docs/examples.md) short. Show the question, expected check and limits for each script. Use the [API reference](../docs/api_reference.md) for exact names and signatures.

Run `python -m mkdocs build --strict` using the [docs environment](../CONTRIBUTING.md#development-setup) and a supported OpenCL runtime. The [site action](../.github/actions/build-docs/action.yml) exercises the [custom formatter](../docs/pycon.py). A `py run source` fence executes Python and displays code and output. A `python` fence only displays code. Run changed plain examples separately.

Keep large timing studies and device-specific experiments in scripts. Check equations, plots, code and navigation at narrow and wide widths. Can a reader recognize both a successful result and an incomplete one? Leave generated files out of the source tree.

## Review a change

- Verify claims against code and tests. Flag changes to defaults, result meaning or priorities for review. Label proposals and preserve uncertainties.
- Add a page only for a distinct recurring question. Link it from the entry point. Follow affected links in a fresh checkout.
- Remove superseded instructions and completed checklists in the same change. Keep scratch files out of version control.

## Recovering history

Git holds the record of completed work. Use `git log --follow -- path/to/note.md` for revisions, `git log -S "phrase" -- .design` for a decision and `git show REV:path/to/note.md` to read a past version. For a deleted path, use the parent of the deletion commit. Check any recovered claim against the current implementation before reusing it.
