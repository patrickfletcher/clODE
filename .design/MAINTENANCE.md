# Maintaining project knowledge

Keep what helps someone make a decision, change the software safely or interpret a result. Give each answer one home and link to it. Keep the [entry point](README.md) short.

## What to update

| Change | Where it belongs |
| --- | --- |
| Scientific meaning or supported behavior | The implementation, a test that would catch the error and the relevant user guide. Keep any lasting implementation constraint in the matching [technical reference](README.md#technical-references). |
| Package capability, ownership or compatibility | [Architecture](architecture.md) |
| Project boundary or decision criterion | [Principles](principles.md) |
| Chosen direction, dependencies or a proposed comparison | [Roadmap](roadmap.md) |
| Immediate task | Replace [Current focus](roadmap.md#current-focus) with one question, a way to check it and a stopping condition. |
| Uncommitted possibility | [Ideas](ideas.md). Merge duplicates. When selected, move the plan to the roadmap. Remove resolved questions once the answer is recorded where it matters. |
| Path or working practice | Update its readers, including the [instructions](../.github/instructions/) and [skills](../.github/skills/). Check literal paths as well as links. |

Keep a lesson where it constrains future work. For example, link the [readback rule](reference/opencl.md#output-validity-and-readback) to the test that exposes the risk of widening unwritten trajectory slots. The debugging timeline belongs in Git.

## Writing for users

| Reader | Starting point | What belongs there |
| --- | --- | --- |
| Evaluating the package | [README](../README.md) on GitHub and PyPI | Purpose, requirements, install command, one runnable result, absolute links and license |
| Running an experiment | [User guides](../docs/index.md) | Supported choices, input assumptions, measurement rules, limitations and checks |
| Upgrading | [Changelog](../CHANGELOG.md) | User-visible changes, compatibility and migration examples |
| Contributing | [Contributing](../CONTRIBUTING.md) | Setup, tests, releases and routes into the design notes |
| Evaluating scientific claims | [Paper](../paper/paper.md) | Need, comparisons, validation and citations. Check the [evidence for a paper](reference/validation.md#evidence-for-a-paper). |

Describe what ships in user-facing material. Check claims against the intended installation and run the README example outside the source tree. Update only pages affected by the change.

### Documentation site

Keep [navigation](../mkdocs.yml) organized by task. Preserve working page URLs and useful anchors.

- [Installation](../docs/install.md) covers Python, the OpenCL runtime, advisories and a verification command. [Getting started](../docs/getting_started.md) should run with the installed package and no repository fixtures.
- [Feature extraction](../docs/feature_extraction.md) helps choose and configure an observer. [Observer rules](../docs/observers.md) define events, intervals, denominators and missing values. [Continuation](../docs/continuation.md) explains repeated calls and diagnostics across simulators.
- Keep the [example list](../docs/examples.md) short. Show the question, expected check and limits for each script. Use the [API reference](../docs/api_reference.md) for exact names and signatures.

Run `python -m mkdocs build --strict` using the [docs environment](../CONTRIBUTING.md#development-setup) and a supported OpenCL runtime. The [site action](../.github/actions/build-docs/action.yml) exercises the [custom formatter](../docs/pycon.py). A `py run source` fence executes Python and displays code and output. A `python` fence only displays code. Run changed plain examples separately.

Keep large timing studies and device-specific experiments in scripts. Check equations, plots, code and navigation at narrow and wide widths. Can a reader recognize both a successful result and an incomplete one? Leave generated files out of the source tree.

## Review a change

- Verify claims against code and tests. Flag changes to defaults, result meaning or priorities for review. Label proposals and preserve uncertainties.
- Add a page only for a distinct recurring question. Link it from the entry point. Follow affected links in a fresh checkout.
- Remove superseded instructions and completed checklists in the same change. Keep scratch files out of version control.

## Recovering history

Git holds the record of completed work. Use `git log --follow -- path/to/note.md` for revisions, `git log -S "phrase" -- .design` for a decision and `git show REV:path/to/note.md` to read a past version. For a deleted path, use the parent of the deletion commit. Check any recovered claim against the current implementation before reusing it.
