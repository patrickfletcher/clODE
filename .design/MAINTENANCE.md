# Maintaining project knowledge

Keep what helps someone make a decision, change the software safely or interpret a result. Give each answer one home and link to it. Keep the [entry point](README.md) short.

## What to update

| Change | Where it belongs |
| --- | --- |
| Scientific meaning or supported behavior | The implementation, a test that would catch the error and the relevant user guide. Keep any lasting implementation constraint in the matching [technical reference](README.md#technical-references). |
| Package capability, ownership or compatibility | [Architecture](architecture.md) |
| Project boundary or decision criterion | [Principles](principles.md) |
| Priorities, order or status of work | [Roadmap](roadmap.md) only. Plans and other pages link to it. |
| How a stream will be built and checked | Its [plan](plans/). Add one when the detail no longer fits in a roadmap row. |
| Public call, result shape or default | [API design](api.md#decisions). Move the row to **Settled** once agreed. |
| Bug or limit that isn't being fixed now | [Known issues](known-issues.md), one entry for each, under its [area](known-issues.md#index). Small fixes can go straight to a patch and a check. |
| Any idea | [Ideas](ideas.md). Merge duplicates. Keep every idea until the scope review, even when it is also on the roadmap. |
| What another application needs | [Applications](plans/applications.md). Keep the application's own plans in its repository. |
| Path or working practice | Update its readers, including [agent guidance](#agent-guidance). Check literal paths as well as links. |

### Where a defect's facts live

Split a defect by the document that would change if the fact changed, and link instead of repeating.

| Fact | Home |
| --- | --- |
| Symptom, evidence, workaround and a one-line fix with its check | [Known issues](known-issues.md). Keep the numbers here. |
| The rule a fix must keep, or a constraint that outlives the bug | The matching [technical reference](README.md#technical-references), without evidence numbers |
| How to fix or build it, the options and what each costs | The stream's [plan](plans/) |
| Status, priority and which jobs to do together | [Roadmap](roadmap.md) |
| A question only the maintainers can settle | [API design](api.md#open), as the question and the options |
| A report you couldn't reproduce | [Ideas inbox](ideas.md#inbox) |

State a measurement with the version and device, not the date or the review that found it. Git records when. The home of an entry says how sure we are: known issues are reproduced, and the inbox is not.

## Keep the roadmap current

- **Starting.** Check [what touches what](roadmap.md#what-touches-what) for overlap with work in progress. Link the issue or PR from the row.
- **Exploring.** Write the question before starting. Finish with a short answer in the plan, then mark the next job Ready, Decide or dropped.
- **Deciding.** Record the answer in [API design](api.md#decisions) and change the waiting rows to **Ready**.
- **Finishing.** Remove the row and any known issue it fixed. Update rows that waited for it and move the next job up. Record supported behavior where readers need it. For example, the [readback rule](reference/opencl.md#output-validity-and-readback) stays with the test that catches the error. The debugging timeline belongs in Git.
- **Before a release.** Check that every **Now** row is still wanted and every **Ready** row really is.

Keep only one or two jobs in **Now** for each stream unless they are small. Remove a plan when its work is done.

## Before removing an idea

Rewrites can drop ideas by accident. When you shorten or replace a page, check that each idea from the old version is still in [ideas](ideas.md), a plan or the roadmap. Cut ideas only in a scope review, and say so in the commit.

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

- Keep a neutral, professional tone. Refer to roles or projects instead of people. Present an untested idea as a question or an option, and support any comparison with evidence.
- Verify claims against code and tests. Flag changes to defaults, result meaning or priorities for review. Label proposals and preserve uncertainties.
- Add a page only for a distinct recurring question. Link it from the entry point. Follow affected links in a fresh checkout.
- Remove superseded instructions and completed checklists in the same change. Keep scratch files out of version control.

## Recovering history

Git holds the record of completed work. Use `git log --follow -- path/to/note.md` for revisions, `git log -S "phrase" -- .design` for a decision and `git show REV:path/to/note.md` to read a past version. For a deleted path, use the parent of the deletion commit. Check any recovered claim against the current implementation before reusing it.
