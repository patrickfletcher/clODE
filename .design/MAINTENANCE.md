# Maintaining project knowledge

Keep what helps someone make a decision, change the software safely or interpret a result. Give each answer one home and link to it. The [page list](README.md#pages) says what each page holds and when an entry leaves.

## What to update

| When | Do this |
| --- | --- |
| Behavior changes | Update the implementation, a test that would catch the error and the user guide. If later changes must keep something, add that rule to the matching [lasting page](README.md#technical-references). |
| Work is finished | Delete its entries from the [working pages](README.md#unfinished-work) in the same PR. Update the jobs that waited for it. Git keeps the history. |
| You reproduce a bug | Add a [known issue](known-issues.md) and put it in a [batch](roadmap.md#fix-together). A small fix can go straight to a patch. |
| You suspect a bug or have an idea | Add it to the [inbox](ideas.md#inbox). |
| Someone could choose today | Open a [decision](decisions.md#open) and link the waiting job to it. If it needs an experiment first, keep it in the [plan](plans/). |
| A path or working practice changes | Update its readers, including [agent guidance](#agent-guidance). Check literal paths as well as links. |

Move an entry instead of copying it. If it fits on two pages, choose the one that would change if the fact changed.

## Lasting and working pages

- A lasting page never links to a working page. Finished work can then be deleted without editing it.
- Write a lasting page as rules: "an edit must keep the noise path", not "an edit loses the noise path today".
- State a measurement with the version and device, not the date or the review that found it.
- Add a page only for a distinct recurring question, and link it from the [page list](README.md#pages).

`python tools/check_design.py` checks the first rule, every Markdown link and the match between known issues and tests. CI runs it too.

## Known issues and their tests

A bug that a test can show should have one before it is fixed. Mark the test as an expected failure and cite the issue:

```python
@pytest.mark.xfail(
    strict=True,
    raises=AssertionError,
    reason="known-issues.md#local_max-follows-the-wrong-variable-with-legacy-settings",
)
def test_local_max_counts_its_own_variable(): ...
```

Then replace the evidence in the known issue with `- **Test.** test_name`. Keep the workaround. From there each step leads to the next:

1. You fix the bug. The test now passes, and `strict=True` turns that into a failure.
2. You remove the marker. The test stays as a regression test, and the checker reports that the issue has no failing test.
3. You delete the issue. The checker lists every link that still points to it.

`raises=AssertionError` keeps a broken setup from counting as the bug. Put the test in a [bundle](../test/README.md) that CI runs. Leave out limits with no fix planned, crashes, and bugs that appear on only some devices, because a strict test would fail wherever the bug is absent.

## Keep the roadmap current

- **Starting.** Check [what touches what](roadmap.md#what-touches-what) for overlap with work in progress. Link the issue or PR from the row.
- **Exploring.** Write the question before starting. Finish with a short answer in the plan, then mark the next job Ready, Decide or dropped.
- **Deciding.** Replace the decision with a row in [settled](decisions.md#settled) and change the waiting work to Ready. To park it instead, say what would bring it back.
- **Before a release.** Check that every **Now** row is still wanted and every **Ready** row really is.

Keep only one or two jobs in **Now** for each stream unless they are small.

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
- When you shorten or replace a page, check that every idea on it still has a home. A link to a page doesn't prove the idea is there.
- Remove superseded instructions and completed checklists in the same change. Keep scratch files out of version control.

## Recovering history

Git holds the record of completed work. Use `git log --follow -- path/to/note.md` for revisions, `git log -S "phrase" -- .design` for a decision and `git show REV:path/to/note.md` to read a past version. For a deleted path, use the parent of the deletion commit. Check any recovered claim against the current implementation before reusing it.
