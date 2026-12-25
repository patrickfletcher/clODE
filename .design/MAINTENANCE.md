# Maintaining project knowledge

Keep what helps someone make a decision, change the software safely or interpret a scientific result. Give each answer one home and link to it. The [entry page](README.md) should let readers stop as soon as they have what they need.

## What to update

| When this changes | Update |
| --- | --- |
| A supported behavior or scientific definition | Its code and discriminating tests, then the user guide. Keep the implementation constraint in a [reference](reference/README.md) if future work needs it. |
| Ownership, module location or supported capability | [Package map](package_state.md) and affected links |
| Project boundary or decision criterion | [Principles](reference/project_principles.md) |
| Why one effort precedes another | [Roadmap](development_roadmap.md) |
| The immediate deliverable | Replace the [next task](next_pr.md) with one bounded question and a stopping condition. |
| A proposal becomes actionable or is resolved | Merge it into [ideas](ideas.md) or remove the resolved item after preserving any lasting rule. |
| A path or working practice | Update its readers, including relevant [instructions](../.github/instructions/) and [skills](../.github/skills/). |

A short explanation of **why a decision matters** earns space when it changes future work. For example, widening unwritten trajectory slots can raise a floating-point exception. Keep the [readback rule and test](reference/pyopencl_leverage_audit.md#output-validity-and-readback). The debugging timeline belongs in Git.

## Review a change

- Check current claims against code and tests. Label proposals, preserve uncertainties and call out changes to defaults, result meaning or priorities for review.
- Prefer editing an existing page. Add a reference only for a distinct recurring question. Give it a clear opening, evidence and a link from the index.
- Remove stale instructions, finished checklists and superseded plans in the same change. Keep scratch files out of version control. Preserve user-visible release changes in the [changelog](../CHANGELOG.md).
- Follow affected links from a clean checkout. Can readers identify what ships, what is proposed and the evidence that would change the decision?

## Recovering history

Git holds the record of completed work. Use `git log --follow -- path/to/note.md` for revisions, `git log -S "phrase" -- .design` for a decision and `git show REV:path/to/note.md` to read a past version. For a deleted path, use the parent of the deletion commit. Check any recovered claim against the current implementation before reusing it.
