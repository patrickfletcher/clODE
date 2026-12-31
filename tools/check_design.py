"""Check that the design notes stay consistent as work is finished.

- Every relative link and heading anchor in the repository's Markdown resolves.
- Lasting pages don't link to working pages, so finished work can be deleted.
- A known issue with a **Test.** line has an expected failure that cites it,
  and the reverse, so neither outlives the bug.
"""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DESIGN = ROOT / ".design"
LASTING = [DESIGN / "principles.md", DESIGN / "architecture.md", *(DESIGN / "reference").glob("*.md")]
PROCESS = [DESIGN / "README.md", DESIGN / "MAINTENANCE.md"]
KNOWN_ISSUES = DESIGN / "known-issues.md"

LINK = re.compile(r"\]\(<?([^)>\s]+)>?(?:\s+\"[^\"]*\")?\)")
HEADING = re.compile(r"^#{1,6}\s+(.*?)\s*$", re.M)


def read(path: Path) -> str:
    return re.sub(r"```.*?```", "", path.read_text(encoding="utf-8"), flags=re.S)


def slug(heading: str) -> str:
    text = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", heading)
    text = re.sub(r"\{.*?\}", "", text).strip().lower()
    return re.sub(r"[^\w\- ]", "", text).replace(" ", "-")


def anchors(path: Path) -> set[str]:
    text = read(path)
    found = set(re.findall(r"\{\s*#([\w-]+)", text)) | set(re.findall(r"(?:id|name)=\"([^\"]+)\"", text))
    seen: dict[str, int] = {}
    for heading in HEADING.findall(text):
        name = slug(heading)
        count = seen.get(name, 0)
        seen[name] = count + 1
        found.add(f"{name}-{count}" if count else name)
    return found


def main() -> int:
    listed = subprocess.run(
        ["git", "ls-files", "-co", "--exclude-standard", "*.md"],
        cwd=ROOT, capture_output=True, text=True, check=True,
    ).stdout.splitlines()
    pages = [ROOT / name for name in listed if (ROOT / name).exists()]
    problems: list[str] = []

    for page in pages:
        for target in LINK.findall(read(page)):
            if re.match(r"[a-z]+:", target):
                continue
            path, _, anchor = target.partition("#")
            dest = (page.parent / path).resolve() if path else page
            where = page.relative_to(ROOT).as_posix()
            if not dest.exists():
                problems.append(f"{where}: missing file {target}")
            elif anchor and dest.suffix == ".md" and anchor not in anchors(dest):
                problems.append(f"{where}: missing heading {target}")
            elif page in LASTING and DESIGN in dest.parents and dest not in LASTING + PROCESS:
                problems.append(f"{where}: lasting page links to working page {target}")

    sections = re.split(r"^### ", read(KNOWN_ISSUES), flags=re.M)[1:]
    tested = {slug(s.splitlines()[0]) for s in sections if re.search(r"^- \*\*Test\.\*\*", s, re.M)}
    cited = {
        name
        for test in (ROOT / "test").rglob("*.py")
        for name in re.findall(r"known-issues\.md#([\w-]+)", test.read_text(encoding="utf-8"))
    }
    problems += [f"known-issues.md#{n}: no test expects this to fail. Is it fixed?" for n in sorted(tested - cited)]
    problems += [f"known-issues.md#{n}: cited by a test, but has no entry with a Test line" for n in sorted(cited - tested)]

    print("\n".join(problems) or f"{len(pages)} pages are consistent.")
    return bool(problems)


if __name__ == "__main__":
    sys.exit(main())
