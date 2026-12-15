"""Exercise the README quick start with an installed clODE and an OpenCL device."""

import runpy
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

import clode


def main() -> None:
    readme = Path(__file__).resolve().parents[1] / "README.md"
    text = readme.read_text(encoding="utf-8")
    section = text.partition("## Quick Start\n")[2].partition("\n## ")[0]
    example, closing_fence, _ = section.partition("```python\n")[2].partition("```")
    if not example.strip() or not closing_fence:
        raise ValueError("Expected a fenced Python example under README.md: Quick Start")

    # The RHS converter uses inspect.getsource, so the example needs a real file.
    with TemporaryDirectory() as directory:
        script = Path(directory) / "quick_start.py"
        script.write_text(example, encoding="utf-8")
        result = runpy.run_path(str(script))

    means = result["summary"].get_var_mean("x")
    assert means.shape == (4,) and np.isfinite(means).all(), means
    np.testing.assert_array_equal(
        result["simulator"].get_status(), np.full(4, clode.SolverStatus.COMPLETED)
    )


if __name__ == "__main__":
    main()
