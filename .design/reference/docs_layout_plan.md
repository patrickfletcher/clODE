# Maintaining the documentation site

[Navigation](../../mkdocs.yml) groups tasks. Preserve working page URLs and useful anchors when changing labels. Use [the home page](../../docs/index.md) to direct readers to their next action.

- [Installation](../../docs/install.md) covers Python, runtime requirements, advisories and a verification command. [Getting started](../../docs/getting_started.md) should work with an installed package, without repository test fixtures.
- [Feature extraction](../../docs/feature_extraction.md) helps choose and configure an observer. The [observer reference](../../docs/observers.md) defines events, intervals, denominators and missing values. [Continuation](../../docs/continuation.md) explains repeated calls and diagnostics across simulators.
- Keep the [example list](../../docs/examples.md) short. Show which question a script answers, the expected check and any limits. Use the [API page](../../docs/api_reference.md) for exact names and signatures.

## Check a documentation change

Run `python -m mkdocs build --strict` using the [docs environment](../../CONTRIBUTING.md) and a supported OpenCL runtime. The [site action](../../.github/actions/build-docs/action.yml) exercises the [custom formatter](../../docs/pycon.py). A `py run source` fence executes Python and displays copyable code and output. A `python` fence displays code only. Run changed plain examples separately.

Keep builds bounded. Leave large timing studies and device-specific experiments in scripts. Inspect rendered equations, plots, code and navigation at narrow and wide widths. Verify both a successful result and how a reader recognizes an incomplete one. Keep generated files out of the source tree.
