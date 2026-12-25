# Evidence for a research software paper

Use this checklist when revising the [paper](../../paper/paper.md) or preparing a submission. Assess the evidence for each claim at the version being described.

- **Research need.** Show why a researcher would solve many independent initial value problems and measure events on the device. Cite actual scientific applications. Distinguish use of an earlier implementation from validation of the current package.
- **Comparison.** Identify the closest alternatives for the chosen workflow. Compare model input, ensemble construction, measurement rules and retained data. State which tasks require another tool, such as numerical continuation of solution branches.
- **Numerics.** Provide an independently checkable result, achieved accuracy, observation interval, precision, missing data and failure counts. State what an event or summary means and how it was checked.
- **Performance.** Follow the [measurement guide](../../docs/performance_notes.md). Include setup, transfer and storage where relevant. Report hardware, runtime, workload and variability. A script alone establishes no speed advantage.
- **Reproduction and credit.** Verify the tagged revision, installable artifact, documented runtime, examples, license, citation metadata, contributors and archival identifier at submission. Link the [release procedure](../../CONTRIBUTING.md#preparing-a-release). Keep evolving submission requirements with the journal.

An example can motivate a use without proving a general performance or portability claim. Keep the comparison as narrow as the evidence.
