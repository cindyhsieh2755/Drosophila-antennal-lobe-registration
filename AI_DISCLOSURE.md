# AI assistance in AL-segment

OpenAI Codex provided substantial assistance in developing this software. The project records identify the tool, but do not reliably identify the underlying model and version for every development session.

## How the software was developed

The researcher defined the anatomical goals, supplied hand-drawn masks and corrections, inspected outputs in Fiji and identified errors that guided revisions. Examples include the posterior placement of V and the need to distinguish a missing boundary from a misplaced one.

Codex proposed computational approaches and helped turn those observations into scoring rules and constraints. It wrote and revised substantial portions of the Python registration and segmentation code, the Java Fiji editor, the command-line interface and export tools. It also helped debug the software, write and run tests, compare outputs and draft documentation, including this disclosure.

## What happens when you run it

The pipeline fits a bundled atlas to local fluorescence data and applies numerical image-processing rules. Segmentation and Fiji editing require no Codex account, API key or generative AI service. The [methods](docs/methods.md) describe the processing stages. The [source notices](THIRD_PARTY_NOTICES.md) identify the underlying data and their creators.

## What was checked

- The researcher visually examined selected segmentations and manually revised labels.
- With Codex assistance, the packaged pipeline was compared with archived automated results for IS01244. At each of three processing stages, the packaged label array matched the corresponding archived array voxel for voxel. Automated checks also covered atlas consistency, image grids, palette mapping and Fiji exports.
- The IS01244 manual correction informed development. Agreement with that example cannot estimate accuracy on an independent population.

These checks do not constitute independent human review of every generated line of code or validation of every glomerulus. Inspect the [input requirements](docs/inputs.md), review the overlays in Fiji and assess accuracy on representative annotations before using results for scientific conclusions. Human maintainers are responsible for release decisions.

[Return to README](README.md)
