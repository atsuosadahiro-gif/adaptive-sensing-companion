# Adaptive sensing and the purchase threshold under minimax regret

Verification software 1.0.0 for [Atsuo Sadahiro, Hexagon 2612.04015v1](https://hexagonmath.org/2612.04015v1).

A predictor chooses whether to pay for measurements. The paper compares a fixed sensor list with adaptive sensor choices. For sign sensitivity 0 < b ≤ 0.001, the two menus have the same purchase threshold for every positive integer horizon. Equal thresholds do not imply equal purchase probabilities at all prices.

## Run the checks

Use a Linux shell with Python 3.12, GNU coreutils, cmp and sufficient temporary storage. From the extracted directory, run

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
sh verify_all.sh
```

The first three steps are optional if the pinned packages are already installed. The checks run offline. The runner enables Python assertions, verifies the original 48-file manifest, and works on temporary copies. A successful run ends with `PASS alt.csv`. It exits at the first failed computation or difference. The strict log comparison can detect platform-dependent floating-point formatting or rounding. Inspect any difference before drawing mathematical conclusions.

## What is checked

- To run just the seven checks referenced by the paper, use `sh checks/replay.sh` from this directory. This covers the left, central and bridge bounds, a discrete regression, a gap check and an example.
- The full runner also compares 14 supplementary outputs and regenerates the 49 × 11 diagnostic grid in alt.csv. The archived bridge table and the independent floating-point diagnostic serve different purposes. The diagnostic tests numerical plausibility.
- README.txt preserves the original file map and individual commands. Some of those commands write output in place. Prefer the full runner to preserve the reference files. Development labels DM30–DM39 refer to the history of this paper.
- SHA256SUMS covers the original verification files. RELEASE.sha256 covers the distributed tree except itself. Run `sha256sum -c RELEASE.sha256` from this directory to verify it.

## Scope and attribution

The analytic arguments are required to establish the theorems. Matching the reference computations does not constitute a formal proof or independent peer review. ChatGPT generated the mathematical arguments, English draft and verification code. The author reviewed the objective and main conditional conclusions and has not independently checked the detailed proofs or code.

© 2026 Atsuo Sadahiro. Distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The article is available separately. Python and its dependencies are not bundled.

## Checking the manuscript table

The original compare.py reads main.tex, which was distributed separately. The runner supplies table-row.tex as a temporary main.tex by default. This one-line extract from the submitted source contains the 11 column maxima used in the assertion. For a direct check against the entire original source, run `sh verify_all.sh /path/to/main.tex`. Running compare.py directly requires main.tex in the current directory. The source SHA-256 is b94ca6ef20ba7ee514a365213f76ec063f72b5e9b5c3213aded6e3966d48d677.
