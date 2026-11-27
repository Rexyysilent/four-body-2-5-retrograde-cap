# A certified 2:5 retrograde double binary

[**Open the interactive WebGL verifier**](https://rexyysilent.github.io/four-body-2-5-retrograde-cap/) · [Download the standalone viewer](https://github.com/Rexyysilent/four-body-2-5-retrograde-cap/releases/download/v1.0.0/four-body-verifier.html) · [Proof and reproduction guide](VERIFICATION.md)

Four planar Newtonian point masses form two binaries. During one circuit of their common center of mass, the A–B separation vector turns twice clockwise and the C–D separation vector turns five times clockwise. The vector joining the binary centers turns once counterclockwise. All four labelled bodies return to their initial positions and velocities.

[![One inertial period of the four-body orbit with the four bodies and their trajectories labelled](verification/orbit-preview.png)](https://rexyysilent.github.io/four-body-2-5-retrograde-cap/)

| Quantity | Result |
|---|---|
| Masses A, B, C, D | 1, 0.2, 1.3, 0.1 with G = 1 |
| Primitive labelled period | Exactly 2π in the inertial center-of-mass frame |
| Signed winding numbers (A–B, C–D, binary centers) | (−2, −5, +1) |
| Certified clearance | Every pair stays more than 0.3589 units apart at every time |
| Closest numerical approach | C–D, approximately 0.372863300644 |
| Linear stability | Four distinct elliptic Floquet pairs on the eight-dimensional reduced planar return map |

## Run the proof

Use Python 3.11 in a fresh virtual environment. From the repository root run the following commands with that environment's Python.

```sh
python -m pip install --only-binary=:all: -r requirements.txt
python -I -B certify.py
```

A successful run ends with:

```text
PASS: existence, collision clearance, and reduced planar linear stability.
```

This recomputes the interval enclosures and their variational equations at 192-bit precision. Every assertion must pass. The six-coordinate box of radius 10⁻²⁴ encloses the initial condition of an exact symmetric orbit. The machine-readable data include that box and the rounded Cartesian state used by the viewer. [Orbit data](data/orbit.json) · [Reference run](verification/arb-run.txt)

## Explore and reproduce

- Open the live viewer above or open `docs/index.html` directly in a browser. It works offline, integrates the Newtonian forces, and reports closure, energy drift, closest sampled approach, and the reduced Floquet spectrum. Switch frames or change the step count to compare results.
- For an independent full-period DOP853 integration and a Wolfram Language exact-rational replay of the final interval tests, follow the [verification guide](VERIFICATION.md).
- The reproducible source for the standalone HTML lives in [web](web). Run `python scripts/build_viewer.py --check` to compare the page with its source, data, and embedded Python checker.
- GitHub Actions reruns the proof, the numerical cross-check, the browser worker, and the artifact checksums. [Verification runs](https://github.com/Rexyysilent/four-body-2-5-retrograde-cap/actions/workflows/verify.yml)

## Scientific context and credit

Chen, Ouyang and Xia published double-retrograde examples with four distinct masses in 2012. A finite comparison of published examples and two public galleries found no exact match for this pairing of mass ratios and winding numbers. Priority for the particular example and its winding class remains open. [Chen, Ouyang and Xia, Fig. 5](https://doi.org/10.4310/MRL.2012.v19.n2.a19) · [Prior-art comparison](data/prior-art-check.json)

Published by Rexyysilent. OpenAI Codex assisted with orbit construction, checker implementation, numerical experiments and documentation. A Wolfram Language kernel checked the final arithmetic on the Arb enclosures. Independent reproduction reports can include the commit, platform, Python and python-flint versions, and the verification output. The companion M13 project treats a separate three-body orbit. [M13 repository](https://github.com/Rexyysilent/three-body-moth13-cap)

Use the versioned release or commit when citing this work. Code is licensed under Apache-2.0. Research data and prose are licensed under CC BY 4.0. [Citation metadata](CITATION.cff) · [License map](LICENSES.md)
