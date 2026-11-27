# Reproducing the four-body orbit

## Model and initial state

In dimensionless units with G = 1, each body obeys the planar point-mass equation

```text
r_i'' = Σ_{j ≠ i} m_j (r_j − r_i) / |r_j − r_i|³.
```

At the initial collinear configuration all y positions and x velocities vanish. The following inertial values are rounded for display. The JSON file gives the decimal shooting center and the individual Cartesian states. [Initial data](data/orbit.json)

| Body | Mass | x | y velocity |
|---|---:|---:|---:|
| A | 1.0 | −0.848969415995924 | −0.495598420475584 |
| B | 0.2 | −0.241801069176655 | −2.034159415325826 |
| C | 1.3 | 0.613690354539556 | 0.782102712470918 |
| D | 0.1 | 0.995321689298317 | −1.143032226714444 |

## What the interval checker establishes

1. **A symmetric shooting root.** Remove translations using the relative vectors B−A, D−C and C−A. Their three initial x positions and three initial y velocities give six free coordinates. Let F advance the state by π/3 and rotate it back by π/3. The six conditions set its terminal y positions and x velocities to zero. Order-32 Taylor integration on 128 substeps encloses the state and derivative using Arb real balls. On the supplied box, a preconditioned fixed-point map has contraction norm below 5.18 × 10⁻¹⁷ and preconditioned residual below 1.59 × 10⁻²⁶. It maps the box strictly into itself, giving a unique root there.
2. **Inertial closure and clearance.** Reflection across the x-axis combined with time reversal gives an involution S with SFS = F⁻¹. Both ends of the shooting arc are fixed by S. Thus F² fixes the initial point, so physical evolution over 2π/3 rotates the state by 2π/3. Three repetitions return every labelled position and velocity. Pair-distance lower bounds over each entire substep extend to the full orbit by symmetry.
3. **Winding and primitivity.** The checker integrates interval bounds on each inner separation's angular velocity. Integer isolation gives inertial winding counts −2 and −5 over six arcs. The vector from the A–B barycenter to the C–D barycenter stays in the right half-plane and turns strictly counterclockwise on the first arc. Its endpoint advance is π/3. The six reflected arcs give one strictly increasing full turn, establishing the primitive labelled period.
4. **Planar linear stability.** Write B = DF at the root. The derivative of the one-third relative return is S B⁻¹ S B. Time and rotation generate two independent commuting Hamiltonian directions. Their isotropic span and its dual quotient account for four neutral factors on the 12-dimensional translation-reduced space. The remaining symplectic return acts in eight dimensions at fixed energy and angular momentum. For each reciprocal pair set s = λ + 1/λ. Traces of the first four powers give a real quartic. Opposite endpoint signs isolate four distinct roots strictly inside (−2, 2). The full-period indices s³ − 3s also occupy four disjoint subintervals of (−2, 2). The reduced planar return therefore has bounded iterates. The theorem concerns linear perturbations within the orbital plane.

| One-third-period index intervals used for the sign tests |
|---|
| (−1.26697, −1.26694) |
| (−1.15832, −1.15829) |
| (−0.91622, −0.91619) |
| (1.97862, 1.97865) |

## Verification commands

Start from the repository root with Python 3.11. Create a virtual environment with `python -m venv .venv`. Activate it with `source .venv/bin/activate` in a POSIX shell or `.\.venv\Scripts\Activate.ps1` in PowerShell.

**Arb proof.** Run with assertions enabled. A successful run exits zero after the four sign checks and the final PASS line.

```sh
python -m pip install --only-binary=:all: -r requirements.txt
python -I -B certify.py
```

**Wolfram arithmetic replay.** The self-contained file uses exact rational interval bounds exported from the Arb run. It checks the preconditioner, contraction, strict inclusion, clearance threshold, four quartic sign changes, separation of the bracket intervals, and full-period ellipticity and separation. In a Wolfram Language kernel launched from the repository root, evaluate:

```wolfram
result = Get["verification/cap-arithmetic-replay.wl"];
result["allPassed"]
```

The expected result is `True`, with eight true entries in `result["checks"]`. To generate fresh Wolfram inputs from a new validated integration, run the following command, then evaluate `Get["replay-local.wl"]` in the kernel. Platform rounding may change the last digits of an enclosure.

```sh
python -I -B verification/export_replay.py replay-local.wl
```

**DOP853 numerical cross-check.** This optional check integrates all four bodies and the full 16 × 16 variational system over one inertial period. It projects away the neutral directions and refines distance minima using zeros of the pairwise radial velocity. The check compares closure, closest approach, and multiplier values against the released data. The original highest-accuracy reference run had maximum position and velocity errors of about 2.6 × 10⁻¹⁴ and 1.3 × 10⁻¹³. Floating-point results can vary across systems.

```sh
python -m pip install --only-binary=:all: -r verification/requirements-numerical.txt
python -I -B verification/numerical.py
```

**WebGL and offline bundle.** The page integrates the orbit at selectable fourth-order Runge–Kutta resolutions in a Web Worker. The interval certificate tab describes the proof and lets readers download its Python source. With Node.js 18 or newer, the same worker can also run from the terminal.

```sh
python scripts/build_viewer.py --check
node scripts/check_viewer.cjs
```

After editing the sources, run `python scripts/build_viewer.py` to regenerate `docs/index.html`. The release download `four-body-verifier.html` is a copy of that file.

## Artifact integrity

The repository `SHA256SUMS` covers the frozen scientific data, proof code, Wolfram replay, viewer, reference run, and verification scripts. Git tracks these files with LF endings. Run `sha256sum -c SHA256SUMS` on Linux or use `Get-FileHash -Algorithm SHA256` on individual files in PowerShell. Release downloads have a separate manifest named `SHA256SUMS.txt` using their download filenames.
