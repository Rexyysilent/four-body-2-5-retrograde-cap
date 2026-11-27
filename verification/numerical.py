"""Cross-check the labelled inertial orbit and its planar spectrum with DOP853."""
import json
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import null_space
from scipy.optimize import brentq

DATA = json.loads((Path(__file__).resolve().parents[1] / "data/orbit.json").read_text())
MASS = np.asarray(DATA["masses"])
PAIRS = list(combinations(range(4), 2))
ROWS = DATA["bodies"]
INITIAL = np.array([row[key] for keys in (("x", "y"), ("vx", "vy"))
                    for row in ROWS for key in keys])
PERIOD = 2 * np.pi


def rhs(t, z):
    position = z[:8].reshape(4, 2)
    tangent = z[16:].reshape(16, 16)
    acceleration = np.zeros((4, 2))
    derivative = np.zeros((8, 16))
    for i, j in PAIRS:
        delta = position[j] - position[i]
        squared = delta @ delta
        inverse_cube = squared**(-1.5)
        acceleration[i] += MASS[j] * inverse_cube * delta
        acceleration[j] -= MASS[i] * inverse_cube * delta
        block = (np.eye(2) - 3 * np.outer(delta, delta) / squared) * inverse_cube
        si, sj = slice(2*i, 2*i+2), slice(2*j, 2*j+2)
        variation = block @ (tangent[sj] - tangent[si])
        derivative[si] += MASS[j] * variation
        derivative[sj] -= MASS[i] * variation
    return np.r_[z[8:16], acceleration.ravel(), tangent[8:].ravel(), derivative.ravel()]


def transverse_modes(phi, flow):
    weights = np.tile(np.repeat(np.sqrt(MASS), 2), 2)
    symplectic = np.block([[np.zeros((8, 8)), np.eye(8)], [-np.eye(8), np.zeros((8, 8))]])
    weighted_state = (weights * INITIAL).reshape(8, 2)
    rotation = np.column_stack((-weighted_state[:, 1], weighted_state[:, 0])).ravel()
    flow = weights * flow
    normals = [flow, rotation, symplectic @ flow, symplectic @ rotation]
    for offset in [0, 1, 8, 9]:
        translation = np.zeros(16)
        translation[offset:offset+8:2] = np.sqrt(MASS)
        normals.append(translation)
    basis = null_space(np.array(normals))
    reduced = basis.T @ (weights[:, None] * phi / weights[None, :]) @ basis
    return sorted((v for v in np.linalg.eigvals(reduced) if v.imag > 0), key=np.angle)


def closest_pair(solution):
    times = np.linspace(0, PERIOD, 3001)
    samples = solution(times)[:16].reshape(2, 4, 2, -1)
    best = (np.inf, None)
    for i, j in PAIRS:
        def separation(t, slope=False):
            q, v = np.diff(solution(t)[:16].reshape(2, 4, 2)[:, [i, j]], axis=1)[:, 0]
            return q @ v if slope else np.linalg.norm(q)

        q, v = samples[:, j] - samples[:, i]
        slope = (q*v).sum(axis=0)
        minima = [0, PERIOD]
        for k in np.flatnonzero((slope[:-1] < 0) & (slope[1:] >= 0)):
            minima.append(brentq(lambda t: separation(t, True), times[k], times[k+1]))
        best = min(best, (min(separation(t) for t in minima), (i, j)))
    return best


if __name__ == "__main__":
    start = np.r_[INITIAL, np.eye(16).ravel()]
    result = solve_ivp(rhs, (0, PERIOD), start, method="DOP853", dense_output=True,
                       rtol=2.3e-14, atol=2.3e-14/30)
    if not result.success:
        raise RuntimeError(result.message)
    final = result.y[:, -1]
    errors = np.linalg.norm((final[:16] - INITIAL).reshape(2, 4, 2), axis=2).max(axis=1)
    modes = transverse_modes(final[16:].reshape(16, 16), rhs(0, start)[:16])
    target = [complex(*z) for z in DATA["dop853_runs"][-1]["nontrivial_multipliers_upper_half_plane"]]
    distance, pair = closest_pair(result.sol)
    print("Position and velocity return errors:", *errors)
    print("Closest pair and separation:", pair, distance)
    print("Full-period upper-half-plane multipliers:", modes)
    if (max(errors) > 1e-9 or pair != (2, 3) or abs(distance-0.372863300644) > 1e-8
            or len(modes) != 4 or max(abs(a-b) for a,b in zip(modes,target)) > 1e-7):
        raise SystemExit("DOP853 cross-check failed")
