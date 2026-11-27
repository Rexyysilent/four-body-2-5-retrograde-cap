"""Recompute the Arb enclosures embedded in the standalone Wolfram replay."""
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import argparse
import re
import runpy

ROOT = Path(__file__).resolve().parents[1]


def dyadic(endpoint):
    mantissa, exponent = endpoint.man_exp()
    return int(mantissa) * Fraction(2)**int(exponent)


def midpoint_radius(ball, scale):
    low, high = dyadic(ball.lower())*scale, dyadic(ball.upper())*scale
    lower = low.numerator // low.denominator
    upper = -((-high.numerator) // high.denominator)
    mid = (lower + upper) // 2
    return mid, max(mid-lower, upper-mid)


def matrix_pair(matrix, scale):
    rows = [[midpoint_radius(matrix[i,j], scale) for j in range(matrix.ncols())]
            for i in range(matrix.nrows())]
    return [[[v[k] for v in row] for row in rows] for k in (0,1)]


def wolfram(value):
    if isinstance(value, list):
        return "{" + ",".join(wolfram(x) for x in value) + "}"
    return str(value)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="write regenerated .wl file here")
    args = parser.parse_args()
    certificate = ROOT / "certify.py"
    data = runpy.run_path(str(certificate), run_name="__main__")
    M, identity, end = data["M"], data["ID"], data["END"]
    b = data["b"]
    reflection = M([[(-1 if i in end else 1)*identity[i,j] for j in range(12)] for i in range(12)])
    matrix = reflection*b.inv()*reflection*b
    import json
    orbit = json.loads((ROOT/"data/orbit.json").read_text(), parse_float=Decimal)
    brackets = [[int(x*10**5) for x in pair] for pair in orbit["certificate"]["one_third_stability_index_intervals"]]
    mid, rad = midpoint_radius(data["clearance"],10**12)
    assignments = {
        "a": wolfram(matrix_pair(matrix,10**24))+"/10^24",
        "jac": wolfram(matrix_pair(data["jac"],10**24))+"/10^24",
        "f": wolfram(matrix_pair(data["f"],10**48))+"/10^48",
        "c": wolfram(matrix_pair(data["inverse"],10**24)[0])+"/10^24",
        "brackets": wolfram(brackets)+"/10^5",
        "clearance": str(mid-rad)+"/10^12",
    }
    template = (ROOT/"verification/cap-arithmetic-replay.wl").read_text()
    digest = sha256(certificate.read_text().encode()).hexdigest()
    template = re.sub(r"(?<=Normalized checker SHA256: )[0-9a-f]{64}",digest,template)
    for key,value in assignments.items():
        template,n = re.subn(rf"^{key}=.*?;$",f"{key}={value};",template,flags=re.MULTILINE)
        if n != 1:
            raise ValueError(f"Expected one assignment for {key}")
    args.output.write_bytes(template.encode("ascii"))


if __name__ == "__main__":
    main()
