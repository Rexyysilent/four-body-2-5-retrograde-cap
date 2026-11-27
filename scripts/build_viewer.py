"""Bundle the verifier as one offline HTML file, or verify the checked-in copy."""
import argparse
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES = {
    "DATA": "data/orbit.json",
    "SOLVER": "web/solver.js",
    "CERT": "certify.py",
    "APP": "web/app.js",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="fail if docs/index.html differs")
    args = parser.parse_args()
    html = (ROOT / "web/verifier.template.html").read_text(encoding="utf-8")
    for key, name in SOURCES.items():
        marker = f"__{key}__"
        contents = (ROOT / name).read_text(encoding="utf-8")
        if html.count(marker) != 1 or "</script" in contents.lower():
            raise ValueError(f"Cannot embed {name}")
        html = html.replace(marker, contents)
    bundle = ROOT / "docs/index.html"
    if args.check:
        if bundle.read_text(encoding="utf-8") != html:
            raise SystemExit("Stale viewer. Run python scripts/build_viewer.py")
        print("Viewer, orbit data and embedded checker match the source files.")
    else:
        bundle.write_bytes(html.encode("utf-8"))


if __name__ == "__main__":
    main()
