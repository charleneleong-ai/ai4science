"""Rewrite the AN2 rank-2 analog-insert share inside the 0.531 notebook's packed e160 cell.

The cell carries its code as a zlib + base64 blob (`_E160_CELL35_Z`, no checksum); AN2 inserts the analog candidate
at rank 2 for the first `round(share * len(_an2_elig))` eligible molecules, share 0.5 in the source. Built
fork531-an2full (1.0) and fork531-an2q (0.25). Run on downloaded notebooks as `python3 -I`, which needs only the
standard library:

    python3 -I scripts/an2_share.py notebooks/fork531/fork531.ipynb out.ipynb 0.25
"""

import argparse
import base64
import json
import re
import zlib
from pathlib import Path

BLOB = re.compile(r"""_E160_CELL35_Z\s*=\s*([rbu]*)['"]([A-Za-z0-9+/=\s]+)['"]""")
OLD = "int(round(0.5 * len(_an2_elig)))"


def rewrite_cell(source: str, share: str) -> str | None:
    m = BLOB.search(source)
    if not m:
        return None
    code = zlib.decompress(base64.b64decode(m.group(2))).decode()
    assert code.count(OLD) == 1, code.count(OLD)
    code = code.replace(OLD, f"int(round({share} * len(_an2_elig)))")
    blob = base64.b64encode(zlib.compress(code.encode(), 9)).decode()
    return source[: m.start(2)] + blob + source[m.end(2) :]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("src", type=Path)
    ap.add_argument("dst", type=Path)
    ap.add_argument("share", help="new AN2 share, written into the code verbatim (e.g. 0.25)")
    args = ap.parse_args()
    nb = json.loads(args.src.read_text())
    hits = 0
    for cell in nb["cells"]:
        new = rewrite_cell("".join(cell["source"]), args.share)
        if new is not None:
            cell["source"] = new
            hits += 1
    assert hits == 1, hits
    args.dst.write_text(json.dumps(nb, indent=1, ensure_ascii=False))
    print("ok", args.dst)


if __name__ == "__main__":
    main()
