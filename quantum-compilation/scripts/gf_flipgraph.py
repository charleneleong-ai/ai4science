"""Start and check flip-graph searches for cheap GF(2^(m·n)) multipliers (scripts/gf_flipgraph.c).

    uv run python scripts/gf_flipgraph.py start 2 6 start_gf4_6.txt     # 36-term schoolbook
    gf_flipgraph start_gf4_6.txt 13 14 1000000 <seed> <out_dir>         # the C walker
    uv run python scripts/gf_flipgraph.py verify <out_dir>/rank13_seed1.txt

Findings: research_notes/2026-12-06-dqi-construction-survey/gf2n_arithmetic.md §5.
"""

from __future__ import annotations

from pathlib import Path
from typing import Annotated

import typer

from quantum_compilation.dqi_stages import MULTIPLIERS
from quantum_compilation.gf_tensor import ExtensionField, Scheme, is_field_multiplication

app = typer.Typer(add_completion=False)


@app.command()
def start(
    m: Annotated[int, typer.Argument(help="Base field GF(2^m): 1 or 2.")],
    n: Annotated[int, typer.Argument(help="Extension degree over the base field.")],
    out: Annotated[Path, typer.Argument(help="Where to write the schoolbook scheme.")],
) -> None:
    field = ExtensionField(m, n)
    field.schoolbook().to_file(out)
    typer.echo(f"GF({2**m})^{n} modulus {field.modulus.tolist()}: rank {n * n} written to {out}")


@app.command()
def tower(
    inner: Annotated[Path, typer.Argument(help="A scheme for GF(2^m)^n, from `start` or the walker.")],
    out: Annotated[Path, typer.Argument(help="Where to write the scheme for GF(2^m)^(2n).")],
) -> None:
    scheme = Scheme.from_file(inner)
    squared = ExtensionField(scheme.m, scheme.n).karatsuba_square(scheme)
    squared.to_file(out)
    typer.echo(f"rank {scheme.rank} → {squared.rank} for GF({2**scheme.m})^{squared.n}, written to {out}")


@app.command()
def binary(
    scheme_path: Annotated[Path, typer.Argument(help="A GF(4) scheme, from the walker or `tower`.")],
    out: Annotated[Path, typer.Argument(help="Where to write the GF(2) scheme, three terms per GF(4) term.")],
) -> None:
    scheme = Scheme.from_file(scheme_path).over_gf2()
    scheme.to_file(out)
    typer.echo(f"rank {scheme.rank} over GF(2) for GF(2^{scheme.n}), written to {out}")


@app.command()
def verify(paths: Annotated[list[Path], typer.Argument(help="Scheme files written by the walker.")]) -> None:
    """Checks the field axioms rather than one basis, so tower-basis schemes verify too."""
    for path in paths:
        scheme = Scheme.from_file(path)
        ok = is_field_multiplication(scheme.tensor(), scheme.m)
        baseline = next((t for t, wires, _ in MULTIPLIERS if wires == scheme.m * scheme.n), None)
        against = f" (frontier {baseline})" if baseline else ""
        typer.echo(f"{path.name}: rank {scheme.rank}, {scheme.toffolis} Toffolis{against}, "
                   f"{'VALID' if ok else 'INVALID'}")
        if not ok:
            raise typer.Exit(1)


if __name__ == "__main__":
    app()
