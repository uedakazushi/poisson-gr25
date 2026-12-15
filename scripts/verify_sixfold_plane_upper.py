#!/usr/bin/env python3
"""Complete extension fibers on the two upper open orbits and all hyperplanes."""

from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S
import verify_sixfold_cut_criterion as C
from verify_sixfold_plane_lower import P, hyperplanes

DEST = C.DEST.with_name("sixfold_plane_upper.json")
SOURCE = C.DEST.with_name("fivefold_plane_upper.json")


def compute(source):
    points = {
        r["n"]: r["graphs"][2]["group"]
        for r in json.loads(source.read_text())["strata"]
        if r["key"] == 0
    }
    doc = []
    for n in (86, 87):
        g = points[n]
        h = {int(i): S.Rational(c) for i, c in g["point"].items()}
        a, b = C.action_matrix(h).nullspace()
        assert b == S.eye(15)[:, -1] and not a[-1]
        B = S.zeros(5)
        for (i, j), v in zip(C.NAMES, a):
            B[i, j] = B[j, i] = v
        assert B * C.OMEGA == (S.Rational(1, 10) if n == 86 else -1) * S.Matrix(
            g["generator"]
        ).applyfunc(S.Rational)
        (u, v), eq = C.residual(h, [a, b])
        gb = list(S.groebner(eq, u, v, domain=S.QQ, order="lex"))
        assert gb == ([1] if n == 86 else [u**2 - 6 * u + 5, v])
        lifts = []
        for t in ([] if n == 86 else [1, 5]):
            q = C.combine(
                [(c, C.euler(i)) for i, c in h.items()] + list(zip(t * a, C.KERNEL))
            )
            assert not any(P.linearized(q, q)) and not P.bivector_pfaffian(q)
            info = hyperplanes(q, 1)
            assert [r["vectors"] for r in info["systems"]] == [
                [{"03": "1", "14": "1"}],
                [{"01": "1"}],
                [{"02": "-1/6", "04": "1"}],
            ]
            lifts.append(dict(u=t, rank=4, **info))
        doc.append(
            dict(
                plane=n,
                point=C.row_string(h),
                basis=C.encode_basis([a, b]),
                ideal=list(map(str, gb)),
                lifts=lifts,
            )
        )
    return doc


if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--certificate", type=Path, default=DEST)
    ap.add_argument("--source", type=Path, default=SOURCE)
    args = ap.parse_args()
    assert __debug__
    payload = json.dumps(compute(args.source), sort_keys=True, indent=2) + "\n"
    if args.write:
        args.certificate.write_text(payload)
    assert payload == args.certificate.read_text()
    print("PASS", args.certificate.name)
