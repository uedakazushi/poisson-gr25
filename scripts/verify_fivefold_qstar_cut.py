#!/usr/bin/env python3
"""Higher local cuts at two extremal points of the intrinsic fivefold scheme."""

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from argparse import ArgumentParser
from hashlib import sha256
import json
import numpy as np
from verify_fivefold_qstar_extremes import (
    basic,
    submat,
    n,
    p,
    AXES,
    S,
    mm,
    matrix,
    arr,
    trial,
    CERTIFICATE as BASE,
)


def compute(i):
    full = basic()
    indices = submat(full)
    assert len(indices) == 450
    J = full[indices].astype(np.float32)
    bounds = {}
    k = 32 if i == 18 else 33
    x = np.zeros(n, np.float32)
    x[[125, 103, AXES[i]]] = [1, p - 1, 1]
    A = mm(J, x)
    assert not mm(A, x).any()
    K, dim = matrix(A).nullspace()
    assert dim == k
    K = arr(K)[:, :k]
    last = [] if i == 17 else None
    data = trial(
        J,
        K,
        A,
        d=17,
        H=11 if i == 17 else 10,
        batches=(2, 5),
        target=1 if i == 18 else 3,
        last=last,
    )
    if last is not None:
        data["multiplication"] = last[0]
    data["truncated_length"] = data.pop("length")
    print(i, data["hilbert"], data["truncated_length"], flush=True)
    bounds[i] = data
    return dict(
        prime=p,
        characters=S.W,
        axes=AXES,
        rows=indices,
        full_sha256=sha256(full.tobytes()).hexdigest(),
        bounds=bounds,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("i", type=int, choices=[17, 18])
    args = parser.parse_args()
    CERTIFICATE = BASE.with_name(f"fivefold_qstar_cut_{args.i}.json")
    assert __debug__
    data = json.loads(json.dumps(compute(args.i)))
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert data == json.loads(CERTIFICATE.read_text())
    print("PASS: full 17-cuts on the extremal character rays")
