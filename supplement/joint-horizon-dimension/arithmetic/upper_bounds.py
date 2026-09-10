"""Exact verification of the two stated all-horizon upper bounds.

The full check reconstructs the selected trees and verifies the large seed
block. The quick check verifies the small all-horizon construction, the
power-series constants, and the identity of the large certificate file.
The join formulas are those of Grimmer--Shu--Wang (arXiv:2410.16249v2),
as stated in the paper's constructive upper comparison.
"""
import argparse
import gzip
import hashlib
import json
from math import isqrt
from pathlib import Path

from power_enclosure import certify_seed_ranges, silver_constants

HERE = Path(__file__).resolve().parents[1]
Q = 1 << 80
ARCHIVE_SHA256 = "d26e2e767c5061f626aa8f582d7dd2a7456fe34240edccd48ceb3a81e0bd8074"
PAYLOAD_SHA256 = "4f94f8c4b451cc4635e90f7d6cc4b3a76f0f228dba2f007c3da3e5abea79a0dc"


def join(kind, a, b):
    """Round a join parameter down and verify its defining radical bound."""
    if kind == "S":
        base, rad = a + b, a*a + 6*a*b + b*b
    else:
        base, rad = 4*a + b, b*b + 8*a*b
    c = (base + isqrt(rad)) // 2
    rem = 2*c - base
    assert c > 0 and (rem <= 0 or rem*rem <= rad)
    return c


def small_certificate():
    """Verify the selected small trees and the all-horizon comparisons."""
    data = json.loads((HERE / "certificates/small-upper-trees.json").read_text())
    assert data["denominator"] == Q
    inv, splits = data["inverse_lower"], data["splits"]
    for kind in ("S", "F"):
        assert len(inv[kind]) == len(splits[kind]) == 128
        assert inv[kind][1] == Q
        for n in range(2, 128):
            m = splits[kind][n]
            assert 1 <= m < n
            assert inv[kind][n] <= join(kind, inv["S"][m], inv[kind][n-m])
    # s < 159/125, by the exact expansion of (1+sqrt(2))^125.
    a, b = 1, 0
    for _ in range(125):
        a, b = a+2*b, a+b
    diff = (1 << 159)-a
    assert diff > 0 and diff*diff > 2*b*b
    f = inv["F"]
    for n in range(3, 64):
        assert (10*Q)**125*n**159 <= (6*f[n])**125
    for m in range(64, 128):
        assert (1000*Q)**125*(m+1)**159 <= (438*f[m])**125
    assert f[2] == 4*Q
    # 3/10 < (1+sqrt(2))/8 and 219/1000 < 3/10.
    assert 49 < 50
    return {"selected_join_checks": 252, "finite_horizons": 61,
            "dyadic_seeds": 64}


def file_hash(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(65536), b""):
            h.update(block)
    return h.hexdigest()


def verify(quick=False):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    small = small_certificate()
    archive = HERE / "certificates/upper-splits.json.gz"
    assert file_hash(archive) == ARCHIVE_SHA256
    constants = silver_constants()
    assert constants["exponent_upper"] - constants["exponent_lower"] == 532
    report = {"small_all_horizon_bound": small,
              "large_archive_sha256": ARCHIVE_SHA256,
              "large_certificate_replayed": not quick}
    if quick:
        return report
    with gzip.open(archive, "rb") as stream:
        payload = stream.read()
    assert hashlib.sha256(payload).hexdigest() == PAYLOAD_SHA256
    data = json.loads(payload)
    del payload
    assert int(data["denominator"]) == Q
    splits = data["splits"]
    count = 4194304
    assert len(splits["S"]) == len(splits["F"]) == count
    inv = {"S": [0, Q], "F": [0, Q]}
    for n in range(2, count):
        for kind in ("S", "F"):
            m = splits[kind][n]
            assert 1 <= m < n
            inv[kind].append(join(kind, inv["S"][m], inv[kind][n-m]))
    certified = certify_seed_ranges(inv["F"], Q, [21], parts=16384,
                                    constant_denominator=10**12)
    row = certified["seed_ranges"][0]
    assert row["constant_numerator"] == 211556239176
    assert row["minimum_horizon"] == 2097151
    assert row["comparisons"] == 2097152
    report["large_selected_join_checks"] = 2*(count-2)
    report["large_seed_certificate"] = certified
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true")
    print(json.dumps(verify(parser.parse_args().quick), indent=2))
