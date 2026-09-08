"""Bounded public checks for the horizon--dimension note."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "arithmetic"))


def main():
    if not __debug__:
        raise RuntimeError("Verification requires assertions; do not use Python -O.")
    import verify_dimension_chain
    import verify_checkpoint_chain
    import verify_coefficient_huber_floor
    import certify_upper_constants
    from certify_signed_sequence_slack import certify
    from flint import arb

    verify_dimension_chain.main()
    verify_checkpoint_chain.main()
    coefficient_report = verify_coefficient_huber_floor.verify()
    saved = json.loads((HERE / "certificates" / "upper-trees.json").read_text())
    upper_report = certify_upper_constants.verify(saved["trees"])
    assert upper_report["selected_tree_enclosures"] == 1020
    intervals = []
    for alpha, panels, denominator in (
        ("0.6342", 512, 20000),
        ("0.634161", 2048, 2500000),
    ):
        bound = certify(alpha, "0.4506", panels, 128)
        assert bound < -arb(1) / denominator, (
            f"The required strict margin was not certified at alpha={alpha}: {bound}"
        )
        intervals.append({
            "alpha": alpha, "lambda": "0.4506",
            "panels": panels, "precision_bits": 128,
            "upper_estimate_ball": str(bound),
            "certified_J_strict_upper": f"-1/{denominator}",
        })
    print(json.dumps({
        "coefficient_checks": coefficient_report,
        "upper_trees": upper_report,
        "strict_slack_certificates": intervals,
        "status": "All horizon-dimension supplement checks passed",
        "scope": "Finite arithmetic and construction checks; universal proofs are in the paper and cited sources",
    }, indent=2))


if __name__ == "__main__":
    main()
