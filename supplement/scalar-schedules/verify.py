"""Bounded public verification of the scalar schedule note."""
import importlib.util
import json
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "arithmetic"))


def reference_model():
    """Adapt only the retained checker's private-layout import."""
    spec = importlib.util.spec_from_file_location(
        "scalar_reference_path_model", HERE / "reference" / "path_cover.py"
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def main():
    if not __debug__:
        raise RuntimeError("Verification requires assertions; do not use Python -O.")
    import verify_scalar_order_oracle as oracle_checks
    import verify_four_step_sign_equivalence as four
    import verify_five_step_sign_equivalence as five
    from scalar_order_oracle import exact_scalar_worst_case

    oracle_checks.load_legacy = reference_model
    report = oracle_checks.verify()
    assert report["seed_systems"] == 9780
    candidate = tuple(Fraction(n, 10**7) for n in (18353756, 25119018, 12271572))
    result = exact_scalar_worst_case(candidate)
    assert result["systems"] == 9780
    assert result["value"] == Fraction(1250000, 30372173)
    assert tuple(result["gradients"]) == (Fraction(2500000, 30372173),) * 4
    four.main()
    cover = five.certify()
    expected = json.loads((HERE / "certificates" / "four-step-cover.json").read_text())
    assert cover == expected, "The reconstructed covering certificate changed."
    print(json.dumps({
        "scalar_oracle": report,
        "second_schedule": {
            "steps": list(map(str, candidate)),
            "exact_worst_case": str(result["value"]),
            "systems": result["systems"],
            "worst_case_knots": [[str(x), str(g)] for x, g in result["witness"].knots],
        },
        "four_step_cover": {k: v for k, v in cover.items() if k != "trace"},
        "status": "All scalar supplement checks passed",
    }, indent=2))


if __name__ == "__main__":
    main()
