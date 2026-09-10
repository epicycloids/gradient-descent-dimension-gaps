"""Run the finite arithmetic certificates for the joint bounds.

With --quick, run every signed-bound check and the small upper-bound
certificate, then verify the large archive's hash. Without --quick,
also reconstruct its selected trees and verify every large seed bound.
"""
import argparse
import runpy
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'arithmetic'))

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--quick', action='store_true')
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    runpy.run_path(str(HERE / 'arithmetic/signed_bounds.py'), run_name='__main__')
    from upper_bounds import verify
    import json
    print(json.dumps(verify(quick=args.quick), indent=2))
