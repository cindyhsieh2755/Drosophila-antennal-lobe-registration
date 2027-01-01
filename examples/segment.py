"""Run with python examples/segment.py input.tif outputs/sample"""

import sys
from al_segment.pipeline import segment

if __name__ == "__main__":
    report = segment(sys.argv[1], sys.argv[2])
    print("Registration", report["registration"])
    print("Review", report["review"])
