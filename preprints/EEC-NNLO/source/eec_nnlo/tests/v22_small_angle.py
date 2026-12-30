"""Replay the z^1 assembly from the published branch sums, without writing files."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from v22rjoin import calculate, res

if __name__ == "__main__":
    expected = json.loads((res / "v22rjoin.json").read_bytes())
    result = calculate(False)
    assert result == expected, "recomputed table or input hashes differ"
    assert result["complete"] and len(result["checked_colors"]) == 7
    assert (result["old_entries"], result["new_entries"]) == (15, 6)
    assert result["direct_zero_pole_slots"] == 196
    assert result["direct_zero_high_log_slots"] == 35
    print("21 coefficients verified, 196 pole and 35 higher-log cancellations")
    print("nf=5", result["coefficients"]["nf5"]["numeric"])
