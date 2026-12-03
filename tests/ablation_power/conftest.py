"""Put explorations/ablation_power on sys.path so its modules can import each other by name."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "explorations/ablation_power"))
