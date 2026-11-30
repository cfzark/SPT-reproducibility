"""Render the paper's clinical displays from reference or recomputed summaries."""
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
data = Path(sys.argv[1]) if len(sys.argv)>1 else root / "reference/clinical"
out = Path(sys.argv[2]) if len(sys.argv)>2 else root / "output/displays"
for name in ("budget", "comparison", "nodal", "supplement"):
    subprocess.run([sys.executable, root / "plots" / (name + ".py"), data, out], check=True)
