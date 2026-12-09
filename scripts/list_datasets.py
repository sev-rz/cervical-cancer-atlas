"""Print the dataset ids that enter this run (full or twin), one per line, for the per-dataset Slurm jobs of steps 1 and 4."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params
from cervatlas.utils import included_samples

print("\n".join(sorted(included_samples(load_params())["dataset"].unique())))
