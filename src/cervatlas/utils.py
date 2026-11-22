import time
from pathlib import Path

import yaml


def load_params(path="config/params.yaml"):
    with open(path) as f:
        return yaml.safe_load(f)


def project_paths(params):
    root = Path(params["paths"]["project"])
    return {k: root / v for k, v in params["paths"].items() if k != "project"} | {"root": root}


def safe_write_h5ad(a, path, tries=6, wait=20):
    """write_h5ad with retries: large writes to Lustre can fail transiently with 'Bad address' (EFAULT)."""
    path = Path(path)
    for i in range(tries):
        try:
            a.write_h5ad(path)
            return
        except OSError as e:
            print(f"write failed (try {i + 1}): {str(e)[:100]}", flush=True)
            path.unlink(missing_ok=True)
            time.sleep(wait)
    raise RuntimeError(f"could not write {path}")
