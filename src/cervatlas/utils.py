import os
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

import yaml


def load_params(path="config/params.yaml"):
    with open(path) as f:
        return yaml.safe_load(f)


def project_paths(params):
    root = Path(params["paths"]["project"])
    return {k: root / v for k, v in params["paths"].items() if k != "project"} | {"root": root}


def _local_tmp():
    base = os.environ.get("TMPDIR")
    return base if base and os.path.isdir(base) else "/tmp"


def safe_write_h5ad(a, path, tries=6, wait=15):
    """Write an AnnData file reliably on Lustre, where big direct writes can fail transiently ('Bad address').
    The file is written to node-local disk first, copied next to the target with retries, and only then moved over
    the old file, so an existing file is never lost to a failed write."""
    path = Path(path)
    tmp = Path(tempfile.mkdtemp(prefix="h5ad_", dir=_local_tmp()))
    local = tmp / path.name
    a.write_h5ad(local)
    staged = path.with_name(path.name + ".tmp")
    for i in range(tries):
        if subprocess.run(["cp", str(local), str(staged)]).returncode == 0 and staged.stat().st_size == local.stat().st_size:
            os.replace(staged, path)
            shutil.rmtree(tmp, ignore_errors=True)
            return
        print(f"copy to Lustre failed (try {i + 1})", flush=True)
        staged.unlink(missing_ok=True)
        time.sleep(wait)
    raise RuntimeError(f"could not write {path}; finished file kept at {local}")
