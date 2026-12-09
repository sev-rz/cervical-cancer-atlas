import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import pandas as pd
import yaml


def load_params(path="config/params.yaml"):
    """Pipeline settings. The file named by the environment variable ATLAS_PARAMS (e.g. config/params_twin.yaml) overrides
    keys of the base file; a key the base file lacks is an error. A twin run must write only under work/twin/."""
    with open(path) as f:
        params = yaml.safe_load(f)
    override = os.environ.get("ATLAS_PARAMS")
    if override:
        with open(override) as f:
            _merge(params, yaml.safe_load(f), override)
    if params["twin"]["datasets"]:
        bad = [k for k in ("interim", "processed", "results") if not params["paths"][k].startswith("work/twin/")]
        if bad:
            raise ValueError(f"twin run: paths {bad} must lie under work/twin/ so the twin never writes into the full-run folders")
    return params


def _merge(base, override, source):
    for k, v in override.items():
        if k not in base:
            raise KeyError(f"{source}: unknown key {k!r} (it is not in config/params.yaml)")
        if isinstance(v, dict) and isinstance(base[k], dict):
            _merge(base[k], v, source)
        else:
            base[k] = v


def project_paths(params):
    root = Path(params["paths"]["project"])
    return {k: root / v for k, v in params["paths"].items() if k != "project"} | {"root": root}


def included_samples(params, path="metadata/samples.tsv"):
    """Rows of the sample table that enter the atlas (include == yes), limited to the twin datasets in a twin run."""
    s = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    s = s[s["include"] == "yes"]
    if params["twin"]["datasets"]:
        unknown = set(params["twin"]["datasets"]) - set(s["dataset"])
        if unknown:
            raise ValueError(f"twin datasets not in the sample table: {sorted(unknown)}")
        s = s[s["dataset"].isin(params["twin"]["datasets"])]
    return s


def main_subcluster_key(params):
    """obs column of the epithelial sub-clusters at the resolution the user picked after step 06. Stops while none is picked."""
    cfg = params["subclusters"]
    r = cfg["main_resolution"]
    if r is None:
        sys.exit("subclusters.main_resolution is null in config/params.yaml. Pick one of "
                 f"{cfg['resolutions']} from the step 06 tables (epithelial_subclusters_by_resolution.tsv, "
                 "epithelial_subclusters_summary.tsv), set it, then run steps 07 onwards.")
    if r not in cfg["resolutions"]:
        raise ValueError(f"subclusters.main_resolution {r} is not one of the computed resolutions {cfg['resolutions']}")
    return f"epi_louvain_r{r}"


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
