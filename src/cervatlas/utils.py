from pathlib import Path

import yaml


def load_params(path="config/params.yaml"):
    with open(path) as f:
        return yaml.safe_load(f)


def project_paths(params):
    root = Path(params["paths"]["project"])
    return {k: root / v for k, v in params["paths"].items() if k != "project"} | {"root": root}
