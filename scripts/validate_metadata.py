"""Check that metadata/sources.tsv and samples.tsv agree on dataset_id."""
import pandas as pd
src = pd.read_csv("metadata/sources.tsv", sep="\t")
smp = pd.read_csv("metadata/samples.tsv", sep="\t")
assert src["dataset_id"].is_unique, "duplicate dataset_id in sources.tsv"
unknown = set(smp["dataset_id"]) - set(src["dataset_id"])
assert not unknown, f"samples.tsv has unknown dataset_id: {unknown}"
print(f"OK: {len(src)} datasets, {len(smp)} samples")
