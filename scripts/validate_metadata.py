"""Check that metadata/sources.tsv and samples.tsv agree on dataset ids."""
import pandas as pd
src = pd.read_csv("metadata/sources.tsv", sep="\t")
smp = pd.read_csv("metadata/samples.tsv", sep="\t")
assert src["dataset_id"].is_unique, "duplicate dataset_id in sources.tsv"
# samples.tsv names a dataset by its accession (E-MTAB-12305) or, without one, by its dataset_id (LAB_WNX004)
unknown = set(smp["dataset"]) - set(src["dataset_id"]) - set(src["accession"])
assert not unknown, f"samples.tsv has unknown dataset: {unknown}"
print(f"OK: {len(src)} datasets, {len(smp)} samples")
