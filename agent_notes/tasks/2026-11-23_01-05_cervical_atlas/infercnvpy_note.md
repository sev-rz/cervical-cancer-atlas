# infercnvpy 0.6.1 crashes under pandas 3 because of one `.index.values` line, and it runs with a one-line cast in the caller

Scope: why `infercnvpy.tl.infercnv` crashed on 2026-11-23, and which setups run it. Tests ran on 2026-12-09 on the Mac (osx-arm64) in throwaway uv envs, on synthetic data. Nothing in the repo code or in `pixi.toml`/`pixi.lock` was changed.

The locked setup (infercnvpy 0.6.1, pandas 3.1.1, pyarrow 26.0.1, Python 3.12) crashes in every `tl.infercnv` call with `pyarrow.lib.ArrowInvalid: only handle 1-dimensional arrays`. Four setups run: a cast of `var_names` to `object` in the caller, a one-line patch of the library, pandas 2.3.3, or infercnvpy 0.7.0. The first three give the same `X_cnv` as each other (max absolute difference 0.0). infercnvpy 0.7.0 needs Python 3.13 and gives different numbers.

## Traceback (env A, `window_size=250`, paths shortened)

```
  File "infercnvpy/tl/_infercnv.py", line 121, in infercnv
  File "infercnvpy/tl/_infercnv.py", line 435, in _infercnv_chunk
  File "infercnvpy/tl/_infercnv.py", line 349, in _running_mean_for_chromosome
  File "infercnvpy/tl/_infercnv.py", line 217, in _running_mean
    convolved_gene_names = gene_list[convolution_indices]
  File "pandas/core/arrays/arrow/array.py", line 1104, in __getitem__
    return self.take(item)
  File "pyarrow/compute.py", line 509, in take
pyarrow.lib.ArrowInvalid: only handle 1-dimensional arrays
```

## Cause

`infercnvpy/tl/_infercnv.py:347` (0.6.1) builds the gene list with `var.loc[...].sort_values("start").index.values`. Line 217 then indexes it with the 2-D integer array `convolution_indices`. In pandas 3 the default string dtype is `str`, backed by pyarrow when pyarrow is installed. `Index.values` then returns an `ArrowStringArray` and not a numpy array, and its `take` accepts only 1-D indices. I checked the mechanism directly: `pd.Index(['a','b','c','d']).values[np.array([[0,1],[2,3]])]` raises `ArrowInvalid` under pandas 3.1.1 and returns a (2, 2) array under pandas 2.3.3.

The crash needs a chromosome with more genes than `window_size`, because line 217 sits in the branch `if n < x.shape[1]` (line 205). A toy matrix with few genes per chromosome can pass, but the atlas matrix (11,352 genes) always crashes. Without pyarrow, pandas 3 uses a Python-backed `StringArray`. Then `tl.infercnv` passes, but `calculate_gene_values=True` fails with `AttributeError: 'StringArray' object has no attribute 'flatten'` (env F).

A second, separate failure is in the GTF reader. `infercnvpy/io/_genepos.py:133` (0.6.1) calls `gtfparse.read_gtf(...).to_pandas()`. gtfparse 3.x returns a pandas DataFrame, so this raises `AttributeError: 'DataFrame' object has no attribute 'to_pandas'`. It works with gtfparse 2.9.1, which returns polars. `pixi.lock` has no gtfparse at all, because gtfparse is only in the `gtf` extra. So in the locked env `cnv.io.genomic_position_from_gtf` raises ImportError. The repo function `gene_positions(gtf)` in `src/cervatlas/malignant.py` avoids gtfparse.

## Results

Every env has anndata 0.13.4, scanpy 1.12.5 and numpy 2.5.5. The test data has 1,500 cells (500 reference) and 3,000 genes on chr1-chr22, with genes per chromosome in proportion to protein-coding genes (chr1: 334). Tumor cells have a gain on chr3 and a loss on chr13. "infercnv" covers `window_size` 250 and 101, the atlas call (`window_size=250, step=10, n_jobs=4`) and `calculate_gene_values=True`. "cnv_score" is `tl.pca`, `pp.neighbors`, `tl.leiden`, `tl.cnv_score`.

| Env | infercnvpy, Python, pandas | infercnv + cnv_score | GTF reader |
|---|---|---|---|
| A | 0.6.1, 3.12.15, 3.1.1 + pyarrow (as locked) | FAIL, ArrowInvalid | FAIL with gtfparse 3.3.3 |
| A + cast | same as A, caller sets `var_names.astype(object)` | PASS | (gtfparse 3.3.3, FAIL) |
| E | 0.6.1 patched at line 347, 3.12.15, 3.1.1 | PASS | PASS with gtfparse 2.9.1 |
| D | 0.6.1, 3.12.15, 2.3.3 | PASS | PASS with gtfparse 2.9.1 |
| B | 0.7.0, 3.13.16, 3.1.1 | PASS | PASS with gtfparse 3.3.3 |
| C | 0.7.0, 3.13.16, 2.3.3 | PASS | PASS with gtfparse 3.0.5 |
| F | 0.6.1, 3.12.15, 3.1.1 without pyarrow | PASS, except `calculate_gene_values` | not tested |

The patch in E replaces `.index.values` with `.index.to_numpy()` on line 347. `X_cnv` of "A + cast" and of E equals `X_cnv` of D (max absolute difference 0.0 at both window sizes). B equals C. 0.7.0 differs from 0.6.1 on the same data:

| Window | max abs diff of `X_cnv`, D vs B | nonzero share of `X_cnv`, D / B | Pearson r of `cnv_score`, D vs B |
|---|---|---|---|
| 250 | 0.151 | 0.066 / 0.163 | 0.937 |
| 101 | 0.165 | 0.072 / 0.174 | 0.969 |

Mean `cnv_score` at window 250 was 0.0049 (reference) and 0.0294 (tumor) in D, and 0.0170 and 0.0396 in B. The 0.7.0 release notes list changes to the method, for example "zero-baseline smoothing" (PR 209) and "correctness fixes from the 0.7.0 code review" (PR 217). I did not check which change causes the difference.

## Options and their cost

1. **Cast in the caller (recommended).** Add `b.var_names = b.var_names.astype(object)` right before `cnv.tl.infercnv`, after the last subset of `b`. The env stays as locked (0.6.1, pandas 3.1.1, Python 3.12). The cost is one line in repo code, and the infercnvpy call must first come back into `cnv_burden`, which now uses the own `infer_cnv`.
2. **Patch the installed library.** Same numbers as option 1. The patch lives in site-packages, outside git and the lock, so a reinstall removes it without warning.
3. **pandas 2.3.3 with 0.6.1.** Same numbers as option 1. `pixi.lock` has pandas 3.1.1 for the whole env, so this needs a second env or a downgrade for every step. Reading and writing h5ad files between a pandas 3 env and a pandas 2 env was not tested.
4. **infercnvpy 0.7.0.** Works with pandas 3 and pandas 2, and its GTF reader handles gtfparse 3. It requires Python >= 3.13 (PyPI metadata, and uv refused it on 3.12.15), but `pixi.toml` pins `python = "3.12.*"`. It also pins `scanpy<1.13`. So it needs either a Python 3.13 re-lock of the whole env (scvi-tools and the rest would need a new test) or a separate env for the CNV step. Its numbers differ from 0.6.1 (table above).

I recommend option 1, because it changes one line and no package, and it gives the same `X_cnv` as pandas 2.3.3. Option 4 wins if you want the final atlas on the maintained release and its newer method, or if the env moves to Python 3.13 anyway. Whether infercnvpy replaces the own `infer_cnv` caller at all is your decision (STATE.md, item 4).

## Setup of option 1 on the cluster

I do not know how the cluster env was built (pixi, or pip into the sc-hub kernel env). Run these lines in the env that runs `scripts/04_annotate_malignant.py`. First check the versions:

```bash
python -c "import sys; from importlib.metadata import version as v; print(sys.version.split()[0], *[p+'='+v(p) for p in ('infercnvpy','pandas','anndata','scanpy','pyarrow')])"
```

If infercnvpy is missing or not 0.6.1:

```bash
python -m pip install "infercnvpy==0.6.1"
```

In `cnv_burden`, after `sc.pp.log1p(b)`, the call becomes the following. It takes gene positions from the repo `gene_positions(gtf)`, so it needs no gtfparse.

```python
import infercnvpy as cnv
b.var = b.var.join(gene_positions(gtf))          # adds chromosome, start, end by gene symbol
b = b[:, b.var["chromosome"].notna()].copy()
b.var_names = b.var_names.astype(object)         # pandas 3: avoids ArrowInvalid in infercnvpy 0.6.1
cnv.tl.infercnv(b, reference_key=lineage_key, reference_cat=list(ref_lineages), window_size=250, step=10, n_jobs=12)
```

I ran this snippet with unpatched 0.6.1 and pandas 3.1.1 on synthetic data with a sparse `X`. It printed `PASS snippet 3.1.1 3000 genes (1500, 30)`. If `b.var` already has a `chromosome` column, `join` raises an error about overlapping columns.

## Verified

Each env ran `scripts/repro.py` in the scratchpad folder `infercnvpy_test`, for example:

```bash
envA_061_pd3/bin/python -I scripts/repro.py out/A
```

Env A printed `SUMMARY {'infercnv_ws250': False, 'infercnv_ws101': False, 'infercnv_atlas_call': False, 'infercnv_gene_values': False, 'genomic_position_from_gtf': False}`. Envs B, C, D and E printed `True` for every key. "A + cast" printed `True` for every key except `genomic_position_from_gtf`. The comparison of the saved `X_cnv` arrays printed `max|dX_cnv| vs D = 0.0` for "A + cast" at both window sizes.

## Not verified

- The crash on the cluster on 2026-11-23. No traceback was kept, and the cluster versions of infercnvpy, pandas, pyarrow and gtfparse are not recorded. The code comment of 2026-11-23 ("infercnvpy 0.6.1 crashes with pandas 3 / pyarrow") matches the ArrowInvalid crash. If the cluster had another version, the setup check above shows it.
- Real atlas data. All runs used synthetic data. The cast does not touch the numbers, so I expect the same behavior, but a run on one atlas dataset checks it.
- Linux. All runs were on macOS arm64. The cause is in pandas and pyarrow code and not in the platform, but the cluster run is the check.
- `cnv_score` of E against D correlates at 0.992 (window 250) although `X_cnv` is identical. `cnv_score` averages over Leiden clusters, so the clusters differ slightly between the two runs. I did not look into it.

## Next

No repo file except this note changed. Restoring the infercnvpy call in `src/cervatlas/malignant.py` and a test run on one atlas dataset on the cluster wait for your decision on option 1 or option 4. The test envs, scripts and logs are in `/private/tmp/claude-501/-Users-sev-rz-Desktop-zhao-lab-cervical-cancer-atlas/e709aab6-6f2c-4110-b5dc-73ad369c5fe7/scratchpad/infercnvpy_test/`, which a reboot can clear.
