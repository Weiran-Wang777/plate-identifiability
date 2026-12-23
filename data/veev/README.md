# `data/veev/` — external direction check (not redistributed)

This folder is intentionally empty in the repository. It holds the count matrix and per-cell
metadata for the VEEV (TC-83) viscRNA-Seq dataset used for the direction check in **Table S4**.

Source: GEO **GSE145815** — Yao et al., *PLoS Neglected Tropical Diseases* 2021, 15(3): e0009306.

Put the downloaded files here, then run from the repository root:

```bash
python scripts/47_veev_strict.py    # strict QC -> tables/x_veev_strict.tsv (Table S4)
python scripts/46_veev_probe.py    # loose QC probe, audit trail only
```

QC follows the original study on the metadata `coverage` column (`coverage > 3e5` and more than
500 detected genes), giving 1 930 cells on 6 plates. The ERCC criterion of the original paper
cannot be applied because the public count table contains host genes only; this is one of the two
reasons the cell count differs from the 2 004 reported there.

`tables/x_veev_strict.tsv` is shipped with the repository, so Table S4 can be inspected without
downloading this dataset. The script itself cannot be re-run without it.
