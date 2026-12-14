# Groups of near-best graphs

Group: same graph once sources below 5% are dropped and successive admixtures of one lineage are read as one multi-way admixture.  Near-best: within 10 nats of the best candidate.

## mxl_ibs: enumeration

**2 admixtures**: 2526 candidates, 1 within 10 nats in 1 group(s); next graph -85.8, next group -85.8.

| Δ ELBO | group | graph | fractions | MXL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((CHB,[[MXL]1]1),(YRI,[[MXL]1]2)),(IBS,[MXL]2))` | 0.60, 0.11 | IBS 60%, CHB 35%, YRI 4% |

Group 1 is `(((CHB,[MXL]1),(YRI,[MXL]2)),(IBS,[MXL]3))`.

## mxl_ibs: from_tree

**0 admixtures**: 15 candidates, 1 within 10 nats in 1 group(s); next graph -385.1, next group -385.1.

| Δ ELBO | group | graph | fractions | MXL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((IBS,MXL),CHB),YRI)` |  | IBS 100% |

Group 1 is `(((IBS,MXL),CHB),YRI)`.

**1 admixtures**: 14 candidates, 1 within 10 nats in 1 group(s); next graph -120.6, next group -824.2.

| Δ ELBO | group | graph | fractions | MXL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((IBS,MXL),[CHB]1),(YRI,[CHB]2))` | 0.00 | IBS 100% |

Group 1 is `(((IBS,MXL),CHB),YRI)`.

**2 admixtures**: 40 candidates, 1 within 10 nats in 1 group(s); next graph -66.6, next group -66.6.

| Δ ELBO | group | graph | fractions | MXL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((MXL,[IBS]1),[CHB]1),((YRI,[IBS]2),[CHB]2))` | 0.02, 0.09 | IBS 100% |

Group 1 is `(((IBS,MXL),[CHB]1),(YRI,[CHB]2))`.

**3 admixtures**: 80 candidates, 2 within 10 nats in 2 group(s); next graph -0.2, next group -0.2.

| Δ ELBO | group | graph | fractions | MXL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((MXL,[IBS]1),[(CHB,[YRI]1)]1),(([IBS]2,[YRI]2),[(CHB,[YRI]1)]2))` | 0.58, 0.79, 0.00 | IBS 100% |
| -0.2 | 2 | `(((MXL,[IBS]1),[CHB]1),(([CHB]2,[YRI]1),([IBS]2,[YRI]2)))` | 0.53, 0.08, 0.21 | IBS 100% |

Group 1 is `(((CHB,[YRI]1),(MXL,[IBS]1)),([IBS]2,[YRI]2))`.

**4 admixtures**: 132 candidates, 1 within 10 nats in 1 group(s); next graph -34.2, next group -34.2.

| Δ ELBO | group | graph | fractions | MXL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `((([IBS]1,[MXL]1),[(([MXL]2,[YRI]1),CHB)]1),(([IBS]2,[YRI]2),[(([MXL]2,[YRI]1),CHB)]2))` | 0.02, 0.99, 0.75, 0.27 | IBS 75%, YRI 25% |

Group 1 is `(((IBS,[MXL]1),[(CHB,[MXL]2)]1),(YRI,[(CHB,[MXL]2)]2))`.

**5 admixtures**: 198 candidates, 3 within 10 nats in 3 group(s); next graph -0.3, next group -0.3.

| Δ ELBO | group | graph | fractions | MXL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((([IBS]1,[MXL]1),[(CHB,[([MXL]2,[YRI]1)]1)]1),[([MXL]2,[YRI]1)]2),(([IBS]2,[YRI]2),[(CHB,[([MXL]2,[YRI]1)]1)]2))` | 0.06, 0.99, 0.36, 0.30, 0.95 | YRI 64%, IBS 36% |
| -0.3 | 2 | `(((([IBS]1,[YRI]1),[([MXL]1,[YRI]2)]1),[(CHB,[([MXL]1,[YRI]2)]2)]1),(([IBS]2,[MXL]2),[(CHB,[([MXL]1,[YRI]2)]2)]2))` | 0.31, 0.99, 0.40, 0.28, 0.96 | YRI 60%, IBS 40% |
| -5.4 | 3 | `(((([([MXL]1,[YRI]1)]1,[IBS]1),[YRI]2),[(CHB,[([MXL]1,[YRI]1)]2)]1),(([IBS]2,[MXL]2),[(CHB,[([MXL]1,[YRI]1)]2)]2))` | 0.16, 1.00, 0.82, 0.62, 0.04 | IBS 82%, YRI 18% |

Group 1 is `(((([IBS]1,[MXL]1),[(CHB,[MXL]2)]1),[MXL]3),((YRI,[IBS]2),[(CHB,[MXL]2)]2))`.

**6 admixtures**: 272 candidates, 9 within 10 nats in 8 group(s); next graph -0.1, next group -0.1.

| Δ ELBO | group | graph | fractions | MXL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((([IBS]1,[MXL]1),[(CHB,[([MXL]2,[YRI]1)]1)]1),[[([MXL]2,[YRI]1)]2]1),(([(CHB,[([MXL]2,[YRI]1)]1)]2,[[([MXL]2,[YRI]1)]2]2),([IBS]2,[YRI]2)))` | 0.03, 0.99, 0.39, 0.22, 0.95, 0.77 | YRI 61%, IBS 39% |
| -0.1 | 2 | `((((([IBS]1,[MXL]1),[CHB]1),[([([MXL]2,[YRI]1)]1,[CHB]2)]1),[([MXL]2,[YRI]1)]2),(([IBS]2,[YRI]2),[([([MXL]2,[YRI]1)]1,[CHB]2)]2))` | 0.00, 0.99, 0.41, 0.47, 0.97, 0.09 | YRI 59%, IBS 41% |
| -4.2 | 3 | `(((([IBS]1,[MXL]1),[(CHB,[[([MXL]2,[YRI]1)]1]1)]1),[([MXL]2,[YRI]1)]2),((([YRI]2,[[([MXL]2,[YRI]1)]1]2),[IBS]2),[(CHB,[[([MXL]2,[YRI]1)]1]1)]2))` | 0.42, 0.98, 0.23, 0.52, 0.47, 0.97 | YRI 77%, IBS 23% |
| -5.0 | 4 | `((([((CHB,[([MXL]1,[YRI]1)]1),[([IBS]1,[MXL]2)]1)]1,[([IBS]1,[MXL]2)]2),[([MXL]1,[YRI]1)]2),(([IBS]2,[YRI]2),[((CHB,[([MXL]1,[YRI]1)]1),[([IBS]1,[MXL]2)]1)]2))` | 0.00, 0.99, 0.40, 0.52, 0.86, 0.18 | YRI 60%, IBS 40% |
| -5.5 | 5 | `(((([(CHB,[([MXL]1,[YRI]1)]1)]1,[([IBS]1,[MXL]2)]1),[([MXL]1,[YRI]1)]2),[([IBS]1,[MXL]2)]2),(([IBS]2,[YRI]2),[(CHB,[([MXL]1,[YRI]1)]1)]2))` | 0.01, 0.99, 0.39, 0.30, 0.11, 0.14 | YRI 61%, IBS 39% |
| -7.1 | 6 | `(((([IBS]1,[MXL]1),[(CHB,[([MXL]2,[YRI]1)]1)]1),[[([MXL]2,[YRI]1)]2]1),((([IBS]2,[[([MXL]2,[YRI]1)]2]2),[YRI]2),[(CHB,[([MXL]2,[YRI]1)]1)]2))` | 0.35, 0.99, 0.26, 0.26, 0.95, 0.55 | YRI 74%, IBS 26% |
| -7.7 | 2 | `(((([IBS]1,[YRI]1),[([IBS]2,[MXL]1)]1),[(CHB,[([MXL]2,[YRI]2)]1)]1),(([(CHB,[([MXL]2,[YRI]2)]1)]2,[([IBS]2,[MXL]1)]2),[([MXL]2,[YRI]2)]2))` | 0.00, 0.99, 0.38, 0.47, 0.80, 1.00 | YRI 62%, IBS 38% |
| -8.0 | 7 | `(((([IBS]1,[MXL]1),[(CHB,[([MXL]2,[YRI]1)]1)]1),([([IBS]2,[YRI]2)]1,[([MXL]2,[YRI]1)]2)),([(CHB,[([MXL]2,[YRI]1)]1)]2,[([IBS]2,[YRI]2)]2))` | 0.11, 0.99, 0.37, 0.35, 0.96, 0.14 | YRI 63%, IBS 37% |
| -8.3 | 8 | `((((([IBS]1,[MXL]1),[[(CHB,[([MXL]2,[YRI]1)]1)]1]1),[(CHB,[([MXL]2,[YRI]1)]1)]2),[([MXL]2,[YRI]1)]2),(([IBS]2,[YRI]2),[[(CHB,[([MXL]2,[YRI]1)]1)]1]2))` | 0.10, 0.99, 0.38, 0.32, 0.09, 0.57 | YRI 62%, IBS 38% |

Group 1 is `((((CHB,[MXL]1),[MXL]2),YRI),((IBS,[MXL]3),[MXL]4))`.

## mxl_ibs: from_best

**3 admixtures**: 78 candidates, 1 within 10 nats in 1 group(s); next graph -12.5, next group -12.5.

| Δ ELBO | group | graph | fractions | MXL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `((((CHB,[IBS]1),[[MXL]1]1),(YRI,[[MXL]1]2)),([IBS]2,[MXL]2))` | 0.47, 0.04, 0.87 | IBS+CHB 51%, IBS 47%, YRI 2% |

Group 1 is `((((CHB,[IBS]1),[MXL]1),YRI),([IBS]2,[MXL]2))`.

**4 admixtures**: 134 candidates, 4 within 10 nats in 4 group(s); next graph -4.9, next group -4.9.

| Δ ELBO | group | graph | fractions | MXL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `((((CHB,[[IBS]1]1),[[MXL]1]1),((YRI,[[MXL]1]2),[[IBS]1]2)),([IBS]2,[MXL]2))` | 0.73, 0.06, 0.79, 0.57 | IBS 73%, IBS+CHB 25%, YRI 2% |
| -4.9 | 2 | `(((((CHB,[[IBS]1]1),[[MXL]1]1),[[IBS]1]2),(YRI,[[MXL]1]2)),([IBS]2,[MXL]2))` | 0.25, 0.02, 0.27, 0.13 | IBS+CHB 73%, IBS 25%, YRI 1% |
| -7.6 | 3 | `(((([CHB]1,[IBS]1),[([CHB]2,[MXL]1)]1),(YRI,[([CHB]2,[MXL]1)]2)),([IBS]2,[MXL]2))` | 0.24, 0.39, 0.97, 0.02 | CHB 76%, IBS 24% |
| -10.0 | 4 | `(((([CHB]1,[IBS]1),([CHB]2,[[MXL]1]1)),(YRI,[[MXL]1]2)),([IBS]2,[MXL]2))` | 0.26, 0.02, 0.28, 0.02 | CHB 73%, IBS 26%, YRI 1% |

Group 1 is `((((CHB,[IBS]1),[MXL]1),((YRI,[MXL]2),[IBS]2)),([IBS]3,[MXL]3))`.

**5 admixtures**: 204 candidates, 1 within 10 nats in 1 group(s); next graph -15.1, next group -16.8.

| Δ ELBO | group | graph | fractions | MXL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `((((YRI,[([CHB]1,[MXL]1)]1),[[IBS]1]1),(([CHB]2,[[IBS]1]2),[([CHB]1,[MXL]1)]2)),([IBS]2,[MXL]2))` | 0.73, 0.79, 0.55, 0.99, 0.06 | IBS 73%, CHB 27% |

Group 1 is `((((CHB,[IBS]1),[MXL]1),((YRI,[MXL]2),[IBS]2)),([IBS]3,[MXL]3))`.

**6 admixtures**: 280 candidates, 21 within 10 nats in 11 group(s); next graph -2.1, next group -2.2.

| Δ ELBO | group | graph | fractions | MXL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `((((YRI,[([CHB]1,[[MXL]1]1)]1),[[IBS]1]1),(([CHB]2,[[IBS]1]2),[([CHB]1,[[MXL]1]1)]2)),(([IBS]2,[MXL]2),[[MXL]1]2))` | 0.78, 0.53, 0.99, 0.64, 0.62, 0.06 | IBS+MXL 40%, IBS 36%, CHB 24% |
| -2.1 | 1 | `((((YRI,[([CHB]1,[MXL]1)]1),[[IBS]1]1),(([CHB]2,[[IBS]1]2),[([CHB]1,[MXL]1)]2)),(([IBS]2,[[MXL]2]1),[[MXL]2]2))` | 0.74, 0.79, 0.53, 0.99, 0.06, 0.49 | IBS 38%, IBS+MXL 36%, CHB 26% |
| -2.2 | 2 | `((((YRI,[([CHB]1,[MXL]1)]1),[[[IBS]1]1]1),(([([CHB]1,[MXL]1)]2,[[[IBS]1]1]2),([CHB]2,[[IBS]1]2))),([IBS]2,[MXL]2))` | 0.61, 0.73, 0.18, 0.99, 0.04, 0.27 | IBS 61%, CHB 39% |
| -2.9 | 2 | `((((YRI,[([CHB]1,[MXL]1)]1),[[IBS]1]1),(([([CHB]1,[MXL]1)]2,[[IBS]2]1),([CHB]2,[[IBS]1]2))),([MXL]2,[[IBS]2]2))` | 0.63, 0.88, 0.55, 0.99, 0.04, 0.88 | IBS 63%, CHB 37% |
| -3.5 | 3 | `((((YRI,[([CHB]1,[[MXL]1]1)]1),[[(IBS,[MXL]2)]1]1),(([CHB]2,[[(IBS,[MXL]2)]1]2),[([CHB]1,[[MXL]1]1)]2)),([(IBS,[MXL]2)]2,[[MXL]1]2))` | 0.98, 0.62, 0.22, 0.03, 0.88, 0.93 | CHB 48%, IBS 38%, IBS+MXL 14% |
| -3.8 | 4 | `((((YRI,[[([CHB]1,[MXL]1)]1]1),[[IBS]1]1),(([CHB]2,[[IBS]1]2),[([CHB]1,[MXL]1)]2)),(([IBS]2,[MXL]2),[[([CHB]1,[MXL]1)]1]2))` | 0.41, 0.84, 0.81, 0.98, 0.05, 0.54 | CHB 59%, IBS 41% |
| -3.8 | 2 | `((((YRI,[([CHB]1,[MXL]1)]1),[[IBS]1]1),(([([CHB]1,[MXL]1)]2,[[[IBS]1]2]1),([CHB]2,[[[IBS]1]2]2))),([IBS]2,[MXL]2))` | 0.62, 0.78, 0.78, 0.99, 0.04, 0.41 | IBS 62%, CHB 38% |
| -3.9 | 5 | `((((YRI,[([CHB]1,[MXL]1)]1),[[[IBS]1]1]1),(([CHB]2,[[[IBS]1]1]2),[([CHB]1,[MXL]1)]2)),(([IBS]2,[MXL]2),[[IBS]1]2))` | 0.43, 0.98, 0.03, 0.30, 0.53, 0.81 | CHB 57%, IBS 43% |
| -4.5 | 4 | `((((YRI,[([MXL]1,[[CHB]1]1)]1),[[IBS]1]1),(([CHB]2,[[IBS]1]2),[([MXL]1,[[CHB]1]1)]2)),(([IBS]2,[MXL]2),[[CHB]1]2))` | 0.45, 0.89, 0.82, 0.97, 0.57, 0.03 | CHB 55%, IBS 45% |
| -5.4 | 5 | `((((YRI,[([CHB]1,[MXL]1)]1),[[IBS]1]1),(([CHB]2,[[IBS]1]2),[([CHB]1,[MXL]1)]2)),(([MXL]2,[[IBS]2]1),[[IBS]2]2))` | 0.44, 0.88, 0.87, 0.97, 0.03, 0.12 | CHB 56%, IBS 44% |
| -5.7 | 6 | `((((YRI,[([CHB]1,[MXL]1)]1),[[[IBS]1]1]1),(([([CHB]1,[MXL]1)]2,[IBS]2),([CHB]2,[[[IBS]1]1]2))),([MXL]2,[[IBS]1]2))` | 0.72, 0.99, 0.05, 0.93, 0.83, 0.43 | IBS 72%, CHB 28% |
| -6.2 | 7 | `((((YRI,[([CHB]1,[MXL]1)]1),[[IBS]1]1),(([CHB]2,[[IBS]1]2),[[([CHB]1,[MXL]1)]2]1)),(([IBS]2,[MXL]2),[[([CHB]1,[MXL]1)]2]2))` | 0.57, 0.85, 0.70, 0.99, 0.04, 0.77 | IBS 57%, CHB 43% |

Group 1 is `((((CHB,[IBS]1),[MXL]1),((YRI,[MXL]2),[IBS]2)),(([IBS]3,[MXL]3),[MXL]4))`.

**7 admixtures**: 386 candidates, 28 within 10 nats in 26 group(s); next graph -1.3, next group -1.3.

| Δ ELBO | group | graph | fractions | MXL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((((YRI,[([CHB]1,[[MXL]1]1)]1),[[IBS]1]1),(([CHB]2,[[IBS]1]2),[([CHB]1,[[MXL]1]1)]2)),[[[MXL]1]2]1),(([IBS]2,[MXL]2),[[[MXL]1]2]2))` | 0.85, 0.79, 0.98, 0.62, 0.43, 0.04, 0.09 | IBS 38%, CHB 35%, YRI+IBS+CHB+MXL 24%, IBS+MXL 2% |
| -1.3 | 2 | `((((YRI,[([CHB]1,[[MXL]1]1)]1),[[IBS]1]1),(([([CHB]1,[[MXL]1]1)]2,[([IBS]2,[MXL]2)]1),([CHB]2,[[IBS]1]2))),([([IBS]2,[MXL]2)]2,[[MXL]1]2))` | 0.88, 0.56, 0.99, 0.45, 0.31, 0.05, 0.85 | IBS 55%, CHB 31%, IBS+MXL 14% |
| -2.4 | 3 | `(((([(([CHB]1,[YRI]1),[[MXL]1]1)]1,[YRI]2),[[IBS]1]1),(([CHB]2,[[IBS]1]2),[(([CHB]1,[YRI]1),[[MXL]1]1)]2)),(([IBS]2,[MXL]2),[[MXL]1]2))` | 0.88, 0.92, 0.97, 0.58, 0.04, 0.99, 0.01 | YRI+CHB 56%, IBS 42%, IBS+MXL 3% |
| -2.5 | 4 | `((((([CHB]1,[[IBS]1]1),[[[IBS]1]2]1),[([CHB]2,[[MXL]1]1)]1),((YRI,[([CHB]2,[[MXL]1]1)]2),[[[IBS]1]2]2)),(([IBS]2,[MXL]2),[[MXL]1]2))` | 0.75, 0.99, 0.49, 0.40, 0.05, 0.74, 0.46 | IBS 51%, CHB 29%, IBS+MXL 20% |
| -2.5 | 5 | `((((([CHB]1,[[IBS]1]1),[[([CHB]2,[[MXL]1]1)]1]1),[([CHB]2,[[MXL]1]1)]2),((YRI,[[([CHB]2,[[MXL]1]1)]1]2),[[IBS]1]2)),(([IBS]2,[MXL]2),[[MXL]1]2))` | 0.80, 0.54, 0.98, 0.72, 0.09, 0.34, 0.07 | CHB 65%, IBS 28%, IBS+MXL 6% |
| -4.3 | 6 | `(((((YRI,[([CHB]1,[[MXL]1]1)]1),[[IBS]1]1),[[([CHB]1,[[MXL]1]1)]2]1),(([CHB]2,[[IBS]1]2),[[([CHB]1,[[MXL]1]1)]2]2)),(([IBS]2,[MXL]2),[[MXL]1]2))` | 0.78, 0.58, 0.99, 0.58, 0.08, 0.03, 0.76 | CHB 54%, IBS 42%, IBS+MXL 5% |
| -5.4 | 7 | `((((YRI,[([CHB]1,[[MXL]1]1)]1),[[(IBS,[[MXL]2]1)]1]1),(([CHB]2,[[(IBS,[[MXL]2]1)]1]2),[([CHB]1,[[MXL]1]1)]2)),(([(IBS,[[MXL]2]1)]2,[[MXL]2]2),[[MXL]1]2))` | 0.98, 0.56, 0.13, 0.03, 0.13, 0.88, 0.90 | CHB 49%, IBS 38%, IBS+MXL 13% |
| -5.6 | 4 | `((((([CHB]1,[[[IBS]1]1]1),[[IBS]1]2),[([CHB]2,[[MXL]1]1)]1),((YRI,[([CHB]2,[[MXL]1]1)]2),[[[IBS]1]1]2)),(([IBS]2,[MXL]2),[[MXL]1]2))` | 0.76, 0.99, 0.49, 0.42, 0.05, 0.75, 0.44 | IBS 51%, CHB 28%, IBS+MXL 20% |
| -5.9 | 8 | `((((YRI,[([CHB]1,[[MXL]1]1)]1),[[[IBS]1]1]1),(([CHB]2,[[[IBS]1]1]2),[([CHB]1,[[MXL]1]1)]2)),((([IBS]2,[MXL]2),[[IBS]1]2),[[MXL]1]2))` | 0.98, 0.65, 0.11, 0.03, 0.28, 0.43, 0.78 | CHB 58%, IBS 35%, IBS+MXL 7% |
| -6.5 | 9 | `((((YRI,[(([CHB]1,[[[MXL]1]1]1),[MXL]2)]1),[[IBS]1]1),(([CHB]2,[[IBS]1]2),[(([CHB]1,[[[MXL]1]1]1),[MXL]2)]2)),(([IBS]2,[[MXL]1]2),[[[MXL]1]1]2))` | 0.79, 0.74, 0.98, 0.46, 0.19, 0.22, 0.03 | CHB+MXL 54%, IBS 37%, CHB 7%, IBS+MXL 2% |
| -6.5 | 10 | `(((((YRI,[([CHB]1,[[MXL]1]1)]1),[[[IBS]1]1]1),(([CHB]2,[[[IBS]1]1]2),[([CHB]1,[[MXL]1]1)]2)),[[IBS]1]2),(([IBS]2,[MXL]2),[[MXL]1]2))` | 0.83, 0.98, 0.62, 0.08, 0.03, 0.69, 0.90 | CHB 57%, IBS 38%, IBS+MXL 5% |
| -6.5 | 11 | `((((YRI,[([CHB]1,[[MXL]1]1)]1),[[[IBS]1]1]1),(([CHB]2,[[[IBS]1]1]2),[([CHB]1,[[MXL]1]1)]2)),((([MXL]2,[[IBS]1]2),[IBS]2),[[MXL]1]2))` | 0.96, 0.68, 0.03, 0.02, 0.36, 0.43, 0.52 | CHB 66%, IBS 32%, IBS+MXL 2% |

Group 1 is `(((((CHB,[IBS]1),[MXL]1),(YRI,[IBS]2)),[MXL]2),(([IBS]3,[MXL]3),[MXL]4))`.

## pel_ibs: enumeration

**2 admixtures**: 2526 candidates, 1 within 10 nats in 1 group(s); next graph -114.4, next group -114.4.

| Δ ELBO | group | graph | fractions | PEL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((CHB,[[PEL]1]1),(YRI,[[PEL]1]2)),(IBS,[PEL]2))` | 0.43, 0.06 | CHB 54%, IBS 43%, YRI 3% |

Group 1 is `(((CHB,[PEL]1),(YRI,[PEL]2)),(IBS,[PEL]3))`.

## pel_ibs: from_tree

**0 admixtures**: 15 candidates, 1 within 10 nats in 1 group(s); next graph -254.6, next group -254.6.

| Δ ELBO | group | graph | fractions | PEL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((IBS,PEL),CHB),YRI)` |  | IBS 100% |

Group 1 is `(((IBS,PEL),CHB),YRI)`.

**1 admixtures**: 14 candidates, 1 within 10 nats in 1 group(s); next graph -170.2, next group -170.2.

| Δ ELBO | group | graph | fractions | PEL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((IBS,[PEL]1),CHB),(YRI,[PEL]2))` | 0.01 | IBS 99%, YRI 1% |

Group 1 is `(((IBS,PEL),CHB),YRI)`.

**2 admixtures**: 39 candidates, 1 within 10 nats in 1 group(s); next graph -37.2, next group -37.2.

| Δ ELBO | group | graph | fractions | PEL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((CHB,[[PEL]1]1),(IBS,[[PEL]1]2)),(YRI,[PEL]2))` | 0.03, 0.45 | CHB 53%, IBS 43%, YRI 3% |

Group 1 is `(((CHB,[PEL]1),(IBS,[PEL]2)),YRI)`.

**3 admixtures**: 78 candidates, 3 within 10 nats in 2 group(s); next graph -2.1, next group -5.5.

| Δ ELBO | group | graph | fractions | PEL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `((((IBS,[PEL]1),[[[PEL]2]1]1),(CHB,[[[PEL]2]1]2)),(YRI,[[PEL]2]2))` | 0.82, 0.04, 0.33 | CHB 53%, IBS+PEL 26%, IBS 18%, YRI 3% |
| -2.1 | 1 | `((((IBS,[[PEL]1]1),[[[PEL]1]2]1),(CHB,[[[PEL]1]2]2)),(YRI,[PEL]2))` | 0.03, 0.81, 0.32 | CHB 53%, IBS+PEL 25%, IBS 19%, YRI 3% |
| -5.5 | 2 | `((((IBS,[[PEL]1]1),[[PEL]2]1),(CHB,[[PEL]2]2)),(YRI,[[PEL]1]2))` | 0.22, 0.33, 0.15 | CHB 53%, IBS+PEL 26%, IBS 18%, YRI 3% |

Group 1 is `((((IBS,[PEL]1),[PEL]2),(CHB,[PEL]3)),YRI)`.

**4 admixtures**: 131 candidates, 1 within 10 nats in 1 group(s); next graph -21.1, next group -21.1.

| Δ ELBO | group | graph | fractions | PEL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `((((CHB,[[[PEL]1]1]1),[(IBS,[PEL]2)]1),([(IBS,[PEL]2)]2,[[[PEL]1]1]2)),(YRI,[[PEL]1]2))` | 0.80, 0.01, 0.36, 0.89 | CHB 51%, IBS+PEL 28%, IBS 20%, YRI 1% |

Group 1 is `((((CHB,[PEL]1),[(IBS,[PEL]2)]1),([(IBS,[PEL]2)]2,[PEL]3)),YRI)`.

**5 admixtures**: 194 candidates, 6 within 10 nats in 1 group(s); next graph -4.0, next group -12.7.

| Δ ELBO | group | graph | fractions | PEL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((YRI,[[PEL]1]1),[((CHB,[[[PEL]1]2]1),[(IBS,[PEL]2)]1)]1),(([(IBS,[PEL]2)]2,[[[PEL]1]2]2),[((CHB,[[[PEL]1]2]1),[(IBS,[PEL]2)]1)]2))` | 0.80, 0.01, 0.33, 0.83, 0.98 | CHB 53%, IBS+PEL 26%, IBS 20%, YRI 1% |
| -4.0 | 1 | `((((([YRI]1,[[[PEL]1]1]1),CHB),[(IBS,[PEL]2)]1),([(IBS,[PEL]2)]2,[[[PEL]1]1]2)),([YRI]2,[[PEL]1]2))` | 0.80, 0.01, 0.31, 0.78, 0.99 | YRI 55%, IBS+PEL 24%, IBS 20% |
| -5.1 | 1 | `(((((CHB,[[[PEL]1]1]1),[(IBS,[PEL]2)]1),[YRI]1),([(IBS,[PEL]2)]2,[[[PEL]1]1]2)),([YRI]2,[[PEL]1]2))` | 0.80, 0.04, 0.29, 0.86, 0.98 | CHB 55%, IBS+PEL 22%, IBS 20%, YRI 3% |
| -5.8 | 1 | `(((([CHB]1,[[([CHB]2,[PEL]1)]1]1),[(IBS,[PEL]2)]1),([(IBS,[PEL]2)]2,[[([CHB]2,[PEL]1)]1]2)),(YRI,[([CHB]2,[PEL]1)]2))` | 0.80, 0.61, 0.99, 0.01, 0.25 | CHB 80%, IBS 20% |
| -8.9 | 1 | `(((([CHB]1,[[[PEL]1]1]1),[(IBS,[PEL]2)]1),([(IBS,[PEL]2)]2,[[[PEL]1]1]2)),((YRI,[CHB]2),[[PEL]1]2))` | 0.80, 0.01, 0.32, 0.79, 1.00 | CHB 54%, IBS+PEL 25%, IBS 20%, YRI+CHB 1% |
| -10.0 | 1 | `(((([CHB]1,[[[PEL]1]1]1),[(IBS,[PEL]2)]1),([(IBS,[PEL]2)]2,[[[PEL]1]1]2)),(([CHB]2,[[PEL]1]2),YRI))` | 0.80, 0.01, 0.37, 0.92, 1.00 | CHB 51%, IBS+PEL 29%, IBS 20% |

Group 1 is `((((CHB,[PEL]1),[(IBS,[PEL]2)]1),([(IBS,[PEL]2)]2,[PEL]3)),YRI)`.

**6 admixtures**: 268 candidates, 12 within 10 nats in 9 group(s); next graph -0.3, next group -0.3.

| Δ ELBO | group | graph | fractions | PEL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((YRI,[[PEL]1]1),[([(CHB,[[[PEL]1]2]1)]1,[(IBS,[PEL]2)]1)]1),(([(CHB,[[[PEL]1]2]1)]2,[([(CHB,[[[PEL]1]2]1)]1,[(IBS,[PEL]2)]1)]2),([(IBS,[PEL]2)]2,[[[PEL]1]2]2)))` | 0.80, 0.01, 0.38, 0.96, 0.13, 0.96 | CHB 49%, IBS+PEL 30%, IBS 20%, YRI 1% |
| -0.3 | 2 | `(((([[(IBS,[PEL]1)]1]1,[[[PEL]2]1]1),[((CHB,[[[PEL]2]1]2),[(IBS,[PEL]1)]2)]1),[[(IBS,[PEL]1)]1]2),((YRI,[[PEL]2]2),[((CHB,[[[PEL]2]1]2),[(IBS,[PEL]1)]2)]2))` | 0.80, 0.01, 0.52, 0.87, 0.94, 0.73 | IBS+PEL 41%, CHB 38%, IBS 20%, YRI 1% |
| -0.7 | 3 | `(((YRI,[[[PEL]1]1]1),[((CHB,[[[PEL]1]2]1),[(IBS,[PEL]2)]1)]1),(([((CHB,[[[PEL]1]2]1),[(IBS,[PEL]2)]1)]2,[[[PEL]1]1]2),([(IBS,[PEL]2)]2,[[[PEL]1]2]2)))` | 0.80, 0.54, 0.03, 0.82, 0.84, 0.02 | IBS+CHB+PEL 42%, CHB 36%, IBS 20%, IBS+PEL 1%, YRI 1% |
| -2.2 | 4 | `(((YRI,[[[PEL]1]1]1),[((CHB,[[[[PEL]1]1]2]1),[(IBS,[PEL]2)]1)]1),(([((CHB,[[[[PEL]1]1]2]1),[(IBS,[PEL]2)]1)]2,[[PEL]1]2),([(IBS,[PEL]2)]2,[[[[PEL]1]1]2]2)))` | 0.80, 0.48, 0.68, 0.02, 0.29, 0.98 | CHB 38%, IBS+CHB+PEL 26%, IBS 20%, IBS+PEL 15%, YRI 1% |
| -4.4 | 5 | `(((YRI,[[PEL]1]1),[[((CHB,[[[PEL]1]2]1),[(IBS,[PEL]2)]1)]1]1),(([((CHB,[[[PEL]1]2]1),[(IBS,[PEL]2)]1)]2,[[((CHB,[[[PEL]1]2]1),[(IBS,[PEL]2)]1)]1]2),([(IBS,[PEL]2)]2,[[[PEL]1]2]2)))` | 0.80, 0.01, 0.35, 0.87, 0.10, 0.94 | CHB 51%, IBS+PEL 28%, IBS 20%, YRI 1% |
| -5.3 | 6 | `(((YRI,[[PEL]1]1),[(([CHB]1,[[[PEL]1]2]1),[(IBS,[PEL]2)]1)]1),(([(([CHB]1,[[[PEL]1]2]1),[(IBS,[PEL]2)]1)]2,[CHB]2),([(IBS,[PEL]2)]2,[[[PEL]1]2]2)))` | 0.80, 0.01, 0.33, 0.82, 1.00, 0.99 | CHB 53%, IBS+PEL 26%, IBS 20%, YRI 1% |
| -5.3 | 7 | `(((YRI,[[PEL]1]1),([((CHB,[[[PEL]1]2]1),[(IBS,[PEL]2)]1)]1,[[(IBS,[PEL]2)]2]1)),(([[(IBS,[PEL]2)]2]2,[[[PEL]1]2]2),[((CHB,[[[PEL]1]2]1),[(IBS,[PEL]2)]1)]2))` | 0.80, 0.01, 0.52, 0.80, 0.90, 0.77 | IBS+PEL 41%, CHB 38%, IBS 20%, YRI 1% |
| -5.9 | 2 | `(((([(IBS,[PEL]1)]1,[[[PEL]2]1]1),[((CHB,[[[PEL]2]1]2),[[(IBS,[PEL]1)]2]1)]1),[[(IBS,[PEL]1)]2]2),((YRI,[[PEL]2]2),[((CHB,[[[PEL]2]1]2),[[(IBS,[PEL]1)]2]1)]2))` | 0.80, 0.01, 0.52, 0.10, 0.19, 0.92 | IBS+PEL 41%, CHB 38%, IBS 20%, YRI 1% |
| -6.9 | 4 | `(((YRI,[[PEL]1]1),[((CHB,[[[[PEL]1]2]1]1),[(IBS,[PEL]2)]1)]1),(([((CHB,[[[[PEL]1]2]1]1),[(IBS,[PEL]2)]1)]2,[[[[PEL]1]2]1]2),([(IBS,[PEL]2)]2,[[[PEL]1]2]2)))` | 0.80, 0.01, 0.19, 0.81, 0.56, 0.98 | CHB 36%, IBS+CHB+PEL 28%, IBS 20%, IBS+PEL 15%, YRI 1% |
| -8.1 | 8 | `(((([(YRI,[[PEL]1]1)]1,[[[PEL]1]2]1),[(IBS,[PEL]2)]1),[((CHB,[[[PEL]1]2]2),[(IBS,[PEL]2)]2)]1),([((CHB,[[[PEL]1]2]2),[(IBS,[PEL]2)]2)]2,[(YRI,[[PEL]1]1)]2))` | 0.80, 0.01, 0.32, 0.87, 0.05, 0.58 | CHB 54%, YRI+PEL 25%, IBS 20%, YRI 1% |
| -9.3 | 6 | `(((([[[PEL]1]1]1,[[[PEL]1]2]1),[(IBS,[PEL]2)]1),[((CHB,[[[PEL]1]1]2),[(IBS,[PEL]2)]2)]1),((YRI,[[[PEL]1]2]2),[((CHB,[[[PEL]1]1]2),[(IBS,[PEL]2)]2)]2))` | 0.80, 0.04, 0.32, 0.84, 0.96, 0.32 | CHB 52%, PEL 27%, IBS 20%, YRI 1% |
| -9.7 | 9 | `(((([(IBS,[PEL]1)]1,[[[[PEL]2]1]1]1),[((CHB,[[[PEL]2]1]2),[(IBS,[PEL]1)]2)]1),[[[[PEL]2]1]1]2),((YRI,[[PEL]2]2),[((CHB,[[[PEL]2]1]2),[(IBS,[PEL]1)]2)]2))` | 0.80, 0.01, 0.34, 0.85, 0.92, 0.77 | CHB 52%, IBS+PEL 21%, IBS 20%, IBS+CHB+PEL 6%, YRI 1% |

Group 1 is `((((IBS,[PEL]1),[PEL]2),(CHB,[PEL]3)),YRI)`.

## pel_ibs: from_best

**3 admixtures**: 78 candidates, 1 within 10 nats in 1 group(s); next graph -35.2, next group -35.2.

| Δ ELBO | group | graph | fractions | PEL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `((((CHB,[IBS]1),[[PEL]1]1),(YRI,[[PEL]1]2)),([IBS]2,[PEL]2))` | 0.33, 0.02, 0.87 | IBS+CHB 65%, IBS 33%, YRI 2% |

Group 1 is `((((CHB,[IBS]1),[PEL]1),YRI),([IBS]2,[PEL]2))`.

**4 admixtures**: 134 candidates, 1 within 10 nats in 1 group(s); next graph -24.5, next group -24.5.

| Δ ELBO | group | graph | fractions | PEL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((([CHB]1,[IBS]1),[([CHB]2,[PEL]1)]1),(YRI,[([CHB]2,[PEL]1)]2)),([IBS]2,[PEL]2))` | 0.17, 0.39, 0.98, 0.01 | CHB 83%, IBS 17% |

Group 1 is `((((CHB,[IBS]1),[PEL]1),YRI),([IBS]2,[PEL]2))`.

**5 admixtures**: 195 candidates, 1 within 10 nats in 1 group(s); next graph -10.3, next group -10.3.

| Δ ELBO | group | graph | fractions | PEL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((([CHB]1,[[IBS]1]1),[([CHB]2,[PEL]1)]1),(YRI,[([CHB]2,[PEL]1)]2)),(([IBS]2,[PEL]2),[[IBS]1]2))` | 0.17, 0.98, 0.01, 0.85, 0.28 | CHB 83%, IBS 17% |

Group 1 is `((((CHB,[IBS]1),[PEL]1),YRI),(([IBS]2,[PEL]2),[IBS]3))`.

**6 admixtures**: 287 candidates, 18 within 10 nats in 11 group(s); next graph -0.1, next group -0.1.

| Δ ELBO | group | graph | fractions | PEL ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `((((YRI,[([CHB]1,[PEL]1)]1),[([IBS]1,[PEL]2)]1),(([CHB]2,[[IBS]2]1),[([CHB]1,[PEL]1)]2)),([([IBS]1,[PEL]2)]2,[[IBS]2]2))` | 0.35, 0.99, 0.02, 0.86, 0.87, 0.91 | CHB 65%, IBS 35% |
| -0.1 | 2 | `((((([CHB]1,[[IBS]1]1),[(YRI,[([CHB]2,[PEL]1)]1)]1),[([CHB]2,[PEL]1)]2),[(YRI,[([CHB]2,[PEL]1)]1)]2),(([IBS]2,[PEL]2),[[IBS]1]2))` | 0.28, 0.99, 0.02, 0.66, 0.72, 0.74 | CHB 72%, IBS 28% |
| -2.6 | 3 | `((((([CHB]1,[[IBS]1]1),[[[IBS]1]2]1),[([CHB]2,[PEL]1)]1),(YRI,[([CHB]2,[PEL]1)]2)),(([IBS]2,[PEL]2),[[[IBS]1]2]2))` | 0.16, 0.99, 0.01, 0.93, 0.90, 0.36 | CHB 84%, IBS 16% |
| -2.9 | 4 | `(((([(YRI,[([CHB]1,[PEL]1)]1)]1,[([CHB]1,[PEL]1)]2),([CHB]2,[[IBS]1]1)),[(YRI,[([CHB]1,[PEL]1)]1)]2),(([IBS]2,[PEL]2),[[IBS]1]2))` | 0.38, 0.99, 0.02, 0.69, 0.83, 0.80 | CHB 62%, IBS 38% |
| -3.2 | 5 | `(((([CHB]1,[[IBS]1]1),[(([CHB]2,[PEL]1),[[[IBS]1]2]1)]1),(YRI,[(([CHB]2,[PEL]1),[[[IBS]1]2]1)]2)),(([IBS]2,[PEL]2),[[[IBS]1]2]2))` | 0.29, 0.99, 0.15, 0.32, 0.42, 0.02 | CHB 71%, IBS 29% |
| -3.8 | 6 | `((((YRI,[([CHB]1,[PEL]1)]1),[[([CHB]1,[PEL]1)]2]1),(([CHB]2,[[IBS]1]1),[[([CHB]1,[PEL]1)]2]2)),(([IBS]2,[PEL]2),[[IBS]1]2))` | 0.37, 0.99, 0.59, 0.81, 0.98, 0.04 | CHB 63%, IBS 37% |
| -4.1 | 6 | `((((YRI,[([CHB]1,[PEL]1)]1),[[IBS]1]1),(([CHB]2,[[IBS]2]1),[([CHB]1,[PEL]1)]2)),(([PEL]2,[[IBS]1]2),[[IBS]2]2))` | 0.32, 0.99, 0.02, 0.40, 0.72, 0.99 | CHB 68%, IBS 32% |
| -4.3 | 7 | `((((([([IBS]1,[PEL]1)]1,[CHB]1),[[IBS]2]1),[([CHB]2,[PEL]2)]1),(YRI,[([CHB]2,[PEL]2)]2)),([([IBS]1,[PEL]1)]2,[[IBS]2]2))` | 0.23, 0.99, 0.02, 0.84, 0.32, 0.72 | CHB 77%, IBS 23% |
| -6.5 | 5 | `(((([CHB]1,[[[IBS]1]1]1),[(([CHB]2,[[[IBS]1]1]2),[PEL]1)]1),(YRI,[(([CHB]2,[[[IBS]1]1]2),[PEL]1)]2)),(([IBS]2,[PEL]2),[[IBS]1]2))` | 0.31, 0.99, 0.18, 0.39, 0.90, 0.02 | IBS+CHB 69%, IBS 31% |
| -7.3 | 8 | `((((([CHB]1,[[IBS]1]1),[([IBS]2,[PEL]1)]1),[([CHB]2,[PEL]2)]1),(YRI,[([CHB]2,[PEL]2)]2)),([([IBS]2,[PEL]1)]2,[[IBS]1]2))` | 0.48, 0.99, 0.02, 0.31, 0.74, 0.20 | CHB 52%, IBS 48% |
| -7.4 | 9 | `((((([[CHB]1]1,[[IBS]1]1),[([PEL]1,[[CHB]1]2)]1),(YRI,[([PEL]1,[[CHB]1]2)]2)),[CHB]2),(([IBS]2,[PEL]2),[[IBS]1]2))` | 0.54, 0.81, 0.75, 0.60, 0.99, 0.03 | IBS 54%, CHB 46% |
| -8.0 | 6 | `(((([CHB]1,[[IBS]1]1),[(([([IBS]2,[PEL]1)]1,[CHB]2),[PEL]2)]1),(YRI,[(([([IBS]2,[PEL]1)]1,[CHB]2),[PEL]2)]2)),([([IBS]2,[PEL]1)]2,[[IBS]1]2))` | 0.29, 0.99, 0.22, 0.57, 0.96, 0.02 | IBS+CHB+PEL 71%, IBS 29% |

Group 1 is `((((CHB,[IBS]1),[PEL]1),(YRI,[([IBS]2,[PEL]2)]1)),([([IBS]2,[PEL]2)]2,[IBS]3))`.

## pur_ibs: enumeration

**2 admixtures**: 2526 candidates, 1 within 10 nats in 1 group(s); next graph -43.5, next group -605.2.

| Δ ELBO | group | graph | fractions | PUR ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((CHB,[[PUR]1]1),(YRI,[[PUR]1]2)),(IBS,[PUR]2))` | 0.77, 0.58 | IBS 77%, YRI 13%, CHB 10% |

Group 1 is `(((CHB,[PUR]1),(YRI,[PUR]2)),(IBS,[PUR]3))`.

## pur_ibs: from_tree

**0 admixtures**: 15 candidates, 1 within 10 nats in 1 group(s); next graph -108.5, next group -108.5.

| Δ ELBO | group | graph | fractions | PUR ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((IBS,PUR),YRI),CHB)` |  | IBS 100% |

Group 1 is `(((IBS,PUR),YRI),CHB)`.

**1 admixtures**: 14 candidates, 1 within 10 nats in 1 group(s); next graph -447.3, next group -447.3.

| Δ ELBO | group | graph | fractions | PUR ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((IBS,[PUR]1),(YRI,[PUR]2)),CHB)` | 0.09 | IBS 91%, YRI 9% |

Group 1 is `(((IBS,[PUR]1),(YRI,[PUR]2)),CHB)`.

**2 admixtures**: 36 candidates, 1 within 10 nats in 1 group(s); next graph -67.7, next group -67.7.

| Δ ELBO | group | graph | fractions | PUR ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((YRI,[PUR]1),[(IBS,[PUR]2)]1),(CHB,[(IBS,[PUR]2)]2))` | 0.12, 0.14 | IBS 88%, YRI 12% |

Group 1 is `(((YRI,[PUR]1),[(IBS,[PUR]2)]1),(CHB,[(IBS,[PUR]2)]2))`.

**3 admixtures**: 74 candidates, 1 within 10 nats in 1 group(s); next graph -31.9, next group -31.9.

| Δ ELBO | group | graph | fractions | PUR ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `((((YRI,[[PUR]1]1),[(IBS,[[PUR]1]2)]1),[PUR]2),(CHB,[(IBS,[[PUR]1]2)]2))` | 0.77, 0.12, 0.15 | IBS 68%, YRI+IBS+PUR 23%, YRI 9% |

Group 1 is `((((YRI,[PUR]1),[(IBS,[PUR]2)]1),[PUR]3),(CHB,[(IBS,[PUR]2)]2))`.

**4 admixtures**: 123 candidates, 3 within 10 nats in 1 group(s); next graph -0.8, next group -42.6.

| Δ ELBO | group | graph | fractions | PUR ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((([YRI]1,[[PUR]1]1),[(IBS,[[PUR]1]2)]1),[PUR]2),(([(IBS,[[PUR]1]2)]2,[YRI]2),CHB))` | 0.77, 0.12, 0.14, 0.99 | IBS 68%, YRI+IBS+PUR 23%, YRI 10% |
| -0.8 | 1 | `(((([YRI]1,[[PUR]1]1),[((IBS,[YRI]2),[[PUR]1]2)]1),[PUR]2),(CHB,[((IBS,[YRI]2),[[PUR]1]2)]2))` | 0.77, 0.12, 1.00, 0.15 | YRI+IBS 68%, YRI+IBS+PUR 23%, YRI 9% |
| -4.2 | 1 | `(((([YRI]1,[[PUR]1]1),[(IBS,[[PUR]1]2)]1),[PUR]2),((CHB,[(IBS,[[PUR]1]2)]2),[YRI]2))` | 0.77, 0.13, 0.13, 0.99 | IBS 67%, YRI+IBS+PUR 23%, YRI 10% |

Group 1 is `((((YRI,[PUR]1),[(IBS,[PUR]2)]1),[PUR]3),(CHB,[(IBS,[PUR]2)]2))`.

**5 admixtures**: 193 candidates, 4 within 10 nats in 3 group(s); next graph -1.8, next group -1.8.

| Δ ELBO | group | graph | fractions | PUR ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((([YRI]1,[[PUR]1]1),[(([IBS]1,[[PUR]1]2),[IBS]2)]1),[PUR]2),(([(([IBS]1,[[PUR]1]2),[IBS]2)]2,[YRI]2),CHB))` | 0.78, 0.12, 0.99, 0.90, 0.15 | IBS 68%, YRI+IBS+PUR 22%, YRI 10% |
| -1.8 | 2 | `(((([YRI]1,[[[PUR]1]1]1),[((IBS,[[[PUR]1]1]2),[[PUR]1]2)]1),[PUR]2),(([((IBS,[[[PUR]1]1]2),[[PUR]1]2)]2,[YRI]2),CHB))` | 0.78, 0.99, 0.57, 0.22, 0.15 | IBS 34%, IBS+PUR 34%, YRI+IBS+PUR 22%, YRI 10% |
| -7.2 | 3 | `(((([(IBS,[[[PUR]1]1]1)]1,[[PUR]1]2),([YRI]1,[[[PUR]1]1]2)),[PUR]2),(([(IBS,[[[PUR]1]1]1)]2,[YRI]2),CHB))` | 0.79, 0.99, 0.76, 0.18, 0.17 | IBS 49%, YRI+IBS+PUR 21%, IBS+PUR 19%, YRI 11% |
| -7.5 | 2 | `(((([YRI]1,[[PUR]1]1),[((IBS,[[PUR]2]1),[[PUR]1]2)]1),[[PUR]2]2),(([((IBS,[[PUR]2]1),[[PUR]1]2)]2,[YRI]2),CHB))` | 0.45, 0.22, 0.99, 0.39, 0.15 | IBS+PUR 35%, IBS 34%, YRI+IBS+PUR 22%, YRI 10% |

Group 1 is `((((YRI,[PUR]1),[(([IBS]1,[PUR]2),[IBS]2)]1),[PUR]3),(CHB,[(([IBS]1,[PUR]2),[IBS]2)]2))`.

**6 admixtures**: 270 candidates, 3 within 10 nats in 2 group(s); next graph -1.5, next group -1.5.

| Δ ELBO | group | graph | fractions | PUR ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `(((([[(PUR,[YRI]1)]1]1,[[YRI]2]1),[(([IBS]1,[[(PUR,[YRI]1)]1]2),[IBS]2)]1),[(PUR,[YRI]1)]2),(([(([IBS]1,[[(PUR,[YRI]1)]1]2),[IBS]2)]2,[[YRI]2]2),CHB))` | 0.90, 1.00, 0.99, 0.78, 0.13, 0.14 | YRI 100% |
| -1.5 | 2 | `(((([YRI]1,[[PUR]1]1),[((([IBS]1,[[PUR]1]2),[IBS]2),[[PUR]2]1)]1),[[PUR]2]2),(([((([IBS]1,[[PUR]1]2),[IBS]2),[[PUR]2]1)]2,[YRI]2),CHB))` | 0.38, 0.27, 0.99, 0.92, 0.32, 0.15 | IBS+PUR 43%, IBS 27%, YRI+IBS+PUR 20%, YRI 10% |
| -4.4 | 1 | `(((([[PUR]1]1,[[YRI]1]1),[((([YRI]2,[[PUR]1]2),[IBS]1),[IBS]2)]1),[PUR]2),(([((([YRI]2,[[PUR]1]2),[IBS]1),[IBS]2)]2,[[YRI]1]2),CHB))` | 0.78, 0.12, 0.90, 1.00, 0.99, 0.15 | YRI 78%, YRI+IBS+PUR 22% |

Group 1 is `((((YRI,[PUR]1),[(([IBS]1,[PUR]2),[IBS]2)]1),[PUR]3),(CHB,[(([IBS]1,[PUR]2),[IBS]2)]2))`.

## pur_ibs: from_best

**3 admixtures**: 78 candidates, 6 within 10 nats in 3 group(s); next graph -7.5, next group -7.5.

| Δ ELBO | group | graph | fractions | PUR ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `((((YRI,[PUR]1),[[[PUR]2]1]1),(CHB,[[[PUR]2]1]2)),(IBS,[[PUR]2]2))` | 0.95, 0.80, 0.48 | IBS 76%, CHB 10%, YRI+PUR 9%, YRI 5% |
| -7.5 | 2 | `((((YRI,[[[PUR]1]1]1),[PUR]2),(CHB,[[[PUR]1]1]2)),(IBS,[[PUR]1]2))` | 0.91, 0.84, 0.34 | IBS 76%, CHB 10%, YRI+PUR 9%, YRI 5% |
| -7.7 | 3 | `(((CHB,[[[PUR]1]1]1),(YRI,[[[PUR]1]1]2)),((IBS,[[PUR]1]2),[PUR]2))` | 0.63, 0.64, 0.57 | IBS 40%, IBS+PUR 37%, YRI 13%, CHB 10% |
| -7.8 | 2 | `((((YRI,[[PUR]1]1),[[PUR]2]1),(CHB,[[PUR]2]2)),(IBS,[[PUR]1]2))` | 0.81, 0.47, 0.94 | IBS 76%, CHB 10%, YRI+PUR 9%, YRI 5% |
| -8.1 | 3 | `(((CHB,[[[PUR]1]1]1),(YRI,[[[PUR]1]1]2)),((IBS,[PUR]2),[[PUR]1]2))` | 0.57, 0.60, 0.57 | IBS 43%, IBS+PUR 34%, YRI 13%, CHB 10% |
| -9.2 | 3 | `(((CHB,[[PUR]1]1),(YRI,[[[PUR]1]2]1)),((IBS,[PUR]2),[[[PUR]1]2]2))` | 0.40, 0.84, 0.26 | IBS 40%, IBS+PUR 37%, YRI 13%, CHB 10% |

Group 1 is `(((CHB,[PUR]1),(YRI,[PUR]2)),(IBS,[PUR]3))`.

**4 admixtures**: 131 candidates, 1 within 10 nats in 1 group(s); next graph -34.9, next group -34.9.

| Δ ELBO | group | graph | fractions | PUR ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `((((YRI,[PUR]1),[[([IBS]1,[PUR]2)]1]1),(CHB,[[([IBS]1,[PUR]2)]1]2)),([([IBS]1,[PUR]2)]2,[IBS]2))` | 0.94, 0.51, 0.66, 0.46 | IBS 94%, YRI 6% |

Group 1 is `((((YRI,[PUR]1),[([IBS]1,[PUR]2)]1),(CHB,[([IBS]1,[PUR]2)]2)),([([IBS]1,[PUR]2)]3,[IBS]2))`.

**5 admixtures**: 187 candidates, 2 within 10 nats in 2 group(s); next graph -6.2, next group -6.2.

| Δ ELBO | group | graph | fractions | PUR ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `((((CHB,[[([IBS]1,[PUR]1)]1]1),[[IBS]2]1),((YRI,[PUR]2),[[([IBS]1,[PUR]1)]1]2)),([([IBS]1,[PUR]1)]2,[[IBS]2]2))` | 0.95, 0.82, 0.70, 0.34, 0.90 | IBS 95%, YRI 5% |
| -6.2 | 2 | `((((YRI,[[PUR]1]1),[[([(IBS,[PUR]2)]1,[[PUR]1]2)]1]1),(CHB,[[([(IBS,[PUR]2)]1,[[PUR]1]2)]1]2)),([(IBS,[PUR]2)]2,[([(IBS,[PUR]2)]1,[[PUR]1]2)]2))` | 0.58, 0.90, 0.61, 0.52, 0.46 | IBS+PUR 52%, IBS 42%, YRI 6% |

Group 1 is `((((CHB,[([IBS]1,[PUR]1)]1),[IBS]2),((YRI,[PUR]2),[([IBS]1,[PUR]1)]2)),([([IBS]1,[PUR]1)]3,[IBS]3))`.

**6 admixtures**: 274 candidates, 3 within 10 nats in 3 group(s); next graph -8.1, next group -8.1.

| Δ ELBO | group | graph | fractions | PUR ancestry by sister lineage |
|---:|---:|---|---|---|
| +0.0 | 1 | `((((CHB,[[([IBS]1,[PUR]1)]1]1),([[IBS]2]1,[[PUR]2]1)),((YRI,[[PUR]2]2),[[([IBS]1,[PUR]1)]1]2)),([([IBS]1,[PUR]1)]2,[[IBS]2]2))` | 0.85, 0.86, 0.75, 0.44, 0.84, 0.37 | IBS 94%, YRI 6% |
| -8.1 | 2 | `(((((YRI,[[PUR]1]1),[[PUR]1]2),[[([IBS]1,[PUR]2)]1]1),((CHB,[[([IBS]1,[PUR]2)]1]2),[[IBS]2]1)),([([IBS]1,[PUR]2)]2,[[IBS]2]2))` | 0.95, 0.81, 0.70, 0.37, 0.90, 0.36 | IBS 95%, YRI 3%, YRI+PUR 2% |
| -8.8 | 3 | `(((((YRI,[PUR]1),[[([PUR]2,[[IBS]1]1)]1]1),[[IBS]1]2),((CHB,[[([PUR]2,[[IBS]1]1)]1]2),[[IBS]2]1)),([([PUR]2,[[IBS]1]1)]2,[[IBS]2]2))` | 0.95, 0.79, 0.90, 0.98, 0.70, 0.35 | IBS 95%, YRI 5% |

Group 1 is `((((CHB,[([IBS]1,[PUR]1)]1),([IBS]2,[PUR]2)),((YRI,[PUR]3),[([IBS]1,[PUR]1)]2)),([([IBS]1,[PUR]1)]3,[IBS]3))`.

## The selected graphs across datasets

The admixed population of each dataset is called X.  `same graph`: identical keys; `same group`: identical after the reduction above.

| search | same graph | same group | groups |
|---|---|---|---|
| enumeration | yes | yes | mxl_ibs: `(((CHB,[X]1),(YRI,[X]2)),(IBS,[X]3))`; admixed leaves (sources) {'X': 3}<br>pel_ibs: `(((CHB,[X]1),(YRI,[X]2)),(IBS,[X]3))`; admixed leaves (sources) {'X': 3}<br>pur_ibs: `(((CHB,[X]1),(YRI,[X]2)),(IBS,[X]3))`; admixed leaves (sources) {'X': 3} |
| from_tree | no | no | mxl_ibs: `(((([IBS]1,[X]1),[(CHB,[X]2)]1),[X]3),((YRI,[IBS]2),[(CHB,[X]2)]2))`; admixed leaves (sources) {'IBS': 2, 'X': 3}<br>pel_ibs: `((((CHB,[X]1),[(IBS,[X]2)]1),([(IBS,[X]2)]2,[X]3)),YRI)`; admixed leaves (sources) {'X': 3}<br>pur_ibs: `((((YRI,[X]1),[(([IBS]1,[X]2),[IBS]2)]1),[X]3),(CHB,[(([IBS]1,[X]2),[IBS]2)]2))`; admixed leaves (sources) {'IBS': 2, 'X': 3} |
| from_best | no | no | mxl_ibs: `((((CHB,[IBS]1),[X]1),((YRI,[X]2),[IBS]2)),(([IBS]3,[X]3),[X]4))`; admixed leaves (sources) {'IBS': 3, 'X': 4}<br>pel_ibs: `((((CHB,[IBS]1),[X]1),YRI),(([IBS]2,[X]2),[IBS]3))`; admixed leaves (sources) {'IBS': 3, 'X': 2}<br>pur_ibs: `((((CHB,[([IBS]1,[X]1)]1),[IBS]2),((YRI,[X]2),[([IBS]1,[X]1)]2)),([([IBS]1,[X]1)]3,[IBS]3))`; admixed leaves (sources) {'IBS': 3, 'X': 2} |
