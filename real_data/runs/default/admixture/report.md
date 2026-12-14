# ADMIXTURE on the datasets of the real study

ADMIXTURE 1.3.0 on each dataset's four populations and the markers of its SNP covariance.  Unsupervised: K = [2, 3, 4], 1 seed(s) each; the seed with the highest log-likelihood is shown.  Supervised: K = 3 with the three reference populations fixed.  A component is named after the reference populations that are mostly made of it ("other" if none is).  Entries: mean over the individuals of a population (SD between individuals).

## mxl_ibs: YRI, IBS, CHB, MXL

382 individuals, 319314 markers.

**unsupervised K = 2: log-likelihood -109210585**

| population | YRI | IBS+CHB |
|---|---:|---:|
| YRI | 1.000 (0.001) | 0.000 (0.001) |
| IBS | 0.113 (0.012) | 0.887 (0.012) |
| CHB | 0.000 (0.000) | 1.000 (0.000) |
| MXL | 0.085 (0.034) | 0.915 (0.034) |

**unsupervised K = 3: log-likelihood -105824221**

| population | YRI | IBS | CHB |
|---|---:|---:|---:|
| YRI | 1.000 (0.002) | 0.000 (0.002) | 0.000 (0.000) |
| IBS | 0.005 (0.009) | 0.995 (0.010) | 0.001 (0.003) |
| CHB | 0.000 (0.000) | 0.001 (0.003) | 0.999 (0.003) |
| MXL | 0.029 (0.019) | 0.628 (0.128) | 0.343 (0.134) |

**unsupervised K = 4: log-likelihood -104967063**

| population | YRI | IBS | CHB | other |
|---|---:|---:|---:|---:|
| YRI | 1.000 (0.002) | 0.000 (0.002) | 0.000 (0.000) | 0.000 (0.000) |
| IBS | 0.004 (0.009) | 0.995 (0.010) | 0.001 (0.002) | 0.000 (0.002) |
| CHB | 0.000 (0.000) | 0.000 (0.003) | 0.999 (0.004) | 0.000 (0.001) |
| MXL | 0.021 (0.019) | 0.395 (0.218) | 0.004 (0.013) | 0.580 (0.228) |

**supervised K = 3**

| population | YRI | IBS | CHB |
|---|---:|---:|---:|
| YRI | 1.000 (0.000) | 0.000 (0.000) | 0.000 (0.000) |
| IBS | 0.000 (0.000) | 1.000 (0.000) | 0.000 (0.000) |
| CHB | 0.000 (0.000) | 0.000 (0.000) | 1.000 (0.000) |
| MXL | 0.027 (0.019) | 0.631 (0.129) | 0.342 (0.134) |

## pel_ibs: YRI, IBS, CHB, PEL

403 individuals, 314782 markers.

**unsupervised K = 2: log-likelihood -113640220**

| population | YRI | IBS+CHB |
|---|---:|---:|
| YRI | 1.000 (0.001) | 0.000 (0.001) |
| IBS | 0.187 (0.011) | 0.813 (0.011) |
| CHB | 0.000 (0.000) | 1.000 (0.000) |
| PEL | 0.039 (0.064) | 0.961 (0.064) |

**unsupervised K = 3: log-likelihood -110450453**

| population | YRI | IBS | CHB |
|---|---:|---:|---:|
| YRI | 1.000 (0.002) | 0.000 (0.002) | 0.000 (0.000) |
| IBS | 0.007 (0.011) | 0.993 (0.011) | 0.001 (0.002) |
| CHB | 0.000 (0.000) | 0.000 (0.003) | 1.000 (0.003) |
| PEL | 0.019 (0.053) | 0.275 (0.117) | 0.706 (0.135) |

**unsupervised K = 4: log-likelihood -108375508**

| population | YRI | IBS | CHB | other |
|---|---:|---:|---:|---:|
| YRI | 1.000 (0.002) | 0.000 (0.002) | 0.000 (0.000) | 0.000 (0.000) |
| IBS | 0.004 (0.009) | 0.995 (0.010) | 0.001 (0.002) | 0.000 (0.002) |
| CHB | 0.000 (0.000) | 0.000 (0.003) | 0.999 (0.004) | 0.000 (0.002) |
| PEL | 0.024 (0.059) | 0.160 (0.130) | 0.011 (0.044) | 0.805 (0.162) |

**supervised K = 3**

| population | YRI | IBS | CHB |
|---|---:|---:|---:|
| YRI | 1.000 (0.000) | 0.000 (0.000) | 0.000 (0.000) |
| IBS | 0.000 (0.000) | 1.000 (0.000) | 0.000 (0.000) |
| CHB | 0.000 (0.000) | 0.000 (0.000) | 1.000 (0.000) |
| PEL | 0.018 (0.052) | 0.273 (0.118) | 0.709 (0.136) |

## pur_ibs: YRI, IBS, CHB, PUR

422 individuals, 323375 markers.

**unsupervised K = 2: log-likelihood -122431388**

| population | YRI | IBS+CHB |
|---|---:|---:|
| YRI | 1.000 (0.001) | 0.000 (0.001) |
| IBS | 0.063 (0.013) | 0.937 (0.013) |
| CHB | 0.000 (0.000) | 1.000 (0.000) |
| PUR | 0.182 (0.094) | 0.818 (0.094) |

**unsupervised K = 3: log-likelihood -118608891**

| population | YRI | IBS | CHB |
|---|---:|---:|---:|
| YRI | 1.000 (0.002) | 0.000 (0.002) | 0.000 (0.000) |
| IBS | 0.004 (0.008) | 0.995 (0.010) | 0.001 (0.003) |
| CHB | 0.000 (0.000) | 0.000 (0.003) | 0.999 (0.003) |
| PUR | 0.131 (0.100) | 0.783 (0.101) | 0.086 (0.024) |

**unsupervised K = 4: log-likelihood -118283763**

| population | YRI | IBS | CHB | other |
|---|---:|---:|---:|---:|
| YRI | 1.000 (0.002) | 0.000 (0.002) | 0.000 (0.000) | 0.000 (0.000) |
| IBS | 0.003 (0.008) | 0.991 (0.018) | 0.001 (0.002) | 0.005 (0.013) |
| CHB | 0.000 (0.000) | 0.000 (0.003) | 0.999 (0.003) | 0.000 (0.000) |
| PUR | 0.072 (0.104) | 0.223 (0.158) | 0.011 (0.011) | 0.693 (0.166) |

**supervised K = 3**

| population | YRI | IBS | CHB |
|---|---:|---:|---:|
| YRI | 1.000 (0.000) | 0.000 (0.000) | 0.000 (0.000) |
| IBS | 0.000 (0.000) | 1.000 (0.000) | 0.000 (0.000) |
| CHB | 0.000 (0.000) | 0.000 (0.000) | 1.000 (0.000) |
| PUR | 0.128 (0.100) | 0.787 (0.101) | 0.085 (0.024) |

