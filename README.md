# OSD-157: how human blood cells respond to radiation, and what that has to do with Parkinson's disease

Arthur Pelozo, April 2026

Human blood cells from five donors were irradiated with 0, 0.5, 2, 5 and 8 Gy and read 48 hours later on Agilent whole-genome microarrays (NASA Open Science Data Repository, [OSD-157](https://osdr.nasa.gov/bio/repo/data/studies/OSD-157), 25 samples). This study asks which cellular systems change with dose, which of those changes touch biology linked to neurodegeneration, and how far the answer depends on the method or on a single donor.

The full text is in [SHORT_ARTICLE_IMRAD_PD2.md](SHORT_ARTICLE_IMRAD_PD2.md).

## Main results

- **The response is broad.** Of 236 modules tested, 75 change with dose by GSVA, 63 by FGSEA and 32 by CAMERA (FDR < 0.05). Twenty-eight are significant in all three.
- **Two directions.** Modules of stress, cell death, inflammation and antigen presentation rise with dose. Modules of ribosome assembly, mitochondrial DNA replication and repair by end joining fall.
- **The link to Parkinson's disease is selective.** The module of familial Parkinson's genes rises (slope 0.045 per Gy, FDR 0.011). The broad Parkinson's module does not, and the risk score without mitophagy genes shows a trend only (0.041 per Gy, p = 0.074).
- **The methods agree.** GSVA slopes and FGSEA scores correlate at 0.91 across all modules, and the strongest modules keep their direction when any one donor is left out.

| Module | Slope per Gy | FDR |
|---|---|---|
| Integrated stress response, death factors | +0.084 | 0.002 |
| Antigen presentation | +0.064 | 0.002 |
| Familial Parkinson's genes | +0.045 | 0.011 |
| Repair by non-homologous end joining | −0.082 | 0.004 |
| Mitochondrial DNA replication | −0.091 | 0.002 |
| Cytosolic ribosome assembly | −0.107 | 0.001 |

## What it does not show

Blood is not brain tissue, five donors are few, and gene sets overlap, so the tests are not independent. The study says nothing about diagnosis or about any person's risk.

## Method

1. **Preprocessing:** normexp background correction, log2, quantile normalization, probes collapsed to genes.
2. **Dose model:** limma, `expression ~ dose + donor`, with array weights and correlation within donors.
3. **Modules:** GSVA, FGSEA and CAMERA, because each answers a different question.
4. **Robustness:** agreement between methods and leave one donor out.

## What is in this repository

| File | Content |
|---|---|
| `SHORT_ARTICLE_IMRAD_PD2.md` | The article of April 2026, with methods, results and limits |
| `Legacy_files/` | The first analysis, of December 2025: R code, research log and report |

The scripts and result tables of the April 2026 analysis are not in the repository yet.
