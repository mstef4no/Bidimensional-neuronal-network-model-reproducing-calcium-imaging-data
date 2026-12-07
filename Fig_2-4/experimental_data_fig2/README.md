# Experimental data of Fig 2

Calcium imaging recordings of primary neuronal cultures from 3xTg-AD and wild-type (WT) mice, grouped in four DIV ranges (62 WT and 55 AD recordings). Every file is tab-separated text. Lines starting with `#` describe the content, and the first line after them is the header.

## Panels A–D: one value per recording

`Fig2A-D_WT_recordings.txt` and `Fig2A-D_AD_recordings.txt` contain one row per recording, with the values plotted in the box plots of Fig 2A–D.

| Column | Content |
| --- | --- |
| `rec` | Recording number, also used in the files of pairwise correlations |
| `culture` | Culture batch |
| `DIV_group` | DIV range of Fig 2 (7–10, 11–15, 16–20, 21–25) |
| `n_cells` | Number of cells (centroids) |
| `burst_freq_per_cell` | Burst frequency per cell (events/min), mean over cells (Fig 2A) |
| `network_event_freq` | Network event frequency (events/min) (Fig 2B) |
| `ON_phase_duration` | ON-phase duration (s), mean over the cells with at least 3 complete events; NaN when fewer than 10 such cells are available (Fig 2C) |
| `mean_r` | Mean Pearson correlation coefficient of the calcium traces over all cell pairs (Fig 2D) |

Recordings per DIV range (WT/AD): 8/12, 36/18, 15/15 and 3/10. For the ON-phase duration the numbers are 8/12, 33/16, 15/15 and 3/10.

The statistics of Fig 2 are reproduced by comparing WT and AD in each DIV range with a two-sided Wilcoxon rank-sum test (e.g. `scipy.stats.mannwhitneyu(wt, ad, alternative="two-sided")`). The Bonferroni-corrected values are p_B = min(1, 4p).

## Panels E–H: pairwise correlation coefficients

`Fig2E-H_WT_histograms.txt` and `Fig2E-H_AD_histograms.txt` contain the histograms plotted in Fig 2E–H. They pool all cell pairs of all recordings of each DIV range, with bins of width 0.02 from −0.75 to 1.

| Column | Content |
| --- | --- |
| `bin_left`, `bin_right`, `bin_center` | Bin limits and center |
| `count_DIV<range>` | Number of pairs in the bin |
| `norm_DIV<range>` | Count normalized to the peak, as plotted in Fig 2E–H |

`Fig2E-H_<WT|AD>_DIV<range>_pairwise_r.txt.gz` contain the correlation coefficient of every pair of cells (gzip-compressed, 6 decimals), one file per genotype and DIV range.

| Column | Content |
| --- | --- |
| `rec` | Recording number, as in `Fig2A-D_<WT|AD>_recordings.txt` |
| `r` | Pearson correlation coefficient |

Histogramming these values with the bins above gives exactly the counts of the histogram files. A few pairs (at most 0.01%) have r < −0.75 and fall outside the range of the histograms. The mean of the coefficients of each recording gives `mean_r`.

The files can be read, for example, with
```python
import pandas as pd
rec = pd.read_csv("Fig2A-D_WT_recordings.txt", sep="\t", comment="#")
r = pd.read_csv("Fig2E-H_WT_DIV7-10_pairwise_r.txt.gz", sep="\t", comment="#")
```

The analysis methods (event detection, network events, ON phase, correlation) are described in Materials and Methods of the paper.
