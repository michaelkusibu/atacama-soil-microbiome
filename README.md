# Soil microbial richness in the Atacama Desert

**Michael Mba Kusibu** · Environmental bioinformatics · Python 3.12 · QIIME 2 data

Do sites with higher soil relative humidity have more microbial sequence features at the same sequencing depth?

Across 15 sites, the association was positive (Spearman ρ = 0.41 at 150 reads). The result depended on which samples qualified for the comparison. In Yungay, the association stayed positive at all four read thresholds. In Baquedano, it changed sign at the highest threshold.

![Site means for Baquedano and Yungay. The five Baquedano sites span a narrower humidity range than the ten Yungay sites.](results/richness.png)

## How much does sequencing depth matter?

| Reads per sample | Samples | Sites | Pooled ρ | Baquedano ρ | Yungay ρ |
|---:|---:|---:|---:|---:|---:|
| 100 | 46 | 16 | 0.41 | 0.26 | 0.55 |
| **150** | **45** | **15** | **0.41** | **0.30** | **0.50** |
| 200 | 41 | 15 | 0.32 | 0.30 | 0.52 |
| 250 | 39 | 15 | 0.26 | −0.10 | 0.47 |

The five Baquedano sites retained at 150 reads all had average soil relative humidity above 69%. Yungay included sites as low as 17%. This difference in coverage makes the two correlations difficult to compare directly. Even within Yungay, two sites near 100% humidity differed by about 3.5 expected features per sample.

## From feature counts to site means

1. **Match samples.** The QIIME 2 teaching table contains 401 features and 61 samples. All 61 IDs matched the metadata. Fourteen additional metadata records had no column in the table.
2. **Check coverage.** At 150 reads, 13 samples fell below the cutoff and three more lacked humidity measurements. The remaining 45 samples represented 15 sites. The 150-read comparison keeps nearly as many samples as 100 while increasing the number of reads examined.
3. **Standardize richness.** For a feature with *k* reads among *N*, its probability of appearing in a draw of *d* reads without replacement is 1 − C(N−k, d) / C(N, d). Summing these probabilities gives expected richness without random subsampling.
4. **Compare sites.** Average expected richness within each site, then correlate the ranks of site means and soil relative humidity. Each site gets equal weight because samples from the same site share a humidity measurement.

### Interpretation

These estimates describe features detected in a shallow teaching dataset. They cannot establish species counts, microbial activity or a causal effect of humidity. Soil relative humidity differs from volumetric soil water content. Raising the cutoff changes both the draw size and the samples represented. Elevation and soil chemistry may also contribute to the pattern.

## Explore the outputs

- [Sample audit](results/samples.csv) lists read totals, observed and expected features, and inclusion decisions.
- [Site estimates](results/sites.csv) gives relative humidity in percent, sample count (`size`) and mean expected richness (`mean`).
- [Sensitivity analysis](results/sensitivity.csv) contains all twelve comparisons.

## Reproduce the analysis

Run from the repository root in a clean Python 3.12 environment.

```bash
python -m pip install -r requirements.txt
python -m unittest -v
python analysis.py
```

The [script](analysis.py) reads the archived BIOM matrix directly. No QIIME 2 installation or additional data download is required. GitHub Actions checks input hashes, runs the tests and compares regenerated CSVs against the committed tables.

## Data provenance

This is a secondary analysis of public QIIME 2 tutorial data from the Atacama Desert in Chile. The original investigators collected the samples. The archived table already contains DADA2 output. Analysis begins with feature counts.

| Local snapshot | Original download |
| --- | --- |
| [soil.qza](data/soil.qza) | [QIIME 2 Atacama feature table](https://docs.qiime2.org/en/latest/data/filter-chimeric-sequences/atacama-table.qza) |
| [sample_metadata.tsv](data/sample_metadata.tsv) | [QIIME 2 Atacama metadata, 2024.10](https://data.qiime2.org/2024.10/tutorials/atacama-soils/sample_metadata.tsv) |

The two downloads come from different tutorial releases. The join uses exact sample IDs. The upstream latest archive can change, so use the bundled snapshots and [checksums](SHA256SUMS) to reproduce these results. Original data remain subject to their providers’ terms.
