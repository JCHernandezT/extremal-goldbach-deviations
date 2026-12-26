# Extremal Goldbach Deviations and Consecutive Prime Gaps

This repository contains the Python implementation used to generate the computational data for the note:

**Extremal Primes in Goldbach Decompositions of \(p_n+1\) and Consecutive Prime Gaps**

The program computes the extremal Goldbach decompositions of even numbers of the form \(p_n+1\), where \(p_n\) is the \(n\)-th prime, and records the corresponding deviations from the preceding prime.

## Requirements

- Python 3

The script uses only standard Python libraries by default.

The following packages are optional:

- `gmpy2`: faster primality testing for integers outside the precomputed sieve range.
- `sympy`: integer factorization for the reported deviation successors.

## Script

### `goldbach_deviations.py`

Generates the computational dataset by examining consecutive primes and searching for the largest prime summand in a Goldbach decomposition of \(p_n+1\).

The script provides the following features:

- Configurable number of indices to process.
- Optional inclusion or exclusion of zero deviations.
- Efficient prime generation using a sieve.
- Search for the extremal Goldbach decomposition.
- Computation of the deviation \(d_n=p_{n-1}-M(p_n+1)\).
- Primality classification of \(d_n+1\).
- Optional factorization of composite successors.
- CSV output for subsequent analysis.

## Datasets

The computational study uses two CSV files:

| File | Description |
|---|---|
| `dn_4M_all.csv` | Complete dataset for 4,000,000 indices, including zero deviations. |
| `dn_4M_positive.csv` | Dataset containing only positive deviations. |

The datasets are published separately on Zenodo to keep this repository lightweight.

### CSV fields

The generated files contain the following columns:

| Column | Description |
|---|---|
| `n` | Index of the prime \(p_n\). |
| `status` | Classification of the computed result. |
| `p_n` | The \(n\)-th prime. |
| `m_min(S_n) \| M(S_n)` | Smallest and largest prime summands in the extremal Goldbach decomposition. |
| `p_(n-1) - M(S_n) = d_n` | Deviation from the preceding prime. |
| `d_n` | Computed deviation. |
| `d_n+1 is prime` | Primality classification of the successor. |
| `d_n+1 factorization` | Factorization of the successor when composite. |

The `status` field can take the following values:

- `attained`: the extremal bound is attained, so \(d_n=0\).
- `positive_deviation`: a positive deviation is obtained.
- `no_decomposition_found`: no Goldbach decomposition was found during the computation.

The `dn_4M_positive.csv` dataset excludes only zero deviations. Any cases classified as `no_decomposition_found`, if present, are retained.

## Usage

Run the script with Python:

```bash
python goldbach_deviations.py
```

The main configuration parameters are defined near the beginning of the script:

```python
TARGET_COUNT = 4_000_000
INCLUDE_ZERO_DEVIATIONS = True
OUTPUT_FILE = None
```

- `TARGET_COUNT`: number of indices to process.
- `INCLUDE_ZERO_DEVIATIONS`: determines whether zero deviations are included in the output.
- `OUTPUT_FILE`: optional custom output filename. When left as `None`, the script uses the default filename associated with the selected output mode.

To generate the complete dataset, set `INCLUDE_ZERO_DEVIATIONS = True`. To generate the positive-deviation dataset, set it to `False`.

## Computational Results

The computation covers 4,000,000 consecutive indices, from \(n=2\) to \(n=4,000,001\), corresponding to primes up to \(p_n=67,867,979\).

The main results are:

| Statistic | Result |
|---|---:|
| Total indices processed | 4,000,000 |
| Zero deviations | 2,894,369 |
| Positive deviations | 1,105,631 |
| Distinct positive deviation values | 249 |
| Minimum positive deviation | 2 |
| Maximum positive deviation | 1,012 |
| Mean positive deviation | 44.3143 |
| Median positive deviation | 28 |

Among the 1,105,631 positive deviations, 921,390 have a prime successor \(d_n+1\), corresponding to approximately 83.34% of the observations.

Of the 249 distinct positive deviation values, 132 have composite successors. These values belong to the arithmetic class

\[
\mathcal{K}=\{k\in 2\mathbb{Z}_{>0}: k+1\text{ is composite}\}.
\]

There are 337 members of this class not exceeding the largest observed deviation, of which 132 occur in the computed dataset.

These results are computational observations over the specified range and do not establish the conjectures formulated in the accompanying note.

## Citation

If you use this code or the associated datasets, please cite the corresponding research note and dataset:

**Research note:**  
[Full title of the note].  
Zenodo. [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25641981.svg)](https://doi.org/10.5281/zenodo.25641981)

**Computational datasets:**  
Extremal Goldbach Deviations - Computational Data.  
Zenodo. [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25641648.svg)](https://doi.org/10.5281/zenodo.25641648)

## License

See the `LICENSE` file for the terms of use.
