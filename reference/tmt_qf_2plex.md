# Bridge-corrected protein-level abundances for the two-plex TMT experiment

`QFeatures` object containing the protein-level abundances produced from
[`psm_tmt_2plex`](https://lmb-mass-spec-compbio.github.io/biomasslmb/reference/psm_tmt_2plex.md)
by the per-plex PSM filtering, summarisation and bridge correction in
the `TMT workflow: multiple plexes and bridge correction` vignette, with
the bridge channels removed, read back in by
`Data exploration and statistical testing`. Only the `protein` assay is
retained: the PSM-level assays it was built from are available as
[`psm_tmt_2plex`](https://lmb-mass-spec-compbio.github.io/biomasslmb/reference/psm_tmt_2plex.md),
and keeping them here would make the object an order of magnitude
larger. Proteins quantified in only one plex are `NA` in the other
plex's samples.

## Usage

``` r
tmt_qf_2plex
```

## Format

An object of class `QFeatures` of length 1.
