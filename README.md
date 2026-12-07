# Breast Cell Expression Explorer

A Shiny app to explore gene expression across cell types using three single-cell data sets from:
*  [Reed et al. 2024](https://doi.org/10.1038/s41588-024-01688-9) (healthy breast), 
*  [Yan et al. 2026](https://doi.org/10.1038/s41586-026-10469-9) (triple-negative breast cancer),
*  [Chen et al. 2026](https://doi.org/10.1093/nargab/lqaf217) (breast cancer by clinical subgroup, integrated).


## Availability

The easiest way to use this app is to go to [breast-cell-expression-explorer.serve.scilifelab.se](https://breast-cell-expression-explorer.serve.scilifelab.se) as it is hosted by SciLifeLab Serve in Sweden.


## Requirements

- This app was created using **R 4.6** (the package versions in `renv.lock` were recorded with R 4.6.2). It likely works with other R versions as well.
- The data files are not stored in this git repository, they must be downloaded from [Zenodo](https://doi.org/10.5281/zenodo.24751241) and put in a folder called `data/`.


## Citation

There will be an article that you must cite if you use our app to obtain data or make figures from the original publications. It will be added here when available. And, of course, the original publications that made the data available.
