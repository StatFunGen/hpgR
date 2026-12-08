# hpgR

R companion to **P8149 Human Population Genetics**, taught by Gao Wang at
Columbia University Mailman School of Public Health.

## Install

From the repository root, run the following in R.

```r
install.packages(".", repos = NULL, type = "source")
library(hpgR)
```

## Documentation

- [Published course notebooks](https://statfungen.github.io/hpgR/)
- [Build and preview the notebooks](notebooks/README.md)
- Run `help(package = "hpgR")` for R function documentation.

The source map records the package's use of Daniel Nachun's popgentools
collection and Bo Peng's simuPOP. [Upstream source map](inst/provenance/source-map.tsv)

To index a local copy of popgentools, run
`Rscript tools/index_upstream.R /path/to/popgentools`.
