# hpgR

**Companion R package for P8149 Human Population Genetics,
taught by Gao Wang at Columbia University Mailman School of Public Health**

hpgR supports teaching through established population-genetic models and
methods. It builds on R ports and rewrites, assisted by Codex, of 
[Daniel Nachun](https://github.com/danielnachun)'s popgen R functions and Bo Peng's
[simuPOP](https://github.com/BoPeng/simuPOP), with small examples based on
standard probability models in files named `pedagogical_*.R`.

## Install

```r
install.packages(".", repos = NULL, type = "source")
```

Run this from the source directory, then load the package with `library(hpgR)`.
The installed package uses R's bundled `stats`, `utils`, and `parallel`.
The source comparisons and the notebook website use separate developer tools.

## Documentation

See the [course notebooks](https://statfungen.github.io/hpgR/)
for use.

[Notebook sources and build instructions](notebooks/README.md).

The [source map](inst/provenance/source-map.tsv) records the upstream files
used by the ports. To regenerate a searchable catalog from a local copy of
the original collection, run `Rscript tools/index_upstream.R /path/to/popgentools`.
