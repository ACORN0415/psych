# psych

## Performance work in this fork

Based on the CRAN Git mirror of psych 2.6.9. Call `corr.test(x, ci = TRUE)` normally. The change batches confidence interval row labels while keeping the existing statistical calculations.

**Benchmark.** 250 rows and 120 variables with Pearson confidence intervals. Warm elapsed time was measured three times on a
Ryzen 5 5600 host. Median time went from 0.05829 s to 0.01243 s
with 1 worker(s) in the measured configuration.

```sh
git clone --branch corr-test-ci-labels https://github.com/ACORN0415/psych.git
cd psych
R CMD INSTALL .
```
