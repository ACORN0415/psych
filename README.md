# psych

[한국어](README.ko.md)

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

<!-- fork-validation: start -->
## Original vs. modified validation

Same inputs in separate R processes on a Ryzen 5 5600 with R 4.1.2. Synthetic inputs use seed 20261203. Timings are medians of three elapsed calls after one warm-up, in milliseconds. CPU worker counts are shown in the column headings. Extremely short timings are sensitive to call overhead.

Times cover the complete corr.test call. The wide input is measured with and without confidence intervals to isolate the affected path.

| Input | Original 1 | Modified 1 | Result |
| --- | ---: | ---: | --- |
| swiss, 47 x 6, Pearson CIs | 1.407 | 1.177 | Identical |
| 160 x 48, 5% NA, Pearson CIs | 35.49 | 5.980 | Identical |
| 300 x 135, Pearson CIs | 1,213.41 | 51.54 | Identical |
| 300 x 135, Pearson without CIs | 43.97 | 47.30 | Identical |

Results matched in all 4 cases. Equality checks cover return values, attributes and warning messages. Numeric comparisons allow a relative tolerance of 1e-12 when values are not identical.
<!-- fork-validation: end -->

## Expanded optimization

Complete-data Spearman calculations share column ranks, and corr.p sets confidence-interval labels in bulk. The 220 × 80 Spearman case went from 367.5 ms to 11.9 ms.

[Project benchmarks](https://github.com/ACORN0415/r-package-performance#expanded-validation)
