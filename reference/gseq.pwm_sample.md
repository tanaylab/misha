# Draw sequences from a position weight matrix

Draws `n` sequences from a position weight matrix: each base is drawn
independently from its position's row of the matrix.

## Usage

``` r
gseq.pwm_sample(pssm, n = 1, seed = NULL)
```

## Arguments

- pssm:

  numeric matrix or data frame with columns named A, C, G, T (other
  columns are ignored), one row per motif position: probabilities or
  non-negative weights

- n:

  number of sequences

- seed:

  optional whole number from -2147483647 to 2147483647: the seed of the
  draws ([`set.seed`](https://rdrr.io/r/base/Random.html))

## Value

A character vector of `n` sequences, each of `nrow(pssm)` bases.

## Details

Each row is normalized to sum to 1, so it may hold probabilities or
non-negative weights such as counts. The draws use R's random number
generator: [`set.seed()`](https://rdrr.io/r/base/Random.html) before the
call makes it reproducible, and with `seed` the call sets the seed
itself and leaves the generator's state as it was. The first `m`
sequences of a call with `n > m` equal those of the same call with
`n = m`. The draws differ from those of pymisha's `gseq_pwm_sample` for
the same seed.

## See also

[`gseq.pwm`](https://tanaylab.github.io/misha/reference/gseq.pwm.md),
[`gseq.shuffle`](https://tanaylab.github.io/misha/reference/gseq.shuffle.md)

## Examples

``` r
pssm <- matrix(c(
    0.97, 0.01, 0.01, 0.01,
    0.01, 0.97, 0.01, 0.01,
    0.25, 0.25, 0.25, 0.25
), ncol = 4, byrow = TRUE, dimnames = list(NULL, c("A", "C", "G", "T")))
gseq.pwm_sample(pssm, 3, seed = 60427)
#> [1] "ACT" "ACC" "ACT"
```
