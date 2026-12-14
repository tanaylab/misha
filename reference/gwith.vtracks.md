# Evaluates code and undoes the virtual track changes it made

Evaluates `code`, then puts the virtual tracks back as they were before
it: those created in it are removed, and those it removed, replaced or
changed (e.g. with
[`gvtrack.iterator`](https://tanaylab.github.io/misha/reference/gvtrack.iterator.md)
or
[`gvtrack.filter`](https://tanaylab.github.io/misha/reference/gvtrack.filter.md))
are restored. This happens also when `code` fails.

## Usage

``` r
gwith.vtracks(code)
```

## Arguments

- code:

  the code to evaluate

## Value

The value of `code`.

## Details

The virtual tracks of every working directory are restored, not only
those of the current one.

## See also

[`gvtrack.create`](https://tanaylab.github.io/misha/reference/gvtrack.create.md),
[`gvtrack.clear`](https://tanaylab.github.io/misha/reference/gvtrack.clear.md),
[`gwith.db`](https://tanaylab.github.io/misha/reference/gwith.db.md)

## Examples

``` r

gdb.init_examples()
gvtrack.clear()
gwith.vtracks({
    gvtrack.create("vt", "dense_track", "avg")
    gvtrack.ls()
})
#> [1] "vt"
gvtrack.ls()
#> NULL
```
