# Print the fitted and projected comparison tables

Display the training and projection summaries returned by
[`Cluster_CompareModels()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareModels.md).

## Usage

``` r
# S3 method for class 'ClusterModelComparison'
print(x, ...)
```

## Arguments

- x:

  A ClusterModelComparison result.

- ...:

  Arguments passed to tibble printing.

## Value

x invisibly. Both tables are printed; matching/noise notes remain in the
notes attribute.

## See also

[`Cluster_CompareModels()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareModels.md),
[`Cluster_CompareStructure()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareStructure.md),
[`Cluster_ModelSelectionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_ModelSelectionTable.md)
