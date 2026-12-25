# Neutral simulated clustering and phenotyping benchmark

A fixed 480-participant benchmark for evaluating train-once/project-many
clustering workflows. Twelve numeric variables support at least four
retained principal components and four balanced truth groups. Three
four-level categorical variables provide strongly separated,
class-dependent response patterns for categorical-method demonstrations,
while `DensityX` and `DensityY` provide two unequal-density groups plus
noise. `TruthCluster` and `TruthDensityGroup` are retained solely for
teaching and test evaluation; they must not be used as clustering
features.

## Usage

``` r
data(SimulatedPhenotypeData)
```

## Format

`SimulatedPhenotypeData` has 480 rows: 320 training participants and 160
projection participants. It contains `Var1` through `Var12`, `CatVar1`
through `CatVar3`, density coordinates, truth fields, and the fixed
cohort split. `SimulatedPhenotypeVariableTypes` is its complete labelled
codebook.

## Simulated groups

Each cluster has higher values for a different subset of the 12 numeric
variables. `DensityX` and `DensityY` define two groups with different
densities and a noise group. Use `TruthCluster` and `TruthDensityGroup`
to evaluate the results. Exclude both columns when fitting the model.

## See also

[SampleData](https://rdastgh1.github.io/SciDataReportR/reference/SampleData.md)
for the labelling and reporting examples, and
[`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md)
or
[`CreateClusterModel_PCA_KMeans()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_PCA_KMeans.md)
for the pipelines this benchmark was built for.
