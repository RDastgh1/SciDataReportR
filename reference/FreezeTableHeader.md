# Freeze the header row of a long table when scrolling

Render a table with a "sticky" header row that stays visible while the
reader scrolls, so the column meanings are never lost in a long table.
This is handy for the tall tables produced by
[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)
and other `gtsummary` helpers when they are knit into HTML Quarto or R
Markdown documents.

## Usage

``` r
FreezeTableHeader(
  x,
  height = NULL,
  width = NULL,
  header_background = "white",
  bootstrap_options = c("striped", "hover", "condensed"),
  full_width = FALSE,
  font_size = NULL,
  ...,
  filters = NULL,
  digits = NULL
)
```

## Arguments

- x:

  A `gtsummary` object (such as the output of
  [`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)),
  a data frame or tibble, or an existing kableExtra / `knitr_kable`
  object.

- height:

  Optional CSS height for a scroll box, for example `"400px"` or
  `"60vh"`. When supplied, the table scrolls within a box of this height
  with the header frozen. When `NULL` (default), the header sticks
  during page-level scrolling instead.

- width:

  Optional CSS width for the scroll box, for example `"100%"`. Only used
  when `height` is supplied.

- header_background:

  Background color for the frozen header row. Defaults to `"white"` so
  the header cleanly covers rows scrolling underneath it.

- bootstrap_options:

  Character vector of kableExtra bootstrap styling options passed to
  [`kableExtra::kable_styling()`](https://rdrr.io/pkg/kableExtra/man/kable_styling.html).
  Defaults to `c("striped", "hover", "condensed")`.

- full_width:

  Logical; passed to
  [`kableExtra::kable_styling()`](https://rdrr.io/pkg/kableExtra/man/kable_styling.html).
  Default `FALSE`.

- font_size:

  Optional numeric font size passed to
  [`kableExtra::kable_styling()`](https://rdrr.io/pkg/kableExtra/man/kable_styling.html).

- ...:

  Additional arguments passed to
  [`kableExtra::kable_styling()`](https://rdrr.io/pkg/kableExtra/man/kable_styling.html).

- filters:

  NULL preserves static output. For HTML data frames use TRUE for all
  columns or supply column names. Numeric ranges are inclusive, factors
  and logicals have selectors, and text and collapsed list columns
  support literal searches. Convert categorical strings to factors
  first. Filters combine locally and leave statistics unchanged.
  Interactive tables use DT with no pagination, default width 100
  percent and height 60vh. Static styling options apply only to static
  tables.

- digits:

  Optional number of decimal places for interactive numeric display.
  Sorting and filtering use the underlying numbers.

## Value

A kableExtra HTML table object with a frozen header, suitable for
printing in a Quarto or R Markdown chunk, or a DT widget when filters
are requested.

## Details

The table is rendered through kableExtra with
`kable_styling(fixed_thead = ...)`, which pins the header row using CSS
`position: sticky`. Two scrolling modes are supported:

- With `height = NULL` (the default) the header sticks to the top of the
  viewport as the whole page scrolls past the table.

- With a `height` (for example `"400px"`) the table is placed in its own
  scroll box of that height and the header stays frozen at the top of
  the box.

Sticky headers only take effect in HTML output. In PDF or Word output
the table renders normally without a frozen header.

## References

[`kableExtra::kable_styling()`](https://rdrr.io/pkg/kableExtra/man/kable_styling.html)
keeps the header visible. Tables from `gtsummary` are converted with
[`gtsummary::as_kable_extra()`](https://www.danieldsjoberg.com/gtsummary/reference/as_kable_extra.html).

Zhu H (2024). kableExtra: Construct Complex Table with 'kable' and Pipe
Syntax. R package version 1.4.0.
[doi:10.32614/CRAN.package.kableExtra](https://doi.org/10.32614/CRAN.package.kableExtra)

Sjoberg D, Whiting K, Curry M, Lavery J, Larmarange J (2021).
Reproducible Summary Tables with the gtsummary Package. The R Journal,
13(1), 570-580.
[doi:10.32614/RJ-2021-053](https://doi.org/10.32614/RJ-2021-053)

## See also

[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)

## Examples

``` r
if (requireNamespace("DT", quietly = TRUE)) {
  FreezeTableHeader(iris, filters = c("Species", "Sepal.Length"), digits = 2)
}

{"x":{"filter":"none","vertical":false,"data":[[5.1,4.9,4.7,4.6,5,5.4,4.6,5,4.4,4.9,5.4,4.8,4.8,4.3,5.8,5.7,5.4,5.1,5.7,5.1,5.4,5.1,4.6,5.1,4.8,5,5,5.2,5.2,4.7,4.8,5.4,5.2,5.5,4.9,5,5.5,4.9,4.4,5.1,5,4.5,4.4,5,5.1,4.8,5.1,4.6,5.3,5,7,6.4,6.9,5.5,6.5,5.7,6.3,4.9,6.6,5.2,5,5.9,6,6.1,5.6,6.7,5.6,5.8,6.2,5.6,5.9,6.1,6.3,6.1,6.4,6.6,6.8,6.7,6,5.7,5.5,5.5,5.8,6,5.4,6,6.7,6.3,5.6,5.5,5.5,6.1,5.8,5,5.6,5.7,5.7,6.2,5.1,5.7,6.3,5.8,7.1,6.3,6.5,7.6,4.9,7.3,6.7,7.2,6.5,6.4,6.8,5.7,5.8,6.4,6.5,7.7,7.7,6,6.9,5.6,7.7,6.3,6.7,7.2,6.2,6.1,6.4,7.2,7.4,7.9,6.4,6.3,6.1,7.7,6.3,6.4,6,6.9,6.7,6.9,5.8,6.8,6.7,6.7,6.3,6.5,6.2,5.9],[3.5,3,3.2,3.1,3.6,3.9,3.4,3.4,2.9,3.1,3.7,3.4,3,3,4,4.4,3.9,3.5,3.8,3.8,3.4,3.7,3.6,3.3,3.4,3,3.4,3.5,3.4,3.2,3.1,3.4,4.1,4.2,3.1,3.2,3.5,3.6,3,3.4,3.5,2.3,3.2,3.5,3.8,3,3.8,3.2,3.7,3.3,3.2,3.2,3.1,2.3,2.8,2.8,3.3,2.4,2.9,2.7,2,3,2.2,2.9,2.9,3.1,3,2.7,2.2,2.5,3.2,2.8,2.5,2.8,2.9,3,2.8,3,2.9,2.6,2.4,2.4,2.7,2.7,3,3.4,3.1,2.3,3,2.5,2.6,3,2.6,2.3,2.7,3,2.9,2.9,2.5,2.8,3.3,2.7,3,2.9,3,3,2.5,2.9,2.5,3.6,3.2,2.7,3,2.5,2.8,3.2,3,3.8,2.6,2.2,3.2,2.8,2.8,2.7,3.3,3.2,2.8,3,2.8,3,2.8,3.8,2.8,2.8,2.6,3,3.4,3.1,3,3.1,3.1,3.1,2.7,3.2,3.3,3,2.5,3,3.4,3],[1.4,1.4,1.3,1.5,1.4,1.7,1.4,1.5,1.4,1.5,1.5,1.6,1.4,1.1,1.2,1.5,1.3,1.4,1.7,1.5,1.7,1.5,1,1.7,1.9,1.6,1.6,1.5,1.4,1.6,1.6,1.5,1.5,1.4,1.5,1.2,1.3,1.4,1.3,1.5,1.3,1.3,1.3,1.6,1.9,1.4,1.6,1.4,1.5,1.4,4.7,4.5,4.9,4,4.6,4.5,4.7,3.3,4.6,3.9,3.5,4.2,4,4.7,3.6,4.4,4.5,4.1,4.5,3.9,4.8,4,4.9,4.7,4.3,4.4,4.8,5,4.5,3.5,3.8,3.7,3.9,5.1,4.5,4.5,4.7,4.4,4.1,4,4.4,4.6,4,3.3,4.2,4.2,4.2,4.3,3,4.1,6,5.1,5.9,5.6,5.8,6.6,4.5,6.3,5.8,6.1,5.1,5.3,5.5,5,5.1,5.3,5.5,6.7,6.9,5,5.7,4.9,6.7,4.9,5.7,6,4.8,4.9,5.6,5.8,6.1,6.4,5.6,5.1,5.6,6.1,5.6,5.5,4.8,5.4,5.6,5.1,5.1,5.9,5.7,5.2,5,5.2,5.4,5.1],[0.2,0.2,0.2,0.2,0.2,0.4,0.3,0.2,0.2,0.1,0.2,0.2,0.1,0.1,0.2,0.4,0.4,0.3,0.3,0.3,0.2,0.4,0.2,0.5,0.2,0.2,0.4,0.2,0.2,0.2,0.2,0.4,0.1,0.2,0.2,0.2,0.2,0.1,0.2,0.2,0.3,0.3,0.2,0.6,0.4,0.3,0.2,0.2,0.2,0.2,1.4,1.5,1.5,1.3,1.5,1.3,1.6,1,1.3,1.4,1,1.5,1,1.4,1.3,1.4,1.5,1,1.5,1.1,1.8,1.3,1.5,1.2,1.3,1.4,1.4,1.7,1.5,1,1.1,1,1.2,1.6,1.5,1.6,1.5,1.3,1.3,1.3,1.2,1.4,1.2,1,1.3,1.2,1.3,1.3,1.1,1.3,2.5,1.9,2.1,1.8,2.2,2.1,1.7,1.8,1.8,2.5,2,1.9,2.1,2,2.4,2.3,1.8,2.2,2.3,1.5,2.3,2,2,1.8,2.1,1.8,1.8,1.8,2.1,1.6,1.9,2,2.2,1.5,1.4,2.3,2.4,1.8,1.8,2.1,2.4,2.3,1.9,2.3,2.5,2.3,1.9,2,2.3,1.8],["setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","setosa","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","versicolor","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica","virginica"]],"container":"<table class=\"display\">\n  <thead>\n    <tr>\n      <th>Sepal.Length<\/th>\n      <th>Sepal.Width<\/th>\n      <th>Petal.Length<\/th>\n      <th>Petal.Width<\/th>\n      <th>Species<\/th>\n    <\/tr>\n  <\/thead>\n<\/table>","options":{"dom":"ti","paging":false,"order":[],"scrollX":true,"scrollY":"60vh","scrollCollapse":true,"columnDefs":[{"targets":0,"render":"function(data, type, row, meta) {\n    return type !== 'display' ? data : DTWidget.formatRound(data, 2, 3, \",\", \".\", null);\n  }"},{"targets":1,"render":"function(data, type, row, meta) {\n    return type !== 'display' ? data : DTWidget.formatRound(data, 2, 3, \",\", \".\", null);\n  }"},{"targets":2,"render":"function(data, type, row, meta) {\n    return type !== 'display' ? data : DTWidget.formatRound(data, 2, 3, \",\", \".\", null);\n  }"},{"targets":3,"render":"function(data, type, row, meta) {\n    return type !== 'display' ? data : DTWidget.formatRound(data, 2, 3, \",\", \".\", null);\n  }"},{"className":"dt-right","targets":[0,1,2,3]},{"name":"Sepal.Length","targets":0},{"name":"Sepal.Width","targets":1},{"name":"Petal.Length","targets":2},{"name":"Petal.Width","targets":3},{"name":"Species","targets":4}],"autoWidth":false,"orderClasses":false},"callback":"function(table) {\nconst filterTypes = ['number','','','','select'];\nconst container = table.table().container();\nconst bar = $('<div>').css({display:'flex', flexWrap:'wrap', gap:'0.6em', alignItems:'end'})\n  .prependTo(container);\nconst tests = [];\nconst controls = [];\nfunction control(label, element) {\n  const field = $(element).css({display:'block', width:'10em'}).on('input change', () => table.draw());\n  $('<label>').text(label).append(field).appendTo(bar);\n  controls.push(field);\n  return field[0];\n}\nfilterTypes.forEach((type, i) => {\n  if (!type) return;\n  const name = table.column(i).header().textContent;\n  if (type === 'number') {\n    const low = control(name + ' min', '<input type=\"number\" step=\"any\">');\n    const high = control(name + ' max', '<input type=\"number\" step=\"any\">');\n    tests.push(row => (!low.value && !high.value) ||\n      (row[i] != null && row[i] !== '' && (!low.value || +row[i] >= low.valueAsNumber) &&\n      (!high.value || +row[i] <= high.valueAsNumber)));\n  } else if (type === 'select') {\n    const select = control(name, '<select>');\n    select.add(new Option('All', ''));\n    table.column(i).data().unique().sort().each(value => {\n      if (value != null && value !== '') select.add(new Option(decode(value), String(value)));\n    });\n    tests.push(row => !select.value || String(row[i]) === select.value);\n  } else {\n    const input = control(name, '<input type=\"search\">');\n    tests.push(row => !input.value || decode(row[i]).toLowerCase().includes(input.value.toLowerCase()));\n  }\n});\n// DT escapes text cells before serialization. Decode entities for literal searches.\nfunction decode(value) {\n  const box = document.createElement('textarea');\n  box.innerHTML = value == null ? '' : String(value);\n  return box.value;\n}\nconst filters = $.fn.dataTable.ext.search;\nconst matches = (settings, data, index, row) =>\n  settings.nTable !== table.table().node() || tests.every(test => test(row));\nfilters.push(matches);\n$('<button type=\"button\">Clear filters<\/button>').appendTo(bar).on('click', () => {\n  controls.forEach(field => field.val(''));\n  table.draw();\n});\nconst observer = new ResizeObserver(() => {\n  if (container.offsetWidth) table.columns.adjust();\n});\nobserver.observe(container);\ntable.on('destroy.dt', () => {\n  observer.disconnect();\n  filters.splice(filters.indexOf(matches), 1);\n});\n}"},"evals":["options.columnDefs.0.render","options.columnDefs.1.render","options.columnDefs.2.render","options.columnDefs.3.render","callback"],"jsHooks":[]}# \donttest{
data(SampleData)
data(SampleVariableTypes)

df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

# Compare the biomarkers by diagnosis, adjusting for age.
vars_Biomarkers <- subset(SampleVariableTypes, Category == "Lab Measures")$Variable
comparison <- MakeComparisonTable(
  df_All, group_var = "Diagnosis", variables = vars_Biomarkers,
  covariates = "age", AddEffectSize = TRUE
)
# Pass the comparison directly to retain the labels, statistics and footnotes.
FreezeTableHeader(comparison, height = "400px", width = "100%")
#> <div style="border: 1px solid #ddd; padding: 0;overflow-y: scroll; height:400px; overflow-x: scroll; width:100%; "><table style="NAborder-bottom: 0; width: auto !important; margin-left: auto; margin-right: auto;" class="table table-striped table-hover table-condensed">
#> <caption>Comparison by Diagnosis (values: mean (SD)). p-values adjusted for Age.</caption>
#>  <thead>
#>   <tr>
#>    <th style="text-align:left;position: sticky; top:0; background-color: white;"> Characteristic </th>
#>    <th style="text-align:center;position: sticky; top:0; background-color: white;"> Control  <br>N = 242 </th>
#>    <th style="text-align:center;position: sticky; top:0; background-color: white;"> Impaired  <br>N = 91 </th>
#>    <th style="text-align:center;position: sticky; top:0; background-color: white;"> p-value </th>
#>    <th style="text-align:center;position: sticky; top:0; background-color: white;"> Test </th>
#>    <th style="text-align:center;position: sticky; top:0; background-color: white;"> Effect size </th>
#>    <th style="text-align:center;position: sticky; top:0; background-color: white;"> ES method </th>
#>    <th style="text-align:center;position: sticky; top:0; background-color: white;"> Analysis notes </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> Angiotensin-converting enzyme </td>
#>    <td style="text-align:center;"> 1.32 (0.56) </td>
#>    <td style="text-align:center;"> 1.31 (0.53) </td>
#>    <td style="text-align:center;"> 0.843 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.02 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Adrenocorticotropic hormone </td>
#>    <td style="text-align:center;"> -1.55 (0.27) </td>
#>    <td style="text-align:center;"> -1.51 (0.29) </td>
#>    <td style="text-align:center;"> 0.295 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.14 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> AXL receptor tyrosine kinase </td>
#>    <td style="text-align:center;"> 0.28 (0.46) </td>
#>    <td style="text-align:center;"> 0.34 (0.41) </td>
#>    <td style="text-align:center;"> 0.239 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.14 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Adiponectin </td>
#>    <td style="text-align:center;"> -5.26 (0.65) </td>
#>    <td style="text-align:center;"> -5.10 (0.69) </td>
#>    <td style="text-align:center;"> 0.0817 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.23 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Alpha-1-antichymotrypsin </td>
#>    <td style="text-align:center;"> 1.32 (0.36) </td>
#>    <td style="text-align:center;"> 1.44 (0.37) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.0123</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.32 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Alpha-1-antitrypsin </td>
#>    <td style="text-align:center;"> -13.33 (1.51) </td>
#>    <td style="text-align:center;"> -12.62 (1.52) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.45 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Alpha-1-microglobulin </td>
#>    <td style="text-align:center;"> -2.99 (0.48) </td>
#>    <td style="text-align:center;"> -2.82 (0.45) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.00444</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.35 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Alpha-2-macroglobulin </td>
#>    <td style="text-align:center;"> -162.49 (41.36) </td>
#>    <td style="text-align:center;"> -151.41 (38.78) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.0141</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.31 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Angiopoietin-2 </td>
#>    <td style="text-align:center;"> 0.65 (0.33) </td>
#>    <td style="text-align:center;"> 0.70 (0.34) </td>
#>    <td style="text-align:center;"> 0.246 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.15 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Angiotensinogen </td>
#>    <td style="text-align:center;"> 2.31 (0.25) </td>
#>    <td style="text-align:center;"> 2.38 (0.25) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.0273</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.33 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 225 Review missingness and sensitivity to exclusions. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Apolipoprotein A-IV </td>
#>    <td style="text-align:center;"> -1.86 (0.39) </td>
#>    <td style="text-align:center;"> -1.84 (0.37) </td>
#>    <td style="text-align:center;"> 0.673 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.05 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Apolipoprotein A-1 </td>
#>    <td style="text-align:center;"> -7.48 (0.43) </td>
#>    <td style="text-align:center;"> -7.50 (0.44) </td>
#>    <td style="text-align:center;"> 0.65 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.06 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Apolipoprotein A-2 </td>
#>    <td style="text-align:center;"> -0.66 (0.50) </td>
#>    <td style="text-align:center;"> -0.61 (0.48) </td>
#>    <td style="text-align:center;"> 0.47 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.09 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Apolipoprotein B </td>
#>    <td style="text-align:center;"> -5.71 (1.40) </td>
#>    <td style="text-align:center;"> -5.27 (1.55) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.0184</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.31 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Apolipoprotein C-I </td>
#>    <td style="text-align:center;"> -1.60 (0.41) </td>
#>    <td style="text-align:center;"> -1.58 (0.45) </td>
#>    <td style="text-align:center;"> 0.988 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.00 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 Marked skew or extreme values. Check the outcome scale. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Apolipoprotein C-III </td>
#>    <td style="text-align:center;"> -2.53 (0.44) </td>
#>    <td style="text-align:center;"> -2.42 (0.44) </td>
#>    <td style="text-align:center;"> 0.0559 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.24 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Apolipoprotein D </td>
#>    <td style="text-align:center;"> 1.39 (0.33) </td>
#>    <td style="text-align:center;"> 1.54 (0.38) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.00252</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.41 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Apolipoprotein E </td>
#>    <td style="text-align:center;"> 2.79 (0.77) </td>
#>    <td style="text-align:center;"> 2.78 (0.87) </td>
#>    <td style="text-align:center;"> 0.911 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.01 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Apolipoprotein H </td>
#>    <td style="text-align:center;"> -0.35 (0.38) </td>
#>    <td style="text-align:center;"> -0.23 (0.38) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.0204</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.29 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 Marked skew or extreme values. Check the outcome scale. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> B-lymphocyte chemoattractant </td>
#>    <td style="text-align:center;"> 1.92 (0.57) </td>
#>    <td style="text-align:center;"> 2.16 (0.56) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.00226</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.39 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Bone morphogenetic protein 6 </td>
#>    <td style="text-align:center;"> -1.89 (0.29) </td>
#>    <td style="text-align:center;"> -1.92 (0.33) </td>
#>    <td style="text-align:center;"> 0.512 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.10 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 225 Review missingness and sensitivity to exclusions. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Beta-2-microglobulin </td>
#>    <td style="text-align:center;"> 0.16 (0.29) </td>
#>    <td style="text-align:center;"> 0.19 (0.31) </td>
#>    <td style="text-align:center;"> 0.449 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.10 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Betacellulin </td>
#>    <td style="text-align:center;"> 51.63 (10.91) </td>
#>    <td style="text-align:center;"> 50.62 (10.60) </td>
#>    <td style="text-align:center;"> 0.428 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.10 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> C-reactive protein </td>
#>    <td style="text-align:center;"> -5.87 (1.22) </td>
#>    <td style="text-align:center;"> -5.97 (1.14) </td>
#>    <td style="text-align:center;"> 0.39 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.11 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> CD40 </td>
#>    <td style="text-align:center;"> -1.26 (0.21) </td>
#>    <td style="text-align:center;"> -1.28 (0.24) </td>
#>    <td style="text-align:center;"> 0.503 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.09 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> CD5L </td>
#>    <td style="text-align:center;"> -0.10 (0.44) </td>
#>    <td style="text-align:center;"> 0.04 (0.49) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.0315</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.28 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Calbindin </td>
#>    <td style="text-align:center;"> 21.99 (3.90) </td>
#>    <td style="text-align:center;"> 22.93 (4.85) </td>
#>    <td style="text-align:center;"> 0.109 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.22 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Calcitonin </td>
#>    <td style="text-align:center;"> 1.68 (0.85) </td>
#>    <td style="text-align:center;"> 1.71 (0.94) </td>
#>    <td style="text-align:center;"> 0.927 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.01 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Chromogranin A </td>
#>    <td style="text-align:center;"> 329.78 (82.65) </td>
#>    <td style="text-align:center;"> 333.17 (81.12) </td>
#>    <td style="text-align:center;"> 0.729 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.04 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Clusterin (ApoJ) </td>
#>    <td style="text-align:center;"> 2.85 (0.29) </td>
#>    <td style="text-align:center;"> 2.95 (0.33) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.0135</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.33 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Complement component 3 </td>
#>    <td style="text-align:center;"> -15.95 (2.45) </td>
#>    <td style="text-align:center;"> -14.92 (2.43) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.44 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Complement factor H </td>
#>    <td style="text-align:center;"> 3.48 (1.26) </td>
#>    <td style="text-align:center;"> 3.62 (1.22) </td>
#>    <td style="text-align:center;"> 0.323 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.12 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Connective tissue growth factor </td>
#>    <td style="text-align:center;"> 0.76 (0.21) </td>
#>    <td style="text-align:center;"> 0.79 (0.20) </td>
#>    <td style="text-align:center;"> 0.249 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.14 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Cortisol </td>
#>    <td style="text-align:center;"> 11.22 (3.73) </td>
#>    <td style="text-align:center;"> 12.93 (4.34) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.00113</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.44 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 Marked skew or extreme values. Check the outcome scale. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Creatine kinase-MB </td>
#>    <td style="text-align:center;"> -1.66 (0.10) </td>
#>    <td style="text-align:center;"> -1.70 (0.08) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.43 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Cystatin C </td>
#>    <td style="text-align:center;"> 8.62 (0.40) </td>
#>    <td style="text-align:center;"> 8.48 (0.40) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.00779</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.34 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Epidermal growth factor receptor </td>
#>    <td style="text-align:center;"> -0.71 (0.24) </td>
#>    <td style="text-align:center;"> -0.68 (0.22) </td>
#>    <td style="text-align:center;"> 0.462 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.09 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> EN-RAGE (extracellular newly identified RAGE-binding protein) </td>
#>    <td style="text-align:center;"> -3.62 (0.90) </td>
#>    <td style="text-align:center;"> -3.65 (0.88) </td>
#>    <td style="text-align:center;"> 0.753 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.04 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 Marked skew or extreme values. Check the outcome scale. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> ENA-78 (epithelial-derived neutrophil-activating protein 78) </td>
#>    <td style="text-align:center;"> -1.37 (0.01) </td>
#>    <td style="text-align:center;"> -1.37 (0.01) </td>
#>    <td style="text-align:center;"> 0.982 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.00 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 228 Review missingness and sensitivity to exclusions. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Eotaxin-3 </td>
#>    <td style="text-align:center;"> 55.36 (15.98) </td>
#>    <td style="text-align:center;"> 63.75 (15.86) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.52 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Fas (tumor necrosis factor receptor superfamily member 6) </td>
#>    <td style="text-align:center;"> -0.58 (0.28) </td>
#>    <td style="text-align:center;"> -0.40 (0.31) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.64 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Follicle-stimulating hormone </td>
#>    <td style="text-align:center;"> -1.12 (0.39) </td>
#>    <td style="text-align:center;"> -1.15 (0.43) </td>
#>    <td style="text-align:center;"> 0.623 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.06 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Fas ligand </td>
#>    <td style="text-align:center;"> 2.79 (1.05) </td>
#>    <td style="text-align:center;"> 3.22 (1.12) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.00193</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.41 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Fatty acid-binding protein </td>
#>    <td style="text-align:center;"> 1.24 (0.73) </td>
#>    <td style="text-align:center;"> 1.59 (0.86) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.00131</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.44 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Ferritin </td>
#>    <td style="text-align:center;"> 2.70 (0.76) </td>
#>    <td style="text-align:center;"> 2.90 (0.83) </td>
#>    <td style="text-align:center;"> 0.0573 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.25 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Fetuin-A </td>
#>    <td style="text-align:center;"> 1.32 (0.40) </td>
#>    <td style="text-align:center;"> 1.44 (0.34) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.0434</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.29 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 226 Review missingness and sensitivity to exclusions. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Fibrinogen </td>
#>    <td style="text-align:center;"> -7.45 (0.56) </td>
#>    <td style="text-align:center;"> -7.12 (0.57) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.57 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Growth-regulated alpha protein </td>
#>    <td style="text-align:center;"> 1.37 (0.04) </td>
#>    <td style="text-align:center;"> 1.40 (0.04) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.75 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Gamma interferon-induced monokine </td>
#>    <td style="text-align:center;"> 2.77 (0.11) </td>
#>    <td style="text-align:center;"> 2.83 (0.10) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.55 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Glutathione S-transferase alpha </td>
#>    <td style="text-align:center;"> 0.95 (0.17) </td>
#>    <td style="text-align:center;"> 0.96 (0.12) </td>
#>    <td style="text-align:center;"> 0.46 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.08 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Heparin-binding epidermal growth factor </td>
#>    <td style="text-align:center;"> 6.70 (1.47) </td>
#>    <td style="text-align:center;"> 7.20 (1.49) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.01</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.33 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> HCC-4 (hemofiltrate CC chemokine-4) </td>
#>    <td style="text-align:center;"> -3.55 (0.36) </td>
#>    <td style="text-align:center;"> -3.40 (0.34) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.42 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Hepatocyte growth factor </td>
#>    <td style="text-align:center;"> 0.17 (0.29) </td>
#>    <td style="text-align:center;"> 0.27 (0.29) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.00607</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.35 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> I-309 (TCA-3) </td>
#>    <td style="text-align:center;"> 2.92 (0.36) </td>
#>    <td style="text-align:center;"> 3.02 (0.39) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.0333</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.28 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Intercellular adhesion molecule 1 </td>
#>    <td style="text-align:center;"> -0.60 (0.32) </td>
#>    <td style="text-align:center;"> -0.56 (0.36) </td>
#>    <td style="text-align:center;"> 0.404 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.11 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Insulin-like growth factor-binding protein 2 </td>
#>    <td style="text-align:center;"> 5.28 (0.20) </td>
#>    <td style="text-align:center;"> 5.38 (0.22) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.50 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Interleukin 11 </td>
#>    <td style="text-align:center;"> 4.73 (1.39) </td>
#>    <td style="text-align:center;"> 4.65 (1.53) </td>
#>    <td style="text-align:center;"> 0.722 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.05 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Interleukin 13 </td>
#>    <td style="text-align:center;"> 1.28 (0.01) </td>
#>    <td style="text-align:center;"> 1.28 (0.01) </td>
#>    <td style="text-align:center;"> 0.231 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.14 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Interleukin 16 </td>
#>    <td style="text-align:center;"> 2.91 (0.67) </td>
#>    <td style="text-align:center;"> 2.91 (0.65) </td>
#>    <td style="text-align:center;"> 0.957 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.01 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Interleukin 17E </td>
#>    <td style="text-align:center;"> 4.95 (1.41) </td>
#>    <td style="text-align:center;"> 4.55 (1.07) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.00768</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.30 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Interleukin 1 alpha </td>
#>    <td style="text-align:center;"> -7.54 (0.39) </td>
#>    <td style="text-align:center;"> -7.48 (0.43) </td>
#>    <td style="text-align:center;"> 0.277 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.14 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Interleukin 3 </td>
#>    <td style="text-align:center;"> -3.93 (0.51) </td>
#>    <td style="text-align:center;"> -3.99 (0.50) </td>
#>    <td style="text-align:center;"> 0.458 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.09 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Interleukin 4 </td>
#>    <td style="text-align:center;"> 1.78 (0.50) </td>
#>    <td style="text-align:center;"> 1.72 (0.53) </td>
#>    <td style="text-align:center;"> 0.376 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.11 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Interleukin 5 </td>
#>    <td style="text-align:center;"> 0.21 (0.46) </td>
#>    <td style="text-align:center;"> 0.17 (0.44) </td>
#>    <td style="text-align:center;"> 0.543 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.07 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Interleukin 6 </td>
#>    <td style="text-align:center;"> -0.15 (0.51) </td>
#>    <td style="text-align:center;"> -0.14 (0.62) </td>
#>    <td style="text-align:center;"> 0.945 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.01 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 225 Review missingness and sensitivity to exclusions. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Interleukin 6 receptor </td>
#>    <td style="text-align:center;"> 0.09 (0.32) </td>
#>    <td style="text-align:center;"> 0.08 (0.34) </td>
#>    <td style="text-align:center;"> 0.768 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.04 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Interleukin 7 </td>
#>    <td style="text-align:center;"> 3.01 (0.99) </td>
#>    <td style="text-align:center;"> 2.61 (1.04) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.00214</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.40 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Interleukin 8 </td>
#>    <td style="text-align:center;"> 1.70 (0.03) </td>
#>    <td style="text-align:center;"> 1.71 (0.04) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.0317</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.29 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Inducible protein 10 </td>
#>    <td style="text-align:center;"> 5.69 (0.51) </td>
#>    <td style="text-align:center;"> 5.85 (0.48) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.0132</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.30 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Immunoglobulin A </td>
#>    <td style="text-align:center;"> -6.17 (0.75) </td>
#>    <td style="text-align:center;"> -5.94 (0.69) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.0119</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.31 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 Marked skew or extreme values. Check the outcome scale. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Insulin </td>
#>    <td style="text-align:center;"> -1.21 (0.33) </td>
#>    <td style="text-align:center;"> -1.26 (0.36) </td>
#>    <td style="text-align:center;"> 0.347 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.12 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Kidney injury molecule 1 </td>
#>    <td style="text-align:center;"> -1.19 (0.03) </td>
#>    <td style="text-align:center;"> -1.18 (0.02) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.00467</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.33 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Lectin-like oxidized LDL receptor 1 </td>
#>    <td style="text-align:center;"> 1.27 (0.40) </td>
#>    <td style="text-align:center;"> 1.27 (0.45) </td>
#>    <td style="text-align:center;"> 0.898 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.02 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Leptin </td>
#>    <td style="text-align:center;"> -1.48 (0.27) </td>
#>    <td style="text-align:center;"> -1.53 (0.26) </td>
#>    <td style="text-align:center;"> 0.113 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.20 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Lipoprotein(a) </td>
#>    <td style="text-align:center;"> -4.51 (1.03) </td>
#>    <td style="text-align:center;"> -4.25 (1.16) </td>
#>    <td style="text-align:center;"> 0.0937 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.22 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Monocyte chemoattractant protein 1 </td>
#>    <td style="text-align:center;"> 6.48 (0.26) </td>
#>    <td style="text-align:center;"> 6.52 (0.25) </td>
#>    <td style="text-align:center;"> 0.249 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.14 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Monocyte chemoattractant protein 2 </td>
#>    <td style="text-align:center;"> 1.78 (0.62) </td>
#>    <td style="text-align:center;"> 2.07 (0.64) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.44 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 Marked skew or extreme values. Check the outcome scale. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Macrophage migration inhibitory factor </td>
#>    <td style="text-align:center;"> -1.93 (0.33) </td>
#>    <td style="text-align:center;"> -1.74 (0.29) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.62 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Macrophage inflammatory protein 1 alpha </td>
#>    <td style="text-align:center;"> 3.94 (1.05) </td>
#>    <td style="text-align:center;"> 4.24 (0.88) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.00896</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.31 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Macrophage inflammatory protein 1 beta </td>
#>    <td style="text-align:center;"> 2.79 (0.38) </td>
#>    <td style="text-align:center;"> 2.87 (0.40) </td>
#>    <td style="text-align:center;"> 0.0942 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.22 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Matrix metalloproteinase 2 </td>
#>    <td style="text-align:center;"> 2.95 (0.95) </td>
#>    <td style="text-align:center;"> 2.81 (0.89) </td>
#>    <td style="text-align:center;"> 0.247 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.14 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Matrix metalloproteinase 3 </td>
#>    <td style="text-align:center;"> -2.49 (0.56) </td>
#>    <td style="text-align:center;"> -2.36 (0.60) </td>
#>    <td style="text-align:center;"> 0.0835 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.22 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Matrix metalloproteinase 10 </td>
#>    <td style="text-align:center;"> -3.73 (0.40) </td>
#>    <td style="text-align:center;"> -3.42 (0.44) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.74 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Matrix metalloproteinase 7 </td>
#>    <td style="text-align:center;"> -4.07 (1.58) </td>
#>    <td style="text-align:center;"> -3.21 (1.28) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.55 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Myoglobin </td>
#>    <td style="text-align:center;"> -1.43 (0.96) </td>
#>    <td style="text-align:center;"> -1.23 (0.87) </td>
#>    <td style="text-align:center;"> 0.0556 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.23 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> N-terminal pro b-type natriuretic peptide </td>
#>    <td style="text-align:center;"> 4.46 (0.36) </td>
#>    <td style="text-align:center;"> 4.71 (0.36) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.70 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 223 Review missingness and sensitivity to exclusions. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Neuron-glia cell adhesion molecule </td>
#>    <td style="text-align:center;"> 4.38 (0.56) </td>
#>    <td style="text-align:center;"> 4.33 (0.54) </td>
#>    <td style="text-align:center;"> 0.556 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.09 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 224 Review missingness and sensitivity to exclusions. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Osteopontin </td>
#>    <td style="text-align:center;"> 5.16 (0.38) </td>
#>    <td style="text-align:center;"> 5.31 (0.41) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.00273</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.39 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Plasminogen activator inhibitor 1 </td>
#>    <td style="text-align:center;"> -0.01 (0.38) </td>
#>    <td style="text-align:center;"> 0.26 (0.44) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.66 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Pregnancy-associated plasma protein A </td>
#>    <td style="text-align:center;"> -2.85 (0.14) </td>
#>    <td style="text-align:center;"> -2.85 (0.14) </td>
#>    <td style="text-align:center;"> 0.943 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.01 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Placental growth factor </td>
#>    <td style="text-align:center;"> 3.87 (0.39) </td>
#>    <td style="text-align:center;"> 4.01 (0.42) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.00552</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.36 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Peptide YY </td>
#>    <td style="text-align:center;"> 3.01 (0.29) </td>
#>    <td style="text-align:center;"> 3.01 (0.28) </td>
#>    <td style="text-align:center;"> 0.88 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.02 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Pancreatic polypeptide </td>
#>    <td style="text-align:center;"> -0.14 (0.67) </td>
#>    <td style="text-align:center;"> 0.32 (0.74) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.68 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Prolactin </td>
#>    <td style="text-align:center;"> 0.03 (0.30) </td>
#>    <td style="text-align:center;"> 0.09 (0.27) </td>
#>    <td style="text-align:center;"> 0.119 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.19 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 Marked skew or extreme values. Check the outcome scale. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Prostatic acid phosphatase </td>
#>    <td style="text-align:center;"> -1.69 (0.06) </td>
#>    <td style="text-align:center;"> -1.68 (0.06) </td>
#>    <td style="text-align:center;"> 0.0618 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.25 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 Marked skew or extreme values. Check the outcome scale. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Protein S </td>
#>    <td style="text-align:center;"> -2.27 (0.36) </td>
#>    <td style="text-align:center;"> -2.17 (0.37) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.0309</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.28 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Pulmonary and activation-regulated chemokine </td>
#>    <td style="text-align:center;"> -1.56 (0.47) </td>
#>    <td style="text-align:center;"> -1.47 (0.35) </td>
#>    <td style="text-align:center;"> 0.125 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.21 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 223 Review missingness and sensitivity to exclusions. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Regulated on activation, normal T cell expressed and secreted </td>
#>    <td style="text-align:center;"> -6.55 (0.31) </td>
#>    <td style="text-align:center;"> -6.44 (0.31) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.0139</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.31 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Resistin </td>
#>    <td style="text-align:center;"> -18.52 (5.42) </td>
#>    <td style="text-align:center;"> -15.74 (5.93) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.51 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> S100 calcium-binding protein B </td>
#>    <td style="text-align:center;"> 1.21 (0.35) </td>
#>    <td style="text-align:center;"> 1.32 (0.34) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.0216</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.28 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Serum glutamic-oxaloacetic transaminase </td>
#>    <td style="text-align:center;"> -0.44 (0.37) </td>
#>    <td style="text-align:center;"> -0.37 (0.29) </td>
#>    <td style="text-align:center;"> 0.0738 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.20 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Sex hormone-binding globulin </td>
#>    <td style="text-align:center;"> -2.54 (0.57) </td>
#>    <td style="text-align:center;"> -2.45 (0.56) </td>
#>    <td style="text-align:center;"> 0.18 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.17 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Superoxide dismutase </td>
#>    <td style="text-align:center;"> 5.31 (0.38) </td>
#>    <td style="text-align:center;"> 5.39 (0.38) </td>
#>    <td style="text-align:center;"> 0.0918 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.21 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Serum amyloid P component </td>
#>    <td style="text-align:center;"> -6.05 (0.55) </td>
#>    <td style="text-align:center;"> -5.98 (0.57) </td>
#>    <td style="text-align:center;"> 0.382 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.11 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Sortilin </td>
#>    <td style="text-align:center;"> 3.74 (0.86) </td>
#>    <td style="text-align:center;"> 4.10 (0.83) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.42 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Stem cell factor </td>
#>    <td style="text-align:center;"> 3.30 (0.36) </td>
#>    <td style="text-align:center;"> 3.28 (0.34) </td>
#>    <td style="text-align:center;"> 0.726 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.04 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Transforming growth factor alpha </td>
#>    <td style="text-align:center;"> 9.73 (1.31) </td>
#>    <td style="text-align:center;"> 9.96 (1.18) </td>
#>    <td style="text-align:center;"> 0.16 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.17 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Tissue inhibitor of metalloproteinases 1 </td>
#>    <td style="text-align:center;"> 11.55 (1.78) </td>
#>    <td style="text-align:center;"> 12.11 (1.97) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.0218</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.31 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 Marked skew or extreme values. Check the outcome scale. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Tumor necrosis factor receptor II </td>
#>    <td style="text-align:center;"> -0.64 (0.32) </td>
#>    <td style="text-align:center;"> -0.48 (0.35) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.47 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> TNF-related apoptosis-inducing ligand receptor 3 </td>
#>    <td style="text-align:center;"> -0.59 (0.23) </td>
#>    <td style="text-align:center;"> -0.43 (0.23) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.70 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Transthyretin (prealbumin) </td>
#>    <td style="text-align:center;"> 2.86 (0.14) </td>
#>    <td style="text-align:center;"> 2.84 (0.14) </td>
#>    <td style="text-align:center;"> 0.54 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.09 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 222 Review missingness and sensitivity to exclusions. Marked skew or extreme values. Check the outcome scale. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Tamm-Horsfall protein </td>
#>    <td style="text-align:center;"> -3.12 (0.03) </td>
#>    <td style="text-align:center;"> -3.11 (0.03) </td>
#>    <td style="text-align:center;"> 0.497 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.10 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 224 Review missingness and sensitivity to exclusions. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Thrombomodulin </td>
#>    <td style="text-align:center;"> -1.53 (0.23) </td>
#>    <td style="text-align:center;"> -1.45 (0.22) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.00486</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.35 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Thrombopoietin </td>
#>    <td style="text-align:center;"> -0.74 (0.24) </td>
#>    <td style="text-align:center;"> -0.81 (0.25) </td>
#>    <td style="text-align:center;"> 0.0629 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.29 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 222 Review missingness and sensitivity to exclusions. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Thymus-expressed chemokine (TECK) </td>
#>    <td style="text-align:center;"> 3.73 (0.77) </td>
#>    <td style="text-align:center;"> 4.11 (0.76) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.50 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Thyroid-stimulating hormone </td>
#>    <td style="text-align:center;"> -4.45 (0.75) </td>
#>    <td style="text-align:center;"> -4.43 (0.82) </td>
#>    <td style="text-align:center;"> 0.83 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.03 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Thyroxine-binding globulin </td>
#>    <td style="text-align:center;"> -1.51 (0.40) </td>
#>    <td style="text-align:center;"> -1.42 (0.39) </td>
#>    <td style="text-align:center;"> 0.0825 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.22 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Tissue factor </td>
#>    <td style="text-align:center;"> 1.16 (0.51) </td>
#>    <td style="text-align:center;"> 1.18 (0.51) </td>
#>    <td style="text-align:center;"> 0.746 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.04 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Transferrin </td>
#>    <td style="text-align:center;"> 2.90 (0.28) </td>
#>    <td style="text-align:center;"> 2.92 (0.27) </td>
#>    <td style="text-align:center;"> 0.628 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.06 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Trefoil factor 3 (TFF3) </td>
#>    <td style="text-align:center;"> -3.90 (0.33) </td>
#>    <td style="text-align:center;"> -3.85 (0.36) </td>
#>    <td style="text-align:center;"> 0.264 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.15 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Vascular cell adhesion molecule 1 </td>
#>    <td style="text-align:center;"> 2.66 (0.30) </td>
#>    <td style="text-align:center;"> 2.73 (0.37) </td>
#>    <td style="text-align:center;"> 0.118 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.22 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Vascular endothelial growth factor </td>
#>    <td style="text-align:center;"> 17.14 (1.85) </td>
#>    <td style="text-align:center;"> 16.37 (1.83) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">0.00114</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.42 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Vitronectin </td>
#>    <td style="text-align:center;"> -0.28 (0.33) </td>
#>    <td style="text-align:center;"> -0.28 (0.32) </td>
#>    <td style="text-align:center;"> 0.977 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.00 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> von Willebrand factor </td>
#>    <td style="text-align:center;"> -3.95 (0.37) </td>
#>    <td style="text-align:center;"> -3.86 (0.39) </td>
#>    <td style="text-align:center;"> 0.0667 </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.23 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Tau protein </td>
#>    <td style="text-align:center;"> 5.61 (0.49) </td>
#>    <td style="text-align:center;"> 6.14 (0.55) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 1.02 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 223 Review missingness and sensitivity to exclusions. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Phosphorylated tau protein </td>
#>    <td style="text-align:center;"> 3.94 (0.42) </td>
#>    <td style="text-align:center;"> 4.30 (0.48) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 0.83 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 322 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Amyloid beta 42 </td>
#>    <td style="text-align:center;"> 12.80 (1.41) </td>
#>    <td style="text-align:center;"> 11.27 (1.34) </td>
#>    <td style="text-align:center;"> <span style=" font-weight: bold;    ">&amp;lt;0.001</span> </td>
#>    <td style="text-align:center;"> HC3 ANCOVA (Satterthwaite) </td>
#>    <td style="text-align:center;"> 1.13 </td>
#>    <td style="text-align:center;"> adjusted |d| (EMM / residual SD) </td>
#>    <td style="text-align:center;"> Complete cases = 226 Review missingness and sensitivity to exclusions. </td>
#>   </tr>
#> </tbody>
#> <tfoot>
#> <tr><td style="padding: 0; " colspan="100%">
#> <sup>1</sup> Mean (SD)</td></tr>
#> <tr><td style="padding: 0; " colspan="100%">
#> <sup>2</sup> p-values use HC3 robust Type II ANCOVA comparing adjusted means (Satterthwaite degrees of freedom for single contrasts, approximate Hotelling F for joint tests) for continuous outcomes and logistic likelihood-ratio test for binary outcomes or multinomial likelihood-ratio test for multicategory outcomes for categorical outcomes. Summaries use available observations. Models use complete cases per outcome.</td></tr>
#> </tfoot>
#> </table></div>
# }
```
