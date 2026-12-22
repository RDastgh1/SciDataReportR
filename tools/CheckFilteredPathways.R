# Run after quarto render tools/FilteredPathways.qmd from the package root.
CheckFilteredPathways <- function() {
  browser <- chromote::ChromoteSession$new()
  on.exit(browser$close())
  browser$Emulation$setDeviceMetricsOverride(width = 650, height = 800, deviceScaleFactor = 1, mobile = FALSE)
  Eval <- function(script) {
    response <- browser$Runtime$evaluate(script, returnByValue = TRUE, awaitPromise = TRUE)
    if (!is.null(response$exceptionDetails)) stop(response$result$description)
    response$result$value
  }
  browser$Page$navigate(paste0("file://", utils::URLencode(normalizePath("tools/FilteredPathways.html"))))
  browser$Page$loadEventFired()
  Eval("document.querySelectorAll('.panel-tabset .nav-link')[1].click()")
  for (i in seq_len(50)) {
    if (isTRUE(Eval("!!document.querySelector('.dataTables_scrollBody tbody tr')"))) break
    Sys.sleep(.1)
  }
  Eval("const body = document.querySelector('.dataTables_scrollBody');
    const rows = () => Array.from(body.querySelectorAll('tbody tr'));
    const fields = Array.from(document.querySelectorAll('.dataTables_wrapper label'));
    function setField(name, value) {
      const field = fields.find(x => x.firstChild.textContent === name).lastChild;
      field.value = value;
      field.dispatchEvent(new Event('change'));
    }
    const reset = () => document.querySelector('.dataTables_wrapper button').click();
    const sortFDR = () => document.querySelectorAll('.dataTables_scrollHead th')[3].click();
    void 0")
  print(Eval("[body.clientWidth,body.scrollWidth,body.clientHeight,body.scrollHeight,fields.map(x=>x.textContent),rows()[0].innerText]"))
  stopifnot(Eval("body.clientWidth > 0 && body.scrollWidth > body.clientWidth && body.scrollHeight > body.clientHeight"))
  stopifnot(Eval("rows().length === 40 && rows()[0].cells[3].innerText === '0.04'"))
  stopifnot(Eval("sortFDR(); rows()[0].cells[0].innerText === 'Pathway 2'"))
  stopifnot(Eval("setField('FDR max', '.0415'); rows().length === 1 && rows()[0].cells[0].innerText === 'Pathway 2'"))
  stopifnot(Eval("reset(); rows().length === 40"))
  stopifnot(Eval("setField('Meets10','true'); rows().length === 35"))
  stopifnot(Eval("setField('Source','Alpha'); rows().length === 17"))
  stopifnot(Eval("setField('Size min','40'); rows().length === 2"))
  stopifnot(Eval("setField('Term','39'); setField('Members','abc'); rows().length === 1 && rows()[0].cells[0].innerText === 'Pathway 39'"))
  stopifnot(Eval("setField('Members','def'); !!body.querySelector('.dataTables_empty')"))
  stopifnot(Eval("reset(); rows().length === 40"))
}
CheckFilteredPathways()
