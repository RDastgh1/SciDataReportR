const container = table.table().container();
const bar = $('<div>').css({display:'flex', flexWrap:'wrap', gap:'0.6em', alignItems:'end'})
  .prependTo(container);
const tests = [];
const controls = [];
function control(label, element) {
  const field = $(element).css({display:'block', width:'10em'}).on('input change', () => table.draw());
  $('<label>').text(label).append(field).appendTo(bar);
  controls.push(field);
  return field[0];
}
filterTypes.forEach((type, i) => {
  if (!type) return;
  const name = table.column(i).header().textContent;
  if (type === 'number') {
    const low = control(name + ' min', '<input type="number" step="any">');
    const high = control(name + ' max', '<input type="number" step="any">');
    tests.push(row => (!low.value && !high.value) ||
      (row[i] != null && row[i] !== '' && (!low.value || +row[i] >= low.valueAsNumber) &&
      (!high.value || +row[i] <= high.valueAsNumber)));
  } else if (type === 'select') {
    const select = control(name, '<select>');
    select.add(new Option('All', ''));
    table.column(i).data().unique().sort().each(value => {
      if (value != null && value !== '') select.add(new Option(decode(value), String(value)));
    });
    tests.push(row => !select.value || String(row[i]) === select.value);
  } else {
    const input = control(name, '<input type="search">');
    tests.push(row => !input.value || decode(row[i]).toLowerCase().includes(input.value.toLowerCase()));
  }
});
// DT escapes text cells before serialization. Decode entities for literal searches.
function decode(value) {
  const box = document.createElement('textarea');
  box.innerHTML = value == null ? '' : String(value);
  return box.value;
}
const filters = $.fn.dataTable.ext.search;
const matches = (settings, data, index, row) =>
  settings.nTable !== table.table().node() || tests.every(test => test(row));
filters.push(matches);
$('<button type="button">Clear filters</button>').appendTo(bar).on('click', () => {
  controls.forEach(field => field.val(''));
  table.draw();
});
const observer = new ResizeObserver(() => {
  if (container.offsetWidth) table.columns.adjust();
});
observer.observe(container);
table.on('destroy.dt', () => {
  observer.disconnect();
  filters.splice(filters.indexOf(matches), 1);
});
