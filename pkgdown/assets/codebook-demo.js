// The study definitions and all inferential results come from tools/build-codebook-demo.R.
(() => {
  const demo = document.getElementById("sdr-demo");
  if (!demo) return;
  const {original, study, results, groups, totals} = JSON.parse(demo.dataset.study);
  const field = id => demo.querySelector("#cb-" + id);
  const tabs = [...demo.querySelectorAll("[data-var]")];
  const controls = {Label: field("label"), Type: field("type"),
    MissingCode: field("missing"), Category: field("category")};
  const suggestions = {
    wait: ["MissingCode", "999 means the wait time wasn’t recorded. It’s being counted as a 999-minute wait.",
      "Mark 999 as missing", "Only the wait time is missing. This participant still contributes to the other comparisons."],
    visit: ["Type", "1 = in person, 2 = phone and 3 = video. These numbers are codes. Their mean has no clinical meaning.",
      "Use categories", "The comparison now asks whether the mix of in-person, phone and video visits differs by clinic."],
    age: ["Label", "Was age recorded at enrollment or at the visit? The team confirmed it was age at the visit, in years.",
      "Clarify the label", "Check the label on the figure and table. Changing the wording leaves the numbers alone."],
    fatigue: ["Category", "The team wants fatigue grouped with the other symptom measures. Change its category to Symptoms.",
      "Move to Symptoms", "Fatigue now belongs to Symptoms. The measurements and test are unchanged."]
  };
  const categoryColors = {Visits: "#0C5F68", Demographics: "#641B68", Symptoms: "#C2185B"};
  for (const name of new Set(study.map(row => row.Category))) {
    controls.Category.add(new Option(name, name));
  }
  let book, selected, previous;
  const corrected = i => {
    const key = suggestions[book[i].Variable][0];
    return book[i][key] === study[i][key];
  };

  // Plot the same observations that went into the R comparison. Keep 999 in
  // its own bin so the distribution of actual wait times remains readable.
  function draw(variable, result, label) {
    const chart = field("chart");
    const categorical = !!result.levels;
    let bins, values;
    if (categorical) {
      bins = result.levels;
      values = result.points.map((counts, i) => counts.map(n => Math.round(100 * n / result.n[i])));
    } else {
      const ranges = {
        wait: [[10,19], [20,29], [30,39], [40,49]],
        visit: [[1,1], [2,2], [3,3]],
        age: [[20,29], [30,39], [40,49], [50,59], [60,69], [70,79]],
        fatigue: [[0,2], [3,5], [6,8], [9,10]]
      }[variable];
      if (result.points.some(row => row.includes(999))) ranges.push([999,999]);
      bins = ranges.map(([a,b]) => a === b ? String(a) : a + "–" + b);
      values = result.points.map(row => ranges.map(([a,b]) =>
        row.filter(x => x >= a && x <= b).length));
    }
    const max = Math.max(...values.flat());
    const unit = categorical ? "%" : "";
    const figure = document.createElement("div");
    figure.className = "cb-bars";
    figure.setAttribute("role", "img");
    figure.setAttribute("aria-label", label + ". " + bins.map((bin, j) =>
      bin + ": " + groups.map((g, i) => g + " " + values[i][j] + unit).join(", ")).join(". "));
    bins.forEach((bin, j) => {
      const pair = document.createElement("div");
      pair.className = "cb-pair";
      for (const row of values) {
        const bar = document.createElement("span");
        bar.style.height = (row[j] / max * 100) + "%";
        const value = document.createElement("b");
        value.textContent = row[j] + unit;
        bar.append(value);
        pair.append(bar);
      }
      const tick = document.createElement("small");
      tick.textContent = bin;
      if (bin === "999") tick.className = "cb-outlier";
      pair.append(tick);
      figure.append(pair);
    });
    const axis = document.createElement("div");
    axis.textContent = label;
    const legend = document.createElement("div");
    legend.className = "cb-legend";
    legend.textContent = categorical ? "Percent of participants" : "Participants";
    for (const name of groups) {
      const item = document.createElement("span");
      item.textContent = name;
      legend.append(item);
    }
    chart.replaceChildren(legend, figure, axis);
  }

  function summarize(result, label) {
    const table = field("summary");
    table.replaceChildren();
    table.setAttribute("aria-label", label + " by clinic");
    const header = table.createTHead().insertRow();
    for (const name of [result.levels ? "n (%)" : "Participants", ...groups]) {
      const th = document.createElement("th");
      th.scope = "col";
      th.textContent = name;
      header.append(th);
    }
    const body = table.createTBody();
    function row(name, values) {
      const tr = body.insertRow();
      const th = document.createElement("th");
      th.scope = "row";
      th.textContent = name;
      tr.append(th);
      for (const v of values) tr.insertCell().textContent = v;
    }
    row("Included", result.n);
    if (result.levels) {
      result.levels.forEach((name, i) => row(name, result.stats.map(s => s[i])));
    } else {
      row("Missing", result.n.map((n,i) => totals[i] - n));
      row("Mean (SD)", result.stats.map(s => s[0]));
    }
  }

  function render() {
    const item = book[selected];
    const variable = item.Variable;
    const [key, advice, action, feedback] = suggestions[variable];
    const done = corrected(selected);
    const invalid = i => !corrected(i) && ["MissingCode", "Type"].includes(suggestions[book[i].Variable][0]);
    const result = results[variable + (done && results[variable + "Clean"] ? "Clean" : "")];
    const label = item.Label.trim() || original[selected].Label;
    tabs.forEach((tab,i) => {
      tab.setAttribute("aria-pressed", String(i === selected));
      tab.classList.toggle("cb-done", corrected(i));
      tab.classList.toggle("cb-warning", invalid(i));
      tab.setAttribute("aria-label", tab.textContent + (corrected(i) ? ", suggestion applied" :
        invalid(i) ? ", check the coding" : ", review"));
    });
    for (const [name, control] of Object.entries(controls)) {
      const value = item[name] || "";
      if (control.value !== value) control.value = value;
      control.closest("label").classList.toggle("cb-target", key === name && !done);
    }
    controls.Type.disabled = variable !== "visit";
    controls.MissingCode.disabled = variable !== "wait";
    demo.classList.toggle("cb-resolved", done);
    demo.classList.toggle("cb-invalid", invalid(selected));
    field("status").textContent = done ? "Change applied" :
      (invalid(selected) ? "Check the coding" : "Note from the study team");
    field("advice").textContent = done ? feedback : advice;
    if (variable === "wait" && done) {
      const mean = r => r.stats[0][0].split(" ")[0];
      field("advice").textContent = "Clinic A’s mean fell from " + mean(results.wait) +
        " to " + mean(result) + " minutes. " + feedback;
    }
    field("apply").textContent = done ? "Undo suggestion" : action;
    field("heading").textContent = label;
    field("group").textContent = item.Category;
    field("group").style.setProperty("--cb-color", categoryColors[item.Category]);
    draw(variable, result, label);
    summarize(result, label);
    field("method").textContent = result.test;
    field("prob").textContent = result.p < 0.001 ? "p < 0.001" : "p = " + result.p.toFixed(3);
    field("effect").textContent = (result.effectName === "|d|" ? "Cohen’s |d|" : result.effectName)
      + " = " + result.effect.toFixed(2);
    let explanation = "Welch’s t-test compares the two clinic means without assuming equal variances.";
    if (variable === "wait") {
      explanation = done ?
        "The direction reversed. The average recorded wait was about six minutes shorter at Clinic A. Welch’s t-test compares the two means." :
        "One missing value code makes the average wait look longer at Clinic A. Check the code before interpreting this test.";
    } else if (variable === "visit") {
      explanation = done ?
        "Video visits were twice as common at Clinic B. The chi-squared test considers all three visit types together. All expected counts are at least five." :
        "The test compares mean visit codes. Renumbering the same visit types could change this result.";
    }
    field("explain").textContent = explanation;
  }

  function reset() {
    book = original.map(item => ({...item}));
    previous = original.map(item => ({...item}));
    selected = 0;
    render();
  }
  tabs.forEach(tab => tab.addEventListener("click", () => {
    selected = book.findIndex(item => item.Variable === tab.dataset.var);
    render();
  }));
  for (const [name, control] of Object.entries(controls)) {
    control.addEventListener(name === "Label" ? "input" : "change", () => {
      previous[selected][name] = original[selected][name];
      book[selected][name] = control.value;
      render();
    });
  }
  field("apply").addEventListener("click", () => {
    const key = suggestions[book[selected].Variable][0];
    if (corrected(selected)) {
      book[selected][key] = previous[selected][key];
    } else {
      previous[selected][key] = book[selected][key];
      book[selected][key] = study[selected][key];
    }
    render();
  });
  field("reset").addEventListener("click", reset);
  reset();
  demo.hidden = false;
})();
