document.addEventListener("DOMContentLoaded", () => {
  const filter = document.getElementById("sdr-filter");
  if (!filter) return;
  const query = document.getElementById("sdr-query");
  const topics = document.querySelectorAll(".sdr-topics a");
  const sections = Array.from(document.querySelectorAll(".sdr-section"));
  const entries = sections.map(section => Array.from(section.querySelectorAll(".sdr-figure"),
    card => ({card, text: [section.querySelector("h3"), card.querySelector("h4"),
      card.querySelector("code")].map(node => node.textContent).concat(card.querySelector("img").alt).join(" ").toLowerCase()})));
  const update = () => {
    const words = query.value.trim().toLowerCase().split(/\s+/);
    let count = 0;
    entries.forEach((group, i) => {
      const previous = count;
      group.forEach(({card, text}) => {
        card.hidden = !words.every(word => text.includes(word));
        if (!card.hidden) count++;
      });
      sections[i].hidden = topics[i].hidden = count === previous;
    });
    document.getElementById("sdr-count").textContent = count === 1 ? "1 figure" :
      count ? count + " figures" : "No matching figures. Try another search.";
  };
  query.addEventListener("input", update);
  filter.hidden = false;
  update();
});
