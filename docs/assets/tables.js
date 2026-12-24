/* A box over each long table that keeps the rows holding what is typed in it.

   The reference has tables of forty and fifty rows, and a reader comes to one
   of them for one row: the option that sets a colour, the flag that reads a
   file. Without this script the tables are there in full. */
(function () {
  "use strict";

  var LONG = 15;

  /* One spelling for the words written two ways, so either finds both. */
  function plain(text) {
    return text.toLowerCase().replace(/colour/g, "color").replace(/\s+/g, " ");
  }

  function sift(table) {
    var rows = Array.prototype.slice.call(table.tBodies[0].rows);
    if (rows.length < LONG) return;
    var texts = rows.map(function (row) { return plain(row.textContent); });
    var head = table.tHead ? plain(table.tHead.rows[0].cells[0].textContent).trim() : "row";

    var box = document.createElement("div");
    box.className = "k-sift";
    var input = document.createElement("input");
    input.type = "search";
    input.placeholder = "Find a word in these " + rows.length + " rows";
    input.setAttribute("aria-label", input.placeholder + ", by " + head + " or what it does");
    var count = document.createElement("span");
    count.setAttribute("aria-live", "polite");
    box.append(input, count);

    input.addEventListener("input", function () {
      var words = plain(input.value).split(" ").filter(Boolean);
      var kept = 0;
      rows.forEach(function (row, at) {
        var keep = words.every(function (word) { return texts[at].indexOf(word) >= 0; });
        row.hidden = !keep;
        if (keep) kept++;
      });
      count.textContent = !words.length ? ""
        : kept ? kept + " of " + rows.length
        : "none: try another word";
    });

    /* The theme wraps a table in a box that scrolls sideways. */
    var frame = table.closest(".md-typeset__scrollwrap") || table;
    frame.parentNode.insertBefore(box, frame);
  }

  function start() {
    Array.prototype.forEach.call(document.querySelectorAll(".md-content .md-typeset table"), function (table) {
      if (table.tBodies.length && !table.closest(".highlight")) sift(table);
    });
  }

  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", start);
  else start();
})();
