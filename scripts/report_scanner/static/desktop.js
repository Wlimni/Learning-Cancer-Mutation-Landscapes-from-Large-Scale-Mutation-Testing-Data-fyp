"use strict";

const byId = (id) => document.getElementById(id);
const form = byId("review-form");
const findingRows = byId("finding-rows");
const geneSymbols = new Map();
let edited = false;
let draft = null;
const uploadForm = byId("upload-form");
const filePicker = byId("report-file");
let selectedReport = null;
let pairing = "";
let draftLoaded = false;
let resultsLoaded = false;
let reportSnapshot = null;
let actionPending = false;
let requestRevision = 0;
let toastTimer;
let toastReturnFocus;
let serverError = "";
let statusFailed = false;
const exportPdf = byId("export-pdf");
const reportPane = byId("pane-report");
const reportTab = byId("tab-report");
const reportHint = byId("report-hint");
const lookupProgress = byId("lookup-progress");
const dnaLoader = byId("dna-loader");
let skeletonTimer;
let loadingState = "";
const resetDialog = byId("reset-dialog");
const lookupActions = byId("lookup-actions");
let lookupSubmitted = false;
const toast = byId("feedback-toast");
const dismissToast = byId("dismiss-toast");

function message(id, text) {
  const element = byId(id);
  if (element.textContent !== text) element.textContent = text;
  element.hidden = !text;
}

function closeToast() {
  window.clearTimeout(toastTimer);
  if (document.activeElement === dismissToast) toastReturnFocus?.focus();
  toast.classList.remove("is-visible");
  dismissToast.hidden = true;
  if (reportPane) {
    byId("lookup-announcement").textContent = "";
    byId("error-announcement").textContent = "";
  } else {
    byId("toast-message").textContent = "";
  }
}

function scheduleToastDismissal() {
  window.clearTimeout(toastTimer);
  if (toast.dataset.tone !== "progress" && toast.classList.contains("is-visible") &&
      !toast.matches(":hover, :focus-within")) {
    toastTimer = window.setTimeout(closeToast, 6000);
  }
}

function showError(id, text) {
  message(id, lookupProgress ? "" : text);
  showToast(text, "error");
}

function showToast(text, tone) {
  toastReturnFocus = document.activeElement === dismissToast ? toastReturnFocus : document.activeElement;
  byId("toast-message").textContent = text;
  if (reportPane) {
    toast.dataset.tone = tone;
    const icon = byId("toast-icon");
    (icon.querySelector(".notice-glyph") || icon).textContent = tone === "error" ? "!" : tone === "info" ? "i" : "";
    byId("error-announcement").textContent = tone === "error" ? text : "";
    byId("lookup-announcement").textContent = tone === "error" ? "" : text;
  }
  dismissToast.hidden = false;
  toast.classList.add("is-visible");
  scheduleToastDismissal();
}

dismissToast.addEventListener("click", closeToast);
toast.addEventListener("pointerenter", () => window.clearTimeout(toastTimer));
toast.addEventListener("pointerleave", scheduleToastDismissal);
toast.addEventListener("focusin", () => window.clearTimeout(toastTimer));
toast.addEventListener("focusout", () => window.setTimeout(scheduleToastDismissal, 0));
toast.addEventListener("keydown", (event) => {
  if (event.key === "Escape") closeToast();
});

async function post(path, data) {
  const response = await fetch(path, {
    method: "POST",
    headers: {"Content-Type": "application/json"},
    body: JSON.stringify(data),
  });
  if (!response.ok) {
    const body = await response.json().catch(() => ({}));
    throw new Error(body.error || "The request failed. Please try again.");
  }
}

function addTable(container, title, headings, rows, empty) {
  const section = document.createElement("section");
  container.append(section);
  const heading = document.createElement("h3");
  heading.textContent = title;
  section.append(heading);
  if (!rows.length) {
    const text = document.createElement("p");
    text.textContent = empty;
    section.append(text);
    return;
  }
  const wrap = document.createElement("div");
  wrap.className = "table-wrap";
  const table = document.createElement("table");
  table.createTHead().insertRow().append(...headings.map((value) => {
    const cell = document.createElement("th");
    cell.scope = "col";
    cell.textContent = value;
    return cell;
  }));
  const body = table.createTBody();
  for (const values of rows) {
    const row = body.insertRow();
    values.forEach((value) => {
      const cell = row.insertCell();
      cell.textContent = value;
    });
  }
  wrap.append(table);
  section.append(wrap);
}

function setExportAvailable(available) {
  exportPdf.hidden = exportPdf.disabled = !available;
  if (reportPane) {
    if (reportTab.hasAttribute("aria-disabled")) {
      reportTab.setAttribute("aria-disabled", String(!available));
      if (!available && reportTab.getAttribute("aria-selected") === "true") showTab("findings");
    } else if (reportHint) {
      reportTab.disabled = !available;
      reportHint.hidden = available;
      if (available) reportTab.removeAttribute("aria-describedby");
      else reportTab.setAttribute("aria-describedby", "report-hint");
      if (!available && reportTab.getAttribute("aria-selected") === "true") showTab("findings");
    } else {
      byId("workflow-empty").hidden = available;
    }
    reportStage.hidden = !available;
  }
}

function setRunCompleted(completed) {
  byId("run").dataset.settled = String(completed);
  updateRunLabel();
}

function updateRunLabel() {
  const run = byId("run");
  byId("run-label").textContent = run.dataset.busy === "true" ? "Searching GENIE…"
    : run.dataset.settled === "true" ? "Rerun GENIE lookup" : "Run GENIE lookup";
}

exportPdf?.addEventListener("click", () => {
  const previousTitle = document.title;
  document.title = "GENIE Lookup Report";
  try {
    window.print();
  } finally {
    document.title = previousTitle;
  }
});

const reportStage = byId("ep-report");
const firstPage = reportStage.querySelector(".page");

// Keep the paper at A4 dimensions so the preview and print use the same line breaks.
new ResizeObserver(([entry]) => {
  if (entry.contentRect.width && firstPage.offsetWidth) {
    reportStage.style.setProperty("--preview-scale", Math.min(1, entry.contentRect.width / firstPage.offsetWidth));
  }
}).observe(reportStage);

function clearReportPages() {
  for (const page of reportStage.querySelectorAll(".continuation-page")) page.remove();
  firstPage.querySelector(".page-number").textContent = "";
}

function continuationPage() {
  const page = document.createElement("article");
  page.className = "page continuation-page";
  const body = document.createElement("div");
  body.className = "report-body result-tables";
  const footer = firstPage.querySelector(".report-foot").cloneNode(true);
  footer.querySelector("[id]").removeAttribute("id");
  page.append(body, footer);
  reportStage.append(page);
  return body;
}

function reportOverflows(container) {
  const body = container.closest(".report-body");
  return body.scrollHeight > body.clientHeight + 1;
}

function paginateResults(panel) {
  clearReportPages();
  const sections = [...panel.children];
  panel.replaceChildren();
  let current = panel;
  for (const section of sections) {
    current.append(section);
    if (!reportOverflows(current)) continue;
    const table = section.querySelector("table");
    if (!table) {
      current = continuationPage();
      current.append(section);
      continue;
    }

    let tbody = table.tBodies[0];
    const rows = [...tbody.rows];
    tbody.replaceChildren();
    let fragment = section;
    for (const [index, row] of rows.entries()) {
      tbody.append(row);
      if (!reportOverflows(current)) continue;

      // Leave complete rows on this page and repeat the heading and columns on the next.
      row.remove();
      if (!tbody.rows.length) fragment.remove();
      current = continuationPage();
      fragment = section.cloneNode(false);
      const heading = section.querySelector("h3").cloneNode(true);
      if (index) heading.textContent += " (continued)";
      const wrap = table.parentElement.cloneNode(false);
      const nextTable = table.cloneNode(false);
      nextTable.append(table.tHead.cloneNode(true), document.createElement("tbody"));
      wrap.append(nextTable);
      fragment.append(heading, wrap);
      current.append(fragment);
      tbody = nextTable.tBodies[0];
      tbody.append(row);
    }
  }
  const pages = [...reportStage.querySelectorAll(".page")];
  pages.forEach((page, i) => {
    page.querySelector(".page-number").textContent = `Page ${i + 1} of ${pages.length}`;
  });
}

const SMALL_TESTED_COHORT = 100;

function comparisonFrequency(observed, tested, pct) {
  if (!tested) return "No jointly tested patients";
  const rate = pct > 0 && pct < 0.01 ? "<0.01%" : pct.toFixed(2) + "%";
  const sparse = tested < SMALL_TESTED_COHORT ? " · Small cohort" : "";
  return `${observed.toLocaleString()} / ${tested.toLocaleString()} (${rate})${sparse}`;
}

function showResults(results) {
  reportSnapshot = results;
  updateSummary();
  const panel = byId("result-tables");
  panel.replaceChildren();
  const date = new Date(results.generated_at);
  byId("foot-date").textContent = Number.isNaN(date.getTime()) ? "" : `Generated ${date.toLocaleDateString()}`;
  addTable(panel, "Observed combinations", ["Size", "Findings", "Patients observed", "Jointly tested", "Frequency"],
    results.combinations.map((r) => [r.size, r.combination.join(" + "), r.n_observed, r.n_tested, r.pct.toFixed(2) + "%"]),
    "No combinations met the minimum observed count.");
  if (results.total_combinations > results.combinations.length) {
    const text = document.createElement("p");
    text.textContent = `Showing ${results.combinations.length} of ${results.total_combinations} combinations. Increase the minimum count to narrow the results.`;
    panel.append(text);
  }
  addTable(panel, "Other cancer types",
    ["Findings", `${results.cancer_type} observed / tested`, "Other cancer type", "Other observed / tested"],
    results.other_cancers.map((r) => [
      r.combination.join(" + "),
      comparisonFrequency(r.selected_observed, r.selected_tested, r.selected_pct),
      r.other_cancer,
      comparisonFrequency(r.other_observed, r.other_tested, r.other_pct),
    ]),
    results.other_cancers_limited
      ? "Too many cross-cancer comparisons. Raise Min. patients to show this section."
      : "No other cancer types met the count threshold with a higher frequency or unavailable selected-cohort coverage.");
  if (results.other_cancers.length) {
    const note = document.createElement("p");
    note.textContent = `Shows higher observed frequencies and combinations with no testing coverage in the selected cohort. Small cohort means fewer than ${SMALL_TESTED_COHORT} jointly tested patients. Differences are descriptive.`;
    panel.append(note);
  }
  if (results.total_other_cancers > results.other_cancers.length) {
    const note = document.createElement("p");
    note.textContent = `Showing ${results.other_cancers.length} of ${results.total_other_cancers} cross-cancer comparisons.`;
    panel.append(note);
  }
  addTable(panel, "Phase 2 gene-pair evidence", ["Gene pair", "Direction", "q-value", "Replicated"],
    results.phase2_pairs.map((r) => [r.Gene_A + " + " + r.Gene_B, r.direction, r.q_value.toPrecision(3), r.replicated ? "Yes" : "No"]),
    "No Phase 2 candidates matched the submitted genes.");
  addTable(panel, "Individual findings", ["Finding", "Report group", "Patients observed", "Tested"],
    results.findings.map((r) => [r.finding, r.report_group, r.n_observed, r.n_tested]),
    "No findings were available.");
  byId("empty-state").hidden = true;
  byId("results").hidden = false;
  const previewScale = reportStage.style.getPropertyValue("--preview-scale");
  reportStage.style.setProperty("--preview-scale", "1");
  try {
    paginateResults(panel);
  } finally {
    if (previewScale) reportStage.style.setProperty("--preview-scale", previewScale);
    else reportStage.style.removeProperty("--preview-scale");
  }
}

let rowCounter = 0;
function addFinding(group = "driver", gene = "", alteration = "") {
  const row = byId("finding-row").content.firstElementChild.cloneNode(true);
  row.querySelector(".gene").value = gene;
  row.querySelector(".alteration").value = alteration;
  const name = `group-${rowCounter++}`; // one radio set per row
  for (const radio of row.querySelectorAll(".grp")) {
    radio.name = name;
    radio.checked = radio.value === group;
  }
  findingRows.append(row);
  updateSummary();
  return row;
}

const rowGroup = (row) => row.querySelector(".grp:checked")?.value ?? "driver";

// Live preview of what will be searched, shown on the report page.
function updateSummary() {
  const cancer = byId("cancer").value.trim();
  const minimum = byId("minimum").value || "1";
  const inputFindings = [...findingRows.children].flatMap((row) => {
    const gene = row.querySelector(".gene").value.trim();
    if (!gene) return [];
    const detail = row.querySelector(".alteration").value.trim();
    return [{finding: [gene, detail].filter(Boolean).join(" "), report_group: rowGroup(row)}];
  });
  const distinct = new Set(inputFindings.map(({finding}) => finding.replace(/ p\./, " ").toUpperCase()));
  byId("run").dataset.ready = String(Boolean(cancer) && distinct.size >= 2 && byId("minimum").validity.valid);

  const reportCancer = reportSnapshot?.cancer_type ?? cancer;
  const findings = reportSnapshot?.findings ?? inputFindings;
  const sumCancer = byId("sum-cancer");
  sumCancer.textContent = reportCancer || "Not set";
  sumCancer.classList.toggle("empty", !reportCancer);
  byId("sum-min").textContent = reportSnapshot?.min_observed ?? minimum;
  const chips = byId("sum-chips");
  chips.replaceChildren();
  for (const {finding, report_group} of findings) {
    const chip = document.createElement("span");
    chip.className = `chip chip-${report_group.includes("driver") ? "driver" : "uncertain"}`;
    const findingLabel = document.createElement("span");
    findingLabel.textContent = finding;
    const dot = document.createElement("i");
    dot.setAttribute("aria-hidden", "true");
    chip.append(dot, findingLabel);
    chips.append(chip);
  }
  byId("sum-count").textContent = findings.length;
}

function clearEditor() {
  form.reset();
  clearValidation();
  findingRows.replaceChildren();
  addFinding();
  addFinding("uncertain");
  edited = false;
  draft = null;
  byId("import-draft").hidden = true;
  message("error", "");
  closeToast();
  message("review-note", "");
  updateSummary();
}

function reviewMessage(text, warning = false) {
  byId("review-note").classList.toggle("note-warning", warning);
  message("review-note", text);
}

function importDraft(keepEntries = false) {
  if (!draft) return;
  const findingKey = (gene, detail) => `${gene.trim()} ${detail.trim().replace(/^p\./i, "")}`.toUpperCase();
  const existing = new Set();
  if (keepEntries) {
    for (const row of [...findingRows.children]) {
      const gene = row.querySelector(".gene").value.trim();
      const detail = row.querySelector(".alteration").value.trim();
      if (gene || detail) existing.add(findingKey(gene, detail));
      else row.remove();
    }
  } else {
    findingRows.replaceChildren();
  }
  if ((!keepEntries || !byId("cancer").value.trim()) && draft.cancer_type) {
    byId("cancer").value = draft.cancer_type;
  }
  for (const [group, findings] of [["driver", draft.drivers], ["uncertain", draft.uncertain]]) {
    for (const finding of findings) {
      const [gene, ...detail] = finding.trim().split(/\s+/);
      const alteration = detail.join(" ");
      const key = findingKey(gene, alteration);
      if (keepEntries && existing.has(key)) continue;
      addFinding(group, gene, alteration);
      if (keepEntries) existing.add(key);
    }
  }
  if (!findingRows.children.length) addFinding();
  updateSummary();
  edited = false;
  byId("import-draft").hidden = true;
  if (reportPane) return;
  const hasFindings = draft.drivers.length || draft.uncertain.length;
  reviewMessage(hasFindings
    ? `${draft.method} extracted a draft. Check each finding and report group before running the lookup.`
    : "No findings were recognized. Enter them here or start a new session to scan a clearer report.", !hasFindings);
}

async function loadOptions() {
  try {
    const response = await fetch("/api/options");
    if (!response.ok) return;
    const {genes, cancer_types} = await response.json();
    for (const gene of genes) {
      geneSymbols.set(gene.toUpperCase(), gene);
    }
    for (const cancer of cancer_types) byId("cancer-types").append(new Option(cancer, cancer));
    if (document.activeElement.matches(".gene")) suggestGenes(document.activeElement);
  } catch {
    // The editor still accepts typed gene symbols when suggestions are unavailable.
  }
}

function suggestGenes(input, openPicker = false) {
  const prefix = input.value.trim().toUpperCase();
  const options = byId("gene-options");
  options.replaceChildren();
  if (!lookupProgress && prefix.length < 2) return;
  const limit = lookupProgress ? 60 : 12;
  for (const [key, gene] of geneSymbols) {
    if (key.startsWith(prefix)) options.append(new Option(gene, gene));
    if (options.children.length >= limit) break;
  }
  if (openPicker) {
    input.focus();
    input.showPicker?.();
  }
}

findingRows.addEventListener("focusin", (event) => {
  if (event.target.matches(".gene")) suggestGenes(event.target);
});

function collectFindings() {
  const findings = {driver: [], uncertain: []};
  for (const row of findingRows.children) {
    const geneInput = row.querySelector(".gene");
    const entered = geneInput.value.trim();
    const detail = row.querySelector(".alteration").value.trim();
    if (!entered && !detail) continue;
    if (!entered) {
      flagField(geneInput, "Enter the gene for this alteration.");
      return null;
    }
    const gene = geneSymbols.get(entered.toUpperCase()) ?? entered;
    findings[rowGroup(row)].push([gene, detail].filter(Boolean).join(" "));
  }
  return findings;
}

function flagField(field, text) {
  showTab("findings");
  field.setAttribute("aria-invalid", "true");
  if (lookupProgress) {
    showError("error", text);
  } else {
    field.setAttribute("aria-describedby", "error");
    showError("error", text);
  }
  field.focus();
  toastReturnFocus = field;
}

function clearValidation() {
  for (const field of form.querySelectorAll('[aria-invalid="true"]')) {
    field.removeAttribute("aria-invalid");
    field.removeAttribute("aria-describedby");
  }
}

function findingsChanged() {
  const field = form.querySelector('[aria-invalid="true"]');
  if (field?.matches(".gene") && field.isConnected && !field.value.trim() &&
      field.closest(".finding-row").querySelector(".alteration").value.trim()) return;
  if (field && !field.matches(".gene") && !field.validity.valid) return;
  clearValidation();
  message("error", "");
  closeToast();
}

form.addEventListener("input", (event) => {
  edited = true;
  updateSummary();
  if (event.target.matches(".gene")) suggestGenes(event.target);
  findingsChanged();
});

byId("add-finding").addEventListener("click", () => {
  edited = true;
  addFinding().querySelector(".gene").focus();
});

findingRows.addEventListener("click", (event) => {
  const picker = event.target.closest(".pick-gene");
  if (picker) {
    suggestGenes(picker.parentElement.querySelector(".gene"), true);
    return;
  }
  const button = event.target.closest(".remove-row");
  if (!button) return;
  edited = true;
  const row = button.closest(".finding-row");
  const next = row.nextElementSibling || row.previousElementSibling;
  row.remove();
  findingsChanged();
  updateSummary();
  (next?.querySelector(".gene") || byId("add-finding")).focus();
});

byId("import-draft").addEventListener("click", () => {
  importDraft();
  findingsChanged();
  byId("cancer").focus();
});

const tabs = [...document.querySelectorAll(".ep-tab")];
function showTab(name) {
  if (name === "report" && (reportTab.disabled || reportTab.getAttribute("aria-disabled") === "true")) return;
  for (const tab of tabs) {
    const on = tab.dataset.t === name;
    tab.classList.toggle("ep-on", on);
    tab.setAttribute("aria-selected", String(on));
    tab.tabIndex = on ? 0 : -1;
    const pane = byId(tab.getAttribute("aria-controls"));
    pane.classList.toggle("ep-on", on);
    if (pane === reportPane) pane.hidden = !on;
  }
  if (reportPane) lookupActions.hidden = name !== "findings";
  if (lookupProgress) lookupProgress.hidden = name !== "findings" || byId("run").dataset.busy !== "true";
}
for (const tab of tabs) {
  tab.addEventListener("click", () => {
    if (tab.getAttribute("aria-disabled") === "true") {
      showToast("Run a lookup to unlock the Report tab.", "info");
      return;
    }
    showTab(tab.dataset.t);
  });
}
byId("edit-findings")?.addEventListener("click", () => {
  showTab("findings");
  byId("cancer").focus();
});
byId("tab-import").parentElement.addEventListener("keydown", (event) => {
  const focusableTabs = tabs.filter(tab => !tab.disabled);
  const index = focusableTabs.indexOf(event.target);
  if (index < 0 || !["ArrowLeft", "ArrowRight", "Home", "End"].includes(event.key)) return;
  event.preventDefault();
  const next = event.key === "Home" ? focusableTabs[0] : event.key === "End" ? focusableTabs.at(-1)
    : focusableTabs[(index + (event.key === "ArrowRight" ? 1 : focusableTabs.length - 1)) % focusableTabs.length];
  showTab(next.dataset.t);
  next.focus();
});

// Drag the panel edge to resize it, like the report editor.
const panel = byId("ep-panel");
byId("ep-drag").addEventListener("pointerdown", (event) => {
  event.preventDefault();
  const handle = event.currentTarget;
  handle.classList.add("ep-dragging");
  handle.setPointerCapture(event.pointerId);
  const move = (e) => panel.style.setProperty("--pw", `${Math.round(e.clientX)}px`);
  const stop = () => {
    handle.classList.remove("ep-dragging");
    handle.removeEventListener("pointermove", move);
    handle.removeEventListener("pointerup", stop);
  };
  handle.addEventListener("pointermove", move);
  handle.addEventListener("pointerup", stop);
});

if (!reportPane) {
  fetch("/static/dna-trail.svg")
    .then((response) => response.ok ? response.text() : "")
    .then((source) => {
      const svg = new DOMParser().parseFromString(source, "image/svg+xml").documentElement;
      if (svg.localName !== "svg") return;
      svg.setAttribute("aria-hidden", "true");
      svg.classList.add("header-dna");
      for (const trail of svg.querySelectorAll(".dna-trail")) trail.remove();
      document.querySelector(".ep-hd").prepend(svg);
    })
    .catch(() => { /* Header art is optional. */ });
}

function setLoading(label = "", state = "") {
  const running = state === "running";
  const run = byId("run");
  if (lookupProgress) {
    if (state !== loadingState) {
      window.clearTimeout(skeletonTimer);
      byId("lookup-skeleton").hidden = true;
      if (dnaLoader) {
        dnaLoader.hidden = true;
        byId("dna-loader-label").textContent = label;
        byId("lookup-announcement").textContent = label;
        if (label) {
          skeletonTimer = window.setTimeout(() => {
            dnaLoader.hidden = false;
            byId("lookup-skeleton").hidden = !running;
          }, 180);
        }
      } else if (label) {
        showToast(label, "progress");
        if (running) skeletonTimer = window.setTimeout(() => { byId("lookup-skeleton").hidden = false; }, 180);
      } else if (toast.dataset.tone === "progress") {
        closeToast();
      }
      loadingState = state;
    }
    lookupProgress.hidden = !running || lookupActions.hidden;
    if (reportHint && reportTab.disabled) message("report-hint", running
      ? "Report unlocks when the lookup finishes." : "Run a lookup to unlock the Report tab.");
  }
  if (label) message("status", label);
  byId("status").dataset.busy = String(Boolean(label));
  run.dataset.busy = String(running);
  byId("scan-report").textContent = state === "extracting" ? "Scanning report…" : "Scan report";
  updateRunLabel();
  byId("results").setAttribute("aria-busy", String(Boolean(label)));
}

async function refresh() {
  const revision = requestRevision;
  try {
    const response = await fetch("/api/status", {cache: "no-store"});
    if (!response.ok) throw new Error("The laptop server is unavailable.");
    const data = await response.json();
    if (revision !== requestRevision) return;
    statusFailed = false;
    if (pairing !== data.pairing) {
      serverError = "";
      lookupSubmitted = false;
      pairing = data.pairing;
      byId("qr").src = "/qr.svg?" + encodeURIComponent(pairing);
      byId("phone-link").href = data.phone_url;
      reportSnapshot = null;
      clearReportPages();
      byId("foot-date").textContent = "";
      clearEditor();
      showTab("import");
      byId("empty-state").hidden = false;
      uploadForm.reset();
      selectReport(null);
      byId("results").hidden = true;
      draftLoaded = resultsLoaded = false;
      setRunCompleted(false);
      setExportAvailable(false);
      if (reportPane) message("reset-error", "");
    }
    const status = {
      waiting: reportPane ? "" : "Import a report or enter findings manually.",
      extracting: "Extracting report findings…",
      review: "Ready for review",
      running: "Searching GENIE…",
      complete: reportPane ? "" : "Lookup complete",
    };
    if (!actionPending) {
      message("status", status[data.state]);
      setLoading(["running", "extracting"].includes(data.state) ? status[data.state] : "", data.state);
    }
    const acceptingReport = ["waiting", "extracting"].includes(data.state);
    byId("phone-intake").hidden = data.state !== "waiting";
    byId("phone-link").hidden = data.expired;
    const renewPhoneLink = byId("renew-phone-link");
    if (renewPhoneLink) renewPhoneLink.hidden = !data.expired;
    message("phone-help", data.expired
      ? (renewPhoneLink ? "This QR code has expired." : "Phone link expired. Select New for a new QR code.")
      : "Scan on the same Wi-Fi.");
    uploadForm.hidden = !acceptingReport;
    const hasScannedFindings = data.draft?.drivers.length || data.draft?.uncertain.length;
    if (!reportPane) {
      byId("import-done").hidden = acceptingReport || !hasScannedFindings;
    }
    byId("upload-fields").disabled = data.state !== "waiting" || actionPending;
    byId("reset").disabled = ["extracting", "running"].includes(data.state) || actionPending;
    const busy = ["extracting", "running"].includes(data.state) || actionPending;
    byId("review-fields").disabled = busy;
    byId("run").disabled = busy;
    byId("import-draft").disabled = busy;
    setExportAvailable(data.state === "complete" && Boolean(data.results) && !busy);
    if (data.draft && !draftLoaded) {
      draft = data.draft;
      if (reportPane) {
        if (hasScannedFindings) {
          clearValidation();
          importDraft(edited);
        }
        if (data.state === "review") {
          showToast(hasScannedFindings
            ? "Findings added. Review the genes, alterations and groups before running the lookup."
            : "No findings found. Enter them manually or try a clearer report.",
          hasScannedFindings ? "success" : "info");
        }
      } else if (edited) {
        if (draft.drivers.length || draft.uncertain.length) {
          byId("import-draft").hidden = false;
          reviewMessage("A scan is ready. Your entries are still here. Replace them with the scan if you want to review it.");
        } else {
          reviewMessage("No findings were recognized in the scan. You can keep entering them here.", true);
        }
      } else {
        importDraft();
      }
      draftLoaded = true;
      showTab("findings");
    }
    if (data.results && !resultsLoaded) {
      if (reportPane) showTab("report");
      showResults(data.results);
      setRunCompleted(true);
      if (reportPane && lookupSubmitted) {
        byId("tab-report").focus();
        showToast("Lookup complete. The report is ready to export.", "success");
      } else if (!reportPane) {
        reviewMessage("Lookup complete. You can export the report as a PDF.");
      }
      lookupSubmitted = false;
      resultsLoaded = true;
      byId("empty-state").hidden = true;
    }
    if (data.error && data.error !== serverError && !actionPending) {
      if (reportPane && lookupSubmitted) showTab("findings");
      lookupSubmitted = false;
      showError("error", data.error);
    }
    if (!actionPending) serverError = data.error || "";
  } catch (err) {
    if (revision === requestRevision && !actionPending) {
      setLoading();
      message("status", err.message);
      if (!statusFailed) showError("status", err.message);
      statusFailed = true;
    }
  } finally {
    window.setTimeout(refresh, 900);
  }
}

function selectReport(file) {
  selectedReport = file;
  message("selected-report", file ? file.name : "PDF, JPEG, PNG or HEIC.");
  byId("scan-report").disabled = !file;
  message("upload-error", "");
  closeToast();
}

filePicker.addEventListener("change", () => selectReport(filePicker.files[0] ?? null));

uploadForm.addEventListener("submit", async (event) => {
  event.preventDefault();
  if (!selectedReport || actionPending) return;
  message("upload-error", "");
  closeToast();
  const data = new FormData();
  data.append("report", selectedReport);
  actionPending = true;
  requestRevision++;
  setLoading("Extracting report findings…", "extracting");
  byId("upload-fields").disabled = true;
  try {
    const response = await fetch("/api/upload", {
      method: "POST",
      headers: {"X-Report-Pairing": pairing},
      body: data,
    });
    const result = await response.json().catch(() => ({}));
    if (!response.ok) throw new Error(result.error || "Upload failed. Try choosing the file again.");
    uploadForm.hidden = true;
    message("status", "Ready for review");
  } catch (err) {
    message("status", "Choose a report to try again or enter findings manually.");
    showError("upload-error", err.message);
    byId("upload-fields").disabled = false;
  } finally {
    setLoading();
    requestRevision++;
    actionPending = false;
  }
});

function confirmReset() {
  if (actionPending || byId("reset").disabled) return;
  if (resetDialog) {
    resetDialog.returnValue = "";
    resetDialog.showModal();
  } else {
    resetLookup();
  }
}
byId("reset").addEventListener("click", confirmReset);
byId("renew-phone-link")?.addEventListener("click", confirmReset);
resetDialog?.addEventListener("close", () => {
  if (resetDialog.returnValue === "reset") resetLookup();
});

async function resetLookup() {
  actionPending = true;
  byId("reset").disabled = true;
  setExportAvailable(false);
  message("error", "");
  if (reportPane) message("reset-error", "");
  try {
    await post("/api/reset", {});
  } catch (err) {
    showError(reportPane ? "reset-error" : "error", err.message);
  } finally {
    actionPending = false;
  }
}

form.addEventListener("submit", async (event) => {
  event.preventDefault();
  if (!pairing || actionPending) return;
  clearValidation();
  const findings = collectFindings();
  if (!findings) return;
  if (lookupProgress && new Set([...findings.driver, ...findings.uncertain].map(finding =>
    finding.replace(/ p\./i, " ").toUpperCase())).size < 2) {
    message("error", "");
    showToast("Enter at least two distinct findings before running the lookup.", "error");
    return;
  }
  if (!findings.driver.length && !findings.uncertain.length) {
    showError("error", "Import a report or enter at least two findings.");
    return;
  }
  const invalidField = form.querySelector(":invalid:not(fieldset)");
  if (invalidField) {
    flagField(invalidField, invalidField.id === "cancer"
      ? "Enter a GENIE cancer type."
      : "Enter a whole number from 1 to 10,000 for minimum patients.");
    return;
  }
  actionPending = true;
  requestRevision++;
  closeToast();
  setExportAvailable(false);
  setLoading("Searching GENIE…", "running");
  byId("run").disabled = true;
  if (lookupProgress) {
    byId("review-fields").disabled = true;
    byId("reset").disabled = true;
  }
  message("error", "");
  try {
    await post("/api/lookup", {
      pairing,
      cancer_type: byId("cancer").value,
      drivers: findings.driver.join("\n"),
      uncertain: findings.uncertain.join("\n"),
      min_observed: Number(byId("minimum").value || "1"),
    });
    lookupSubmitted = true;
    serverError = "";
    reportSnapshot = null;
    clearReportPages();
    byId("foot-date").textContent = "";
    byId("results").hidden = true;
    byId("empty-state").hidden = false;
    resultsLoaded = false;
    updateSummary();
  } catch (err) {
    setLoading();
    message("status", "Check the lookup settings and try again.");
    showError("error", err.message);
    if (lookupProgress) {
      byId("review-fields").disabled = false;
      byId("run").disabled = false;
      byId("reset").disabled = false;
    }
  } finally {
    requestRevision++;
    actionPending = false;
  }
});

clearEditor();
loadOptions();
refresh();
