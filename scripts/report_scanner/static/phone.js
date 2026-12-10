"use strict";

const actions = document.querySelector(".phone-actions");
const notice = document.getElementById("phone-notice");
const noticeText = document.getElementById("phone-notice-text");
const dismissNotice = document.getElementById("dismiss-phone-notice");
const dnaLoader = document.getElementById("dna-loader");
let noticeTimer;

function hideNotice() {
  window.clearTimeout(noticeTimer);
  notice.classList.remove("is-visible");
  if (document.activeElement === dismissNotice) {
    document.querySelector("#photo, .phone-heading h1")?.focus();
  }
  dismissNotice.hidden = true;
}

function scheduleDismissal() {
  window.clearTimeout(noticeTimer);
  if (notice.dataset.tone !== "progress" && notice.classList.contains("is-visible") &&
      !notice.matches(":hover, :focus-within")) {
    noticeTimer = window.setTimeout(hideNotice, 6000);
  }
}

if (notice.classList.contains("is-visible")) {
  dismissNotice.hidden = false;
  scheduleDismissal();
}

dismissNotice.addEventListener("click", hideNotice);
notice.addEventListener("pointerenter", () => window.clearTimeout(noticeTimer));
notice.addEventListener("pointerleave", scheduleDismissal);
notice.addEventListener("focusin", () => window.clearTimeout(noticeTimer));
notice.addEventListener("focusout", () => window.setTimeout(scheduleDismissal, 0));

// A native camera confirmation and a file selection both fire change.
actions?.addEventListener("change", (event) => {
  const picker = event.target;
  if (picker.type !== "file" || !picker.files.length || actions.classList.contains("is-uploading")) return;
  actions.classList.add("is-uploading");
  hideNotice();
  noticeText.setAttribute("role", "status");
  noticeText.textContent = "Uploading report…";
  document.getElementById("dna-loader-label").textContent = "Uploading report…";
  dnaLoader.hidden = false;
  requestAnimationFrame(() => picker.form.requestSubmit());
});
window.addEventListener("pageshow", () => {
  if (!actions?.classList.contains("is-uploading")) return;
  actions.classList.remove("is-uploading");
  dnaLoader.hidden = true;
  hideNotice();
  for (const form of actions.querySelectorAll("form")) form.reset();
});
