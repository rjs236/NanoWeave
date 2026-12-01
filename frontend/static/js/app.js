/* Shared client-side helpers, loading states, skeletons, and API wrapper for NanoWeave */

window.NanoWeave = {
  async api(url, options = {}) {
    const opts = { ...options };
    if (opts.body && !(opts.body instanceof FormData) && typeof opts.body !== "string") {
      opts.headers = { "Content-Type": "application/json", ...(opts.headers || {}) };
      opts.body = JSON.stringify(opts.body);
    }
    const resp = await fetch(url, opts);
    let data = {};
    try {
      data = await resp.json();
    } catch (_) {
      data = { error: `HTTP ${resp.status}` };
    }
    if (!resp.ok) {
      throw new Error(data.error || `Request failed (${resp.status})`);
    }
    return data;
  },

  async withButtonLoading(btn, loadingLabel, fn) {
    if (!btn) return fn();
    if (btn.disabled) return;
    const originalHtml = btn.innerHTML;
    btn.disabled = true;
    btn.innerHTML = `<span class="spinner-border spinner-border-sm me-1" role="status" aria-hidden="true"></span>${this.escapeHtml(loadingLabel)}`;
    try {
      return await fn();
    } finally {
      btn.disabled = false;
      btn.innerHTML = originalHtml;
    }
  },

  skeletonCards(count = 2) {
    return Array.from({ length: count }, () => `
      <div class="border rounded-3 p-3 mb-3 bg-white">
        <div class="nw-skeleton mb-2" style="height: 18px; width: 48%;"></div>
        <div class="nw-skeleton mb-2" style="height: 13px; width: 85%;"></div>
        <div class="nw-skeleton" style="height: 13px; width: 65%;"></div>
      </div>
    `).join("");
  },

  skeletonRows(count = 3) {
    return Array.from({ length: count }, () => `
      <div class="nw-skeleton mb-2" style="height: 28px; width: 100%;"></div>
    `).join("");
  },

  notify(containerId, message, type = "info") {
    const el = document.getElementById(containerId);
    if (!el) return;
    const map = { success: "alert-success", danger: "alert-danger", warning: "alert-warning", info: "alert-info" };
    const icon = {
      success: "bi-check-circle-fill",
      danger: "bi-exclamation-triangle-fill",
      warning: "bi-exclamation-circle-fill",
      info: "bi-info-circle-fill",
    }[type] || "bi-info-circle-fill";
    el.innerHTML = `<div class="alert ${map[type] || "alert-info"} alert-dismissible fade show py-2 px-3 small d-flex align-items-center gap-2 nw-fade-in" role="alert">
      <i class="bi ${icon}"></i>
      <span class="flex-grow-1">${this.escapeHtml(message)}</span>
      <button type="button" class="btn-close btn-sm" data-bs-dismiss="alert"></button>
    </div>`;
  },

  escapeHtml(str) {
    return String(str ?? "")
      .replaceAll("&", "&amp;")
      .replaceAll("<", "&lt;")
      .replaceAll(">", "&gt;")
      .replaceAll('"', "&quot;");
  },

  valueTypeBadge(vtype) {
    const vt = (vtype || "unavailable").toLowerCase();
    return `<span class="badge rounded-pill badge-${vt} text-capitalize">${this.escapeHtml(vt)}</span>`;
  },

  statusBadge(status) {
    const s = (status || "").toLowerCase();
    const map = {
      completed: "bg-success",
      running: "bg-info text-dark",
      pending: "bg-secondary",
      failed: "bg-danger",
      supported: "bg-success",
      partial: "bg-warning text-dark",
      unsupported: "bg-danger",
      external_tool_missing: "bg-warning text-dark",
    };
    return `<span class="badge ${map[s] || "bg-secondary"}">${this.escapeHtml(status)}</span>`;
  },

  onProjectSwitch(selectEl) {
    const pid = selectEl.value;
    const url = new URL(window.location.href);
    if (pid) {
      url.searchParams.set("project_id", pid);
    } else {
      url.searchParams.delete("project_id");
    }
    window.location.href = url.toString();
  },
};

document.addEventListener("DOMContentLoaded", () => {
  const splash = document.getElementById("nwSplash");
  if (!splash) return;
  if (sessionStorage.getItem("nw_booted")) {
    splash.classList.add("hidden");
    return;
  }
  setTimeout(() => {
    splash.classList.add("hidden");
    sessionStorage.setItem("nw_booted", "1");
  }, 380);
});
