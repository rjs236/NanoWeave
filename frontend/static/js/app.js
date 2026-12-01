/* Shared client-side helpers for NanoWeave API calls and notifications */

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

  notify(containerId, message, type = "info") {
    const el = document.getElementById(containerId);
    if (!el) return;
    const map = { success: "alert-success", danger: "alert-danger", warning: "alert-warning", info: "alert-info" };
    el.innerHTML = `<div class="alert ${map[type] || "alert-info"} alert-dismissible fade show py-2 px-3 small" role="alert">
      ${this.escapeHtml(message)}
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
