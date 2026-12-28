"use strict";

const paths = {
  tracks: '<path d="M3 4v16M6 10h3V6h3v4h3V4h2v6h4M6 19h3v-4h4v4h2v-6h2v6h4"/>',
  workspace: '<rect x="3" y="4" width="18" height="16" rx="1"/><path d="M3 9h18M9 9v11"/>',
  samples: '<path d="M4 5h16v15H4zM8 2v6M16 2v6M8 12h8M8 16h5"/>',
  history: '<circle cx="12" cy="12" r="9"/><path d="M12 7v5l3 2"/>',
  settings: '<path d="M3 7h18M3 17h18"/><circle cx="8" cy="7" r="2.5" fill="var(--soft)"/><circle cx="16" cy="17" r="2.5" fill="var(--soft)"/>',
};
const icon = (name) => `<svg viewBox="0 0 24 24" aria-hidden="true">${paths[name] || ""}</svg>`;
const escape = (value) => String(value ?? "").replace(/[&<>"']/g, (char) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[char]));
const $ = (selector) => document.querySelector(selector);
const state = { samples: [], runs: [], archivedRunIds: new Set(), setup: {}, selected: null, currentRun: null,
  historyRunId: null, historyRun: null, historyError: "", poll: null, busy: false,
  sampleTab: "results", librarySelection: null, libraryData: null, libraryMarkup: "", libraryBaselines: new Map(),
  stopping: new Set(), deciding: new Set(), archiving: new Set(),
  chats: new Map(), openChat: null, showArchived: false, runError: "", pollError: "", packageLoad: 0,
  catalog: {samples:[], pairs:[], suggestions:[], errors:[], unmapped:[]}, packageTargets: [], workspacePackage: undefined, workspaceData: null, workspaceMarkup: "", rerunLoad: 0,
  sync: {snapshot: {}, request: 0, timer: null, starting: false, viewVersion: ""},
  supercomputerCheck: 0, ssh: {connection: null, config: null, login: {}, busy: false, poll: null},
  firstPass: {inputs: [], intent: null, configError: ""} };
const views = { workspace: "分析工作台", samples: "样本库", tracks: "多样本 IGV 比较", history: "运行记录", settings: "接入设置",
  "result-packages": "导入计算结果", "rerun-results": "重跑前后对比", differential: "多样本差异分析", validation: "流程验收" };
const taskNames = {review:"单样本分析 · Agent", pipeline:"FASTQ 分析与模型复核",
  normalization:"预设 · CPM 与 Spike-in 标准化", igg:"预设 · IgG 对照检查", paired_agent:"配对样本分析 · Agent"};
const sampleTabs = ["results", "report", "files"];
let localVisionTimer, localVisionRequest = 0;
const count = (value) => value == null ? "—" : Number(value).toLocaleString("zh-CN");
const percent = (value) => value == null ? "—" : (Number(value) * 100).toFixed(2) + "%";
const peakModeLabel = mode => ({narrow: "窄峰", broad: "宽峰"})[mode] || mode;
const bytes = (value) => value >= 1e9 ? (value / 1e9).toFixed(2) + " GB" : value >= 1e6 ? (value / 1e6).toFixed(1) + " MB" : value >= 1000 ? Math.round(value / 1000) + " KB" : value + " B";
const stamp = (value, onlyTime = false) => new Intl.DateTimeFormat("zh-CN", { timeZone: "Asia/Shanghai", ...(onlyTime ? {} : { year: "numeric", month: "2-digit", day: "2-digit" }), hour: "2-digit", minute: "2-digit", ...(onlyTime ? { second: "2-digit" } : {}), hour12: false }).format(new Date(value));
const currentSample = () => state.samples.find((item) => item.id === state.selected) || state.samples[0];
const activeRun = (run) => ["running", "queued", "remote_pending"].includes(run?.status);
const needsRemoteReassessment = run => Boolean(run?.remote_rerun?.after && !run.track_review?.reassessment?.decision);
const listedRun = (run) => activeRun(run) || !state.archivedRunIds.has(run.id);
const runLabel = (run) => run.remote_rerun?.after ?
  (activeRun(run) ? "模型复评中" : needsRemoteReassessment(run) ? "模型复评未完成" : "重跑与复评完成") : ({
    remote_pending: run.remote_comparison?.plan?.stage === "differential" ? "超算差异分析中" : run.remote_comparison ? "超算共同峰计数中" : run.remote_fastq ? "超算首算中" : "超算重算中",
    queued: run.mode === "demo" ? "等待演示" : "等待执行", running: ["review", "agent"].includes(run.mode) ? "Agent 运行中" : run.baseline_ready ? "质控复核中" : run.mode === "demo" ? "演示进行中" : "计算中",
    awaiting_rerun: "待你确认", awaiting_external_results: "待计算同学回传",
    external_results_received: run.remote_rerun || run.remote_fastq || run.remote_comparison ? "超算结果已回传" : "已登记回传结果",
    completed_agent: "闭环完成", completed_review: run.paired_rerun_accepted === false ? "已保留原结果" : "复核完成", evidence_ready: "证据已整理", completed_pipeline: "基础分析完成", completed_spikein: "轨道已生成", completed_comparison: "两份轨道已生成", blocked_no_matched_igg: "无匹配 IgG，已停止找峰", completed: "计算完成", completed_demo: "演示完成", failed: "任务失败", timed_out: "已超时", cancelled: "已停止", interrupted: "已中断" }[run.status] || "未知状态");
const runClass = (run) => activeRun(run) ? "running" : (["failed", "timed_out"].includes(run.status) || needsRemoteReassessment(run)) ? "failed" : run.status === "cancelled" ? "stopped" : run.status === "interrupted" ? "interrupted" : "";
const scrollToRun = () => $("#current-run-panel").scrollIntoView({ behavior: "instant", block: "nearest" });
const modelText = (value) => String(value || "").replace(/requested_bin_size/g, "目标窗口").replace(/bin_size/g, "窗口").replace(/reruns_left/g, "剩余重跑次数");
const cpmBaseline = () => completedFor(currentSample()?.id, "pipeline", "completed_pipeline")[0];
const awaitingPairAdvice = sampleId => state.runs.find(run => run.sample_id === sampleId && run.paired_adaptive && run.status === "awaiting_rerun" && listedRun(run));
const decisionLabel = d => ({keep:"保留现有结果", request_evidence:"需要补充证据", finish:"结束任务",
  tune_igg_qvalue:`重跑带 IgG 的找峰，q = ${d.qvalue}`, prefer_rerun:"新版对本次探索目标更合适",
  compare_peak_sets:"比较窄峰和宽峰", compare_igg:"比较加入 IgG 前后的候选峰", compare_resolution:`用 ${d.bin_size} bp 聚合现有信号做比较`,
  regenerate_coverage:`将窗口调整为 ${d.bin_size} bp`})[d.action] || "未识别的建议";

function toast(message) {
  const node = $("#toast");
  node.textContent = message;
  node.classList.add("show");
  clearTimeout(toast.timer);
  toast.timer = setTimeout(() => node.classList.remove("show"), 3200);
}

async function api(path, options = {}) {
  const response = await fetch(path, { ...options, headers: { "Content-Type": "application/json", ...options.headers } });
  const data = await response.json();
  if (!response.ok) throw new Error(data.error || "本地服务暂时没有响应");
  return data;
}

function showView(route) {
  const study = /^tracks\/(run-[0-9a-f]{12})\/(broad|narrow)\/(CPM|Spike-in)$/.exec(route);
  const tracks = study || /^tracks(?:\/([A-Za-z0-9_.-]+)\/([A-Za-z0-9_.-]+))?$/.exec(route);
  const difference = /^differential(?:\/(matched|run-[0-9a-f]{12}))?$/.exec(route);
  const runId = /^history\/(run-[0-9a-f]{12})$/.exec(route)?.[1] || null;
  const resultPackage = /^result-packages(?:\/([A-Za-z0-9][A-Za-z0-9_.-]*)(?:\/([A-Za-z0-9][A-Za-z0-9_.-]*))?)?$/.exec(route);
  const rerunResult = /^rerun-results\/(?:(run-[0-9a-f]{12})|([A-Za-z0-9][A-Za-z0-9_.-]*)\/([A-Za-z0-9][A-Za-z0-9_.-]*))$/.exec(route);
  const workspace = /^workspace(?:\/([A-Za-z0-9_.-]+)(?:\/([A-Za-z0-9_.-]+))?)?$/.exec(route);
  const library = /^samples(?:\/([A-Za-z0-9_.-]+)(?:\/([A-Za-z0-9_.-]+))?)?$/.exec(route);
  const validation = /^(validation|public-study)(?:\/(run-[0-9a-f]{12}))?$/.exec(route);
  const comparisons = route === "comparisons";
  const gaps = route === "sample-gaps";
  const previousRunId = state.historyRunId;
  let view = tracks ? "tracks" : difference ? "differential" : runId ? "history" : resultPackage ? "result-packages" : rerunResult ? "rerun-results" :
    workspace ? "workspace" : validation ? "validation" : library || comparisons || gaps ? "samples" : route;
  if (!views[view] || (view === "rerun-results" && !rerunResult)) view = "workspace";
  document.querySelectorAll(".view").forEach((node) => { node.hidden = node.id !== "view-" + view; });
  document.querySelectorAll(".nav-item").forEach((node) => {
    const active = node.dataset.view === (resultPackage ? "samples" : rerunResult || difference || validation ? "workspace" : view);
    node.classList.toggle("active", active);
    if (active) node.setAttribute("aria-current", "page");
    else node.removeAttribute("aria-current");
  });
  document.title = views[view] + " · CUT&Tag";
  if (tracks) {
    const frame = $("#track-comparison");
    const requested = study ? {package:study[1], mode:study[2], scale:study[3]} :
      tracks[1] ? {package:tracks[1], sample:tracks[2]} : null;
    if (!frame.getAttribute("src")) frame.src = "/igv-view.html?" + new URLSearchParams({compare:1, ...requested});
    else if (requested) frame.contentWindow.postMessage({addTrack:requested}, location.origin);
    else frame.contentWindow.postMessage("track-visible", location.origin);
  }
  if (difference) loadDifferential(difference[1]);
  $("#history-content").hidden = !!runId;
  $("#history-create").hidden = !!runId;
  $("#history-detail").hidden = !runId;
  if (runId !== previousRunId) {
    state.historyRunId = runId;
    state.historyRun = state.runs.find(run => run.id === runId) || null;
    state.historyError = "";
    if (runId) loadHistoryRun(runId);
  }
  if (view === "history" && !runId) {
    renderHistory();
    if (previousRunId) $("#history-content").querySelector(`[data-run="${previousRunId}"]`)?.focus();
  }
  if (view === "workspace") {
    if (workspace?.[2]) state.workspacePackage = {packageId: workspace[1], sampleId: workspace[2]};
    else if (workspace?.[1]) {
      state.workspacePackage = null;
      if (workspace[1] !== state.selected) {
        state.selected = state.samples.find(item => item.id === workspace[1])?.id || state.samples[0]?.id;
        $("#analysis-options").open = false;
      }
    } else if (state.workspacePackage === undefined) {
      state.workspacePackage = workflowSamples().find(row => row.packageId) || state.packageTargets[0] || null;
    }
    const path = workspacePackagePath();
    if (!path) state.workspaceData = null;
    else if (state.workspaceData?.path !== path || state.workspaceData.error) loadWorkspacePackage(path);
    $("#form-error").textContent = "";
    renderSampleSelection();
    renderMode();
  }
  if (runId || view === "workspace") renderRun();
  if (runId && runId !== previousRunId) $("#history-back").focus();
  $("#samples-content").hidden = !library;
  $("#comparison-panel").hidden = !comparisons;
  $("#gaps-panel").hidden = !gaps;
  if (gaps) renderGaps();
  for (const tab of document.querySelectorAll("#view-samples .library-views a")) {
    if (route.split("/")[0] === tab.hash.slice(1)) tab.setAttribute("aria-current","page");
    else tab.removeAttribute("aria-current");
  }
  if (comparisons) renderComparisons();
  if (validation) loadDifferential(validation[2],validation[1]);
  if (library) {
    if (library[1]) {
      const sampleId = library[2] || library[1], packageId = library[2] ? library[1] : null;
      if (state.librarySelection?.sampleId !== sampleId || (state.librarySelection?.packageId ?? null) !== packageId) {
        state.sampleTab = "results";
      }
      state.librarySelection = {sampleId, packageId};
    } else if (!workflowSamples().some(row => row.sampleId === state.librarySelection?.sampleId)) {
      state.librarySelection = null;
    }
    if (state.librarySelection?.sampleId !== state.firstPass.intent) state.firstPass.intent = null;
    if (state.libraryData?.error) state.libraryData = null;
    renderSamples();
  }
  if (view !== "settings" && !library) state.firstPass.intent = null;
  renderFirstPassLogin();
  if (view === "settings") {
    renderSettings();
    loadLocalVision();
  } else {
    clearTimeout(localVisionTimer);
  }
  const ssh = $("#supercomputer-access");
  if (view === "settings" || resultPackage) {
    const inSettings = view === "settings";
    const host = $(inSettings ? "#settings-content" : "#view-result-packages");
    if (ssh.parentElement !== host) {
      host.insertBefore(ssh, inSettings ? null : $("#remote-packages-section"));
      $("#supercomputer-ssh-response").value = "";
    }
    $("#settings-import-packages").hidden = !inSettings;
    loadSupercomputerConnection();
    loadSupercomputerSync();
  } else {
    clearTimeout(state.ssh.poll);
    $("#supercomputer-ssh-response").value = "";
  }
  if (resultPackage) {
    loadResultPackage(resultPackage[1], resultPackage[2]);
  }
  if (rerunResult) loadRerunResults(rerunResult[1], rerunResult[2], rerunResult[3]);
  else {
    state.rerunLoad++;
    $("#rerun-results-content").replaceChildren();
  }
  renderChatLauncher();
}

async function loadHistoryRun(id) {
  try {
    const detail = await api(`/api/runs/${encodeURIComponent(id)}`);
    if (state.historyRunId === id) state.historyRun = detail;
  } catch (error) {
    if (state.historyRunId === id) state.historyError = error.message;
  }
  if (state.historyRunId === id) renderRun();
  renderChatLauncher();
}

function go(view) {
  if (location.hash === "#" + view) showView(view);
  else location.hash = view;
}

function resultPackagePath(packageId, sampleId) {
  return `/api/result-packages/${encodeURIComponent(packageId)}/${encodeURIComponent(sampleId)}`;
}

function sampleContextButton(sampleId, packageId) {
  const scope = packageId ? encodeURIComponent(packageId) + "/" : "";
  const path = `/api/sample-context/${scope}${encodeURIComponent(sampleId)}`;
  return `<button class="button context-button" type="button" data-sample-context="${path}"
    aria-haspopup="dialog" aria-controls="sample-context">核对实验信息</button>`;
}

function thresholdLabel(mode) {
  return mode === "broad" ? "宽峰 · 强区域 q ≤ 0.05，宽区域 q ≤ 0.10" :
    mode === "narrow" ? "窄峰 · q ≤ 0.05" : "请按靶标和实验记录选择峰型";
}

function processingLabel(settings) {
  return [settings.stage === "fastq" ? "双端 FASTQ" : settings.stage === "paired_bam" ? "历史 BAM ＋ IgG 双端 FASTQ" : "历史 BAM",
    settings.duplicate_mode === "remove" ? "移除宿主重复" : "标记并保留宿主重复",
    settings.normalization + " · 25 bp", "MACS3 BAMPE " + thresholdLabel(settings.peak_mode)].join(" · ");
}

function renderProcessing(result, pid) {
  const plan = result.processing;
  const rows = Object.entries(plan?.libraries || {});
  const original = result.version_of;
  const own = result.run_parameters?.["target.bw"] || {}, peak = result.run_parameters?.["baseline.bed"] || {};
  const label = plan?.duplicate_mode ? processingLabel(plan) :
    [own.normalization, own.bin_bp && own.bin_bp + " bp", peakModeLabel(peak.peak_mode),
      peak.qvalue && "q ≤ " + peak.qvalue, peak.broad_cutoff && "宽区域 q ≤ " + peak.broad_cutoff].filter(Boolean).join(" · ");
  const sid = result.sample_id;
  const pending = state.runs.find(item => item.remote_fastq?.plan.version_of === pid && activeRun(item));
  const action = pending ? `<a class="button secondary" href="#history/${escape(pending.id)}">查看新版本进度</a>` :
    result.version_available ? `<button type="button" class="button secondary" aria-haspopup="dialog" aria-controls="igg-pairing"
      data-register-first-pass="${escape(sid)}" data-base-package="${escape(pid)}" data-control="${escape(result.control_id || "")}"
      data-peak-mode="${escape(peak.peak_mode || "")}" data-duplicate="${escape(own.duplicate_mode || "")}"
      data-normalization="${escape(own.normalization || "")}" data-stage="${escape(plan?.stage || "")}">
      ${!result.control_id && !result.igg_pairing_available ? "修改设置或补充 IgG" : "按新设置另算一版"}</button>` : "";
  if (!label && !action) return "";
  return `<section class="processing-note" aria-label="处理设置">
    <div class="library-section-heading"><h3>处理设置</h3>${action}</div>
    <p class="field-help">${escape(label)}${result.control_id ? " · IgG " + escape(result.control_id) : " · 无 IgG"}</p>
    ${original ? `<p><a href="#${resultPackageRoute(original, sid)}">查看之前的交付 ${escape(original.slice(-12))}</a></p>` : ""}
    ${rows.length ? `<details><summary>查看各文库片段数与缩放</summary>
      ${rows.map(([id, lib]) => `<p>${escape(id)} · 处理前 ${count(lib.input_fragments)} 对 · 保留 ${count(lib.effective_fragments)} 对 ·
        ${lib.duplicate_mode === "remove" ? "移除 " + count(lib.input_fragments - lib.effective_fragments) : "标记 " + count(lib.marked_fragments)} 对重复
        ${lib.spikein_fragments ? " · 外标 " + count(lib.spikein_fragments) + " 对 · 缩放 × " + Number(lib.scale_factor.toPrecision(7)) : " · CPM"}</p>`).join("")}
    </details>` : ""}
  </section>`;
}

function renderIggPairing(result, packageId) {
  if (!result.igg_pairing_available) return "";
  const sampleId = result.sample_id;
  const run = state.runs.find(item => item.remote_fastq?.plan.paired_source === packageId &&
    (activeRun(item) || item.result_package));
  const paired = run?.result_package || state.packageTargets.find(row => row.pairedSource === packageId)?.packageId;
  let action;
  if (paired) {
    action = `<a class="button primary" href="#${workspaceRoute(sampleId, paired)}">打开配对结果并复核</a>`;
  } else if (run) {
    action = `<a class="button secondary" href="#history/${escape(run.id)}">查看配对计算进度</a>`;
  } else {
    action = `<button class="button primary" type="button" data-igg-pairing="${resultPackagePath(packageId, sampleId)}"
      data-sample="${escape(sampleId)}" aria-haspopup="dialog" aria-controls="igg-pairing">补充配对 IgG</button>`;
  }
  return `<section class="sample-verification igg-pairing-card" aria-label="配对 IgG">
    <div><h3>配对 IgG</h3><p>${paired ? "配对交付已核对，可以复核。" :
      run ? "已确认配对，等待超算回传。" : "填 IgG 测序名和数据目录，生成配对结果后即可复核。"}</p></div>
    ${action}</section>`;
}

function resultPackageRoute(packageId, sampleId) {
  return `result-packages/${encodeURIComponent(packageId)}/${encodeURIComponent(sampleId)}`;
}

function workspaceRoute(sampleId, packageId) {
  return `workspace/${packageId ? encodeURIComponent(packageId) + "/" : ""}${encodeURIComponent(sampleId)}`;
}

function sampleLibraryRoute(sampleId, packageId) {
  return `samples/${packageId ? encodeURIComponent(packageId) + "/" : ""}${encodeURIComponent(sampleId)}`;
}

function packageRerunRoute(packageId, sampleId) {
  return `rerun-results/${encodeURIComponent(packageId)}/${encodeURIComponent(sampleId)}`;
}

function runRerunRoute(run) {
  if (run?.remote_rerun?.after) return `rerun-results/${encodeURIComponent(run.id)}`;
  const receipt = run?.calculation_return;
  if (receipt) return packageRerunRoute(receipt.package_id, receipt.sample_id);
  const review = run?.track_review;
  if (run?.paired_adaptive && !activeRun(run) && review?.comparison && review.rerun &&
      review.artifacts?.some(file => file.name === "tuned.peaks.bed")) return `rerun-results/${encodeURIComponent(run.id)}`;
  return "";
}

function visibleReviewId() {
  if (!$("#view-workspace").hidden) return workspaceRun()?.id;
  if (!$("#view-history").hidden) return state.historyRunId;
}

function openReturnedComparison(previous, latest) {
  if (previous && latest?.id === previous.id && !previous.remote_rerun?.after &&
      latest.remote_rerun?.after && visibleReviewId() === latest.id && !document.querySelector("dialog[open]")) {
    go(runRerunRoute(latest));
  }
}

function renderWorkspaceRerunLink(run) {
  const button = $("#workspace-rerun-results");
  const selected = state.workspacePackage;
  const rerun = selected && state.workspaceData?.result?.rerun;
  let route = runRerunRoute(run);
  const currentResult = !!route || (!!run && rerun?.source_run_id === run.id);
  if (!route && rerun) route = packageRerunRoute(selected.packageId, selected.sampleId);
  if (!route && selected && state.workspaceData?.result?.remote_rerun_id) {
    route = `rerun-results/${encodeURIComponent(state.workspaceData.result.remote_rerun_id)}`;
  }
  if (!route && !selected) {
    const sampleId = currentSample()?.id;
    const latest = state.runs.find(item => item.sample_id === sampleId && !item.result_package && listedRun(item) && runRerunRoute(item));
    route = runRerunRoute(latest);
  }
  const awaiting = ["awaiting_rerun", "awaiting_external_results"].includes(run?.status) ||
    (activeRun(run) && run.paired_rerun_accepted);
  button.hidden = !route;
  if (route) {
    button.href = "#" + route;
    button.textContent = awaiting && !currentResult ? "查看上次对比" : "查看前后对比";
  } else button.removeAttribute("href");
}

function workspacePackagePath() {
  const selected = state.workspacePackage;
  return selected ? resultPackagePath(selected.packageId, selected.sampleId) : null;
}

async function loadPackageTargets() {
  const request = state.libraryRequest = Symbol();
  try {
    const catalog = await api("/api/library");
    if (request !== state.libraryRequest) return;
    state.catalog = catalog;
    state.packageTargets = catalog.originals;
    document.querySelectorAll("[data-existing-comparisons]").forEach(link => { link.hidden = !catalog.pairs.length; });
    if (!$("#gaps-panel").hidden) renderGaps();
    $("#library-error").hidden = !catalog.errors.length;
    $("#library-error").textContent = catalog.errors.join("。");
  } catch (error) {
    if (request === state.libraryRequest) {
      $("#library-error").hidden = false;
      $("#library-error").textContent = error.message;
    }
    throw error;
  }
}

const historical = (items, render) => items.length > 1 ?
  `<details class="library-versions"><summary>历史版本（${items.length-1}）</summary>${items.slice(1).map(render).join("")}</details>` : "";
const suggestionFor = ids => state.catalog.suggestions.find(s=>ids.every(id=>s.sample_ids.includes(id)));

function renderGaps() {
  const {samples, suggestions, pairs} = state.catalog;
  const expanded = $("#gap-other")?.open;
  const byId = new Map(samples.map(row => [row.sampleId, row]));
  const checked = row => row?.verification?.confirmed?.includes("biological_replicates");
  $("#gap-export").hidden = !samples.some(checked);
  const sampleRow = sid => {
    const row = byId.get(sid);
    if (!row) return `<li>${escape(sid)} · 待登记</li>`;
    const pack = row.verification_package;
    const fields = {...row.profile, ...row.verification?.values};
    const source = pack ? "已有原始交付" : row.history_registered ? "已登记历史 BAM" : row.originals.length ? "交付批次与登记不符，请核对" : "待同步交付";
    return `<li><a href="#${sampleLibraryRoute(sid)}">${escape(sid)}</a> · ${source}
      <div>${checked(row) ? "✓ 已核对" : "☐ 待核对"} · 分组 ${escape(fields.group || "待填")} · 独立来源 ${escape(fields.biological_replicate || "待填")}</div>
      ${sampleContextButton(sid,pack)}</li>`;
  };
  const tasks = suggestions.map(task => {
    const ids = task.sample_ids;
    const pair = pairs.find(([v]) => v.ids.length === ids.length && v.ids.every(id => ids.includes(id)));
    const original = byId.get(ids[0])?.verification_package;
    return `<section class="library-section"><h3>${escape(task.title)}</h3><p>${escape(task.note)}</p>
      <ul class="gap-samples">${ids.map(sampleRow).join("")}</ul>
      <div class="library-files">${pair ? `<a href="${comparisonLink(pair[0])}">查看已有双样本比较</a>` : ""}
      ${ids.length === 2 && original && byId.get(ids[1])?.verification_package ? `<a href="#${resultPackageRoute(original,ids[0])}">去原始交付选择共同峰计算</a>` : ""}</div></section>`;
  });
  const listed = new Set(suggestions.flatMap(task => task.sample_ids));
  const other = samples.filter(row => !listed.has(row.sampleId) && row.role !== "igg");
  if (other.length) tasks.push(`<details class="library-section" id="gap-other"><summary>其他可核对的样本（${other.length}）</summary>
    <ul class="gap-samples">${other.map(row => sampleRow(row.sampleId)).join("")}</ul></details>`);
  $("#gap-tasks").innerHTML = tasks.join("") || "<p>尚未登记院内样本。可导入团队实验目录，或在下方登记真实样本。</p>";
  if (expanded && $("#gap-other")) $("#gap-other").open = true;
}

$("#gap-new-sample").onsubmit = async event => {
  event.preventDefault();
  const form = event.currentTarget, button = form.querySelector("button"), feedback = $("#gap-feedback");
  button.disabled = true;
  feedback.textContent = "";
  try {
    const saved = await api("/api/library/samples", {method:"POST",body:JSON.stringify(Object.fromEntries(new FormData(form)))});
    form.reset();
    feedback.textContent = `已登记 ${saved.sample_id}。可继续核对分组和独立来源。`;
    await loadPackageTargets();
    if (location.hash === "#sample-gaps") {
      if ($("#gap-other")) $("#gap-other").open = true;
      await openSampleContext("/api/sample-context/"+encodeURIComponent(saved.sample_id));
    }
  } catch(error) { feedback.textContent = error.message; }
  finally { button.disabled = false; }
};
const comparisonLink = v => `#${resultPackageRoute(v.packageId,v.ids[0])}`;
const comparisonTitle = ids => suggestionFor(ids)?.title || ids.join(" 与 ");
function renderComparisons() {
  const pairs = state.catalog.pairs;
  const pending = state.catalog.suggestions.filter(s=>!pairs.some(([v])=>v.ids.every(id=>s.sample_ids.includes(id))));
  const version = v => `<p><a href="${comparisonLink(v)}">查看比较 · ${v.job ? "Slurm "+v.job : escape(v.packageId)}</a></p>`;
  $("#comparison-list").innerHTML = `<div class="library-section-heading"><div><h2>双样本比较</h2><p>${pairs.length} 组已交付 · 展示两个样本的信号差别</p></div><a class="button secondary" href="#differential">多样本差异分析</a></div>` +
    pairs.map(versions=>{
      const v=versions[0], suggestion=suggestionFor(v.ids);
      return `<section class="library-section"><div class="library-section-heading"><div><h3>${escape(comparisonTitle(v.ids))}</h3>
        ${suggestion ? `<p>${escape(v.ids.join(" 与 "))}</p>` : ""}</div><a class="button primary" href="${comparisonLink(v)}">查看比较</a></div>
        ${suggestion ? `<p>${escape(suggestion.note)}</p>` : ""}${historical(versions,version)}</section>`;
    }).join("") + pending.map(s=>`<section class="library-section"><h3>${escape(s.title)} · 待同步</h3><p>${escape(s.sample_ids.join(" 与 "))}</p><p>${escape(s.note)}</p></section>`).join("");
  loadContrasts();
}

async function loadWorkspacePackage(path) {
  const data = state.workspaceData = {path};
  try {
    data.result = await api(path);
  } catch (error) {
    data.error = error.message;
  }
  if (state.workspaceData === data && workspacePackagePath() === path) renderRun();
}

function workspaceRun() {
  const sampleId = state.workspacePackage?.sampleId ?? currentSample()?.id;
  const packageId = state.workspacePackage?.packageId ?? null;
  const matches = run => run.sample_id === sampleId && (run.result_package ?? null) === packageId;
  const recent = state.runs.filter(run => matches(run) && listedRun(run));
  const latestReview = recent.find(run => run.mode === "review");
  return recent.find(activeRun) || (state.currentRun && matches(state.currentRun) ? state.currentRun : null) ||
    (latestReview?.experiment_verification?.updated_at ? latestReview : null) ||
    recent.find(run => run.status === "awaiting_rerun") || latestReview || recent[0];
}

function renderPackageSources(sources, prefix) {
  if (!Object.keys(sources || {}).length) return "";
  return `<details class="log-preview" data-detail="package-sources"><summary>查看数字来源</summary>
    <ul>${Object.entries(sources).map(([key, rows]) => `<li>${escape(evidenceLabels[key] || key)}
      <ul>${rows.map(row => `<li><a href="${prefix}/files/${encodeURIComponent(row.table)}" download>${escape(row.table)}</a> 第 ${count(row.line)} 行
      ${row.values.peak_count == null ? "" : ` · 峰数 ${count(row.values.peak_count)} · 落峰 ${count(row.values.overlapping_fragments)} / ${count(row.values.total_fragments)}`}</li>`).join("")}</ul></li>`).join("")}</ul></details>`;
}

function renderPackageRerun(result, packageId, resultPage = false) {
  const {rerun, sample_id: sampleId} = result;
  if (!rerun && result.remote_rerun_id) return `<a class="button secondary" href="#rerun-results/${escape(result.remote_rerun_id)}">查看超算重跑前后对比</a>`;
  if (!rerun) return "";
  const prefix = resultPackagePath(packageId, sampleId);
  const {before, after, source_run_id: id} = rerun;
  const headingId = resultPage ? "rerun-results-metrics" : "package-rerun";
  return `<section class="rerun-comparison" aria-labelledby="${headingId}">
    <div class="rerun-comparison-heading"><h3 id="${headingId}">${resultPage ? "指标对比" : "重跑前后"}</h3>
      <div class="section-actions"><span class="status">${escape(rerun.source_label)}</span>
        ${resultPage ? "" : `<a class="button secondary" href="#${packageRerunRoute(packageId, sampleId)}">查看结果</a>`}</div></div>
    ${renderRerunMetrics(before, after)}
    <div class="library-files rerun-downloads">
      <a href="${prefix}/files/with-igg.bed" download>重跑前 BED</a>
      <a href="${prefix}/files/rerun.bed" download>重跑后 BED</a>
      <a href="#history/${escape(id)}">查看对应任务</a>
      <a href="/api/runs/${encodeURIComponent(id)}/calculation-handoff" download>下载计算交接单</a>
      ${rerun.can_record ? `<button class="button primary" type="button" data-record-return="${prefix}">登记计算回传</button>` : ""}
    </div><div class="rerun-sources">${renderPackageSources({"重跑前": result.evidence_sources?.comparison || [], "重跑后": rerun.sources}, prefix)}</div>
  </section>`;
}

function renderRerunOriginal(result, packageId, sampleId) {
  const prefix = resultPackagePath(packageId, sampleId);
  const link = `#${resultPackageRoute(packageId, sampleId)}`;
  if (!result) return `<section class="library-section"><h3>首算已有结果</h3>
    <p>首算详情暂时无法读取。</p><a href="${link}">打开首算完整结果</a></section>`;
  const images = Object.entries(result.images || {});
  return `<section class="library-section" aria-labelledby="rerun-original-heading">
    <div class="library-section-heading"><h3 id="rerun-original-heading">首算已有结果</h3>
      <a class="button secondary" href="${link}">查看首算完整结果</a></div>
    <p>这里显示首算的质控、信号轨道、热图、峰注释和 Motif。</p>
    ${result.retained_files?.length ? `<p>文件留在超算。${result.retained_files.map(escape).join("、")}。</p>` : ""}
    ${result.intake?.design?.targets === 1 ? '<p>重复一致性和差异峰需要确认多份样本的分组与独立重复，然后在多样本差异分析中计算。</p>' : ""}
    <button class="button secondary" type="button" data-package-downstream="${escape(prefix)}"
      aria-controls="rerun-original-downstream">查看首算峰注释与 Motif</button>
    <div id="rerun-original-downstream" aria-live="polite"></div>
    <details class="log-preview"><summary>查看首算质控、热图和交付文件</summary>
      ${renderPackageIntake(result.intake, result.tables?.["qc.tsv"])}
      ${images.length ? `<section class="library-section"><h4>首算信号热图</h4><div class="package-heatmaps">
        ${images.map(([name, url]) => `<figure><img class="result-plot" src="${escape(url)}" loading="lazy" alt="${name === "target-tss.png" ? "目标信号热图" : "IgG 信号热图"}">
          <figcaption><a href="${escape(url)}" download>下载热图</a></figcaption></figure>`).join("")}
      </div></section>` : ""}
      ${renderDeliveryFiles(result, prefix)}
    </details>
  </section>`;
}

function rerunDownstream(runId) {
  const id = encodeURIComponent(runId);
  return `<div class="rerun-downstream">
    <button class="button secondary" type="button" data-rerun-downstream="${id}"
      aria-controls="rerun-downstream-${id}">查看新峰注释与 Motif</button>
    <div id="rerun-downstream-${id}" aria-live="polite"></div></div>`;
}

const peakSetNames = {with_IgG: "带 IgG", without_IgG: "无 IgG"};
const downstreamColumns = {peak_set: "峰集", peak_id: "峰编号", chrom: "染色体", start: "起点", end: "终点",
  sample_a: "样本 A", sample_b: "样本 B", correlation: "信号相关系数", peak_overlap: "峰覆盖重叠比例", contrast: "比较说明",
  region: "区域", nearest_gene: "邻近基因", nearest_gene_id: "基因编号", distance_to_tss: "距 TSS（bp）", motif: "Motif",
  fdr: "FDR（校正后）", p_value: "原始 P 值", log_p_value: "log P", matched_target_windows: "已匹配背景的目标窗口总数",
  consensus: "一致序列", target_windows: "目标命中窗口", target_percent: "目标命中比例",
  background_windows: "背景命中窗口", background_percent: "背景命中比例"};

function renderDownstreamResults(results) {
  return `<div class="table-wrap"><table aria-label="下游产物交付状态"><thead><tr>
    <th scope="col">产物</th><th scope="col">检查结果</th><th scope="col">文件</th>
    </tr></thead><tbody>${results.map(item => `<tr>
      <th scope="row">${escape(item.label)}</th><td>${item.status === "ready" ? `已读取 ${count(item.count)} 行` :
        item.status === "preview" ? `已预览前 ${count(item.count)} 行，完整表留在超算` :
        item.status === "empty" ? (item.kind === "motif_enrichment" ? "没有可用于 Motif 检验的匹配窗口" : "本次没有候选峰") :
        item.status === "failed" ? "计算未完成，请查看日志" :
        item.message ? `${item.status === "unavailable" ? "暂不可读" : "待修正"}
          <span class="table-secondary">${escape(item.message)}</span>` : "待交付"}</td>
      <td><div class="library-files">
        ${item.url ? `<a href="${escape(item.url)}" download>下载完整表</a>` : item.log ? "" : "—"}
        ${item.raw_url ? `<a href="${escape(item.raw_url)}" download>HOMER 原表</a>` : ""}
        ${item.log ? `<a href="${escape(item.log)}" download>${escape(item.label)}日志</a>` : ""}
      </div></td></tr>`).join("")}</tbody></table></div>
    ${results.filter(item => item.preview?.length && !item.motif).map(item => `<details class="log-preview"><summary>${escape(item.label)}预览（${item.preview.length} 行）</summary>
      <div class="table-wrap"><table aria-label="${escape(item.label)}预览"><thead><tr>${item.columns.map(key => `<th scope="col">${escape(downstreamColumns[key] || key)}</th>`).join("")}</tr></thead>
        <tbody>${item.preview.map(row => `<tr>${row.map((value, index) => `<td>${escape(item.columns[index] === "peak_set" ? peakSetNames[value] || value : value)}</td>`).join("")}</tr>`).join("")}</tbody></table></div></details>`).join("")}
    ${results.some(item => item.motif?.rows.length) ? '<section class="library-section" data-motif-results aria-label="Motif 富集详情"></section>' : ""}`;
}

function showMotifResults(container, motif) {
  if (!container || !motif?.rows.length) return;
  const {groups, columns, rows, from_homer: fromHomer} = motif;
  const sets = Object.keys(groups), label = key => peakSetNames[key] || key || "全部";
  const setIndex = columns.indexOf("peak_set"), fdrIndex = columns.indexOf("fdr"), motifIndex = columns.indexOf("motif");
  const zero = value => /^[+-]?0+(?:\.0+)?(?:e[+-]?\d+)?$/i.test(value);
  container.innerHTML = `<h4>Motif 富集详情</h4>
    ${fromHomer ? '<p class="field-help">HOMER 原表的 FDR 按输出精度保留。0.0000 表示低于显示精度。原始 P 值保留科学计数法。</p>' : ""}
    <div class="table-wrap"><table aria-label="各峰集的 Motif 行数"><thead><tr><th>峰集</th><th>总行数</th><th>原表 FDR 显示为 0</th><th>非零 FDR</th></tr></thead><tbody>
      ${sets.map(key => `<tr><th scope="row">${escape(label(key))}</th><td>${count(groups[key].rows)}</td><td>${count(groups[key].zero_fdr)}</td><td>${count(groups[key].nonzero_fdr)}</td></tr>`).join("")}</tbody></table></div>
    <div class="motif-controls">
      ${sets.length > 1 ? `<label>峰集 <select data-motif-set>${sets.map(key => `<option value="${escape(key)}">${escape(label(key))}</option>`).join("")}</select></label>` : ""}
      <label>搜索 Motif <input type="search" data-motif-search></label>
      <label><input type="checkbox" data-motif-nonzero> 仅显示非零 FDR</label>
    </div>
    <div class="table-wrap"><table aria-label="Motif 富集列表"><thead><tr>${columns.map(key => `<th scope="col">${escape(downstreamColumns[key] || key)}</th>`).join("")}</tr></thead><tbody data-motif-rows></tbody></table></div>
    <div class="motif-controls"><button type="button" class="button secondary" data-motif-prev>上一页</button>
      <button type="button" class="button secondary" data-motif-next>下一页</button><span class="status" role="status" data-motif-status></span></div>`;
  const find = key => container.querySelector(`[data-motif-${key}]`);
  const search = find("search"), group = find("set"), nonzero = find("nonzero"), previous = find("prev"), next = find("next");
  const pageSize = 20;
  let page = 0;
  function update() {
    const query = search.value.trim().toLowerCase();
    const matched = rows.filter(row => (!group || row[setIndex] === group.value)
      && (!query || row[motifIndex].toLowerCase().includes(query))
      && (!nonzero.checked || row[fdrIndex] && row[fdrIndex] !== "NA" && !zero(row[fdrIndex])));
    const start = page * pageSize;
    find("rows").innerHTML = matched.slice(start, start + pageSize).map(row => `<tr>${row.map((value, index) =>
      `<td>${escape((columns[index] === "peak_set" ? label(value) : value) || "—")}</td>`).join("")}</tr>`).join("");
    find("status").textContent = matched.length ? `显示 ${count(start + 1)}–${count(Math.min(start + pageSize, matched.length))} / ${count(matched.length)} 行` : "当前筛选没有结果";
    previous.disabled = page === 0;
    next.disabled = start + pageSize >= matched.length;
  }
  function reset() { page = 0; update(); }
  group?.addEventListener("change", reset);
  search.addEventListener("input", reset);
  nonzero.addEventListener("change", reset);
  previous.addEventListener("click", () => { page--; update(); });
  next.addEventListener("click", () => { page++; update(); });
  update();
}

function renderPackageIntake(intake, qcUrl) {
  if (!intake) return "";
  const {design, samples} = intake;
  const sources = {FASTQ: "FASTQ · 交计算处理", BAM: "BAM · 质控核对", BigWig: "BigWig · 展示"};
  const inputStates = {ready: "已核对", remote: "留在超算", missing: "待交付", invalid: "待修正"};
  const issues = samples.flatMap(sample => sample.issues.map(issue => [sample.sample_id, issue]));
  const fastqcRows = samples.flatMap(sample => (sample.fastqc || []).map(row => ({...row, sampleId: sample.sample_id})));
  return `<section class="library-section" aria-labelledby="input-evidence">
    <h3 id="input-evidence">输入与质控</h3>
    <p class="field-help">本批次 ${count(design.targets)} 个目标样本、${count(design.controls)} 个 IgG 对照。
      ${design.conditions ? `样本表登记了 ${count(design.conditions)} 个实验条件，${count(design.targets_with_group_and_replicate)} 个目标样本同时登记了条件和重复编号。` :
        "目标样本的实验分组和生物学重复待确认。"}</p>
    <div class="table-wrap"><table aria-label="可用入口与片段数"><thead><tr>
      <th scope="col">样本</th><th scope="col">入口</th><th scope="col">Q30 清理前 → 后</th><th scope="col">总比对率</th>
      <th scope="col">宿主片段</th><th scope="col">外标片段</th></tr></thead><tbody>
      ${samples.map(sample => `<tr><th scope="row">${sample.role === "target" ? "目标" : "IgG"}
        <span class="table-secondary">${escape(sample.sample_id)}</span></th>
        <td>${sources[sample.source] || "待交付"}</td><td>${sample.fastp ? `${percent(sample.fastp.raw_q30)} → ${percent(sample.fastp.clean_q30)}` : "—"}</td>
        <td>${percent(sample.alignment_rate)}</td>
        <td>${count(sample.host_fragments)}</td><td>${count(sample.spikein_fragments)}</td></tr>`).join("")}
    </tbody></table></div>
    <details class="log-preview"><summary>查看入口文件和清理前后统计</summary>
      <div class="table-wrap"><table aria-label="入口文件与读段统计"><thead><tr>
        <th scope="col">样本</th><th scope="col">FASTQ</th><th scope="col">BAM/BAI</th>
        <th scope="col">BigWig</th><th scope="col">fastp 读段数</th></tr></thead><tbody>
        ${samples.map(sample => `<tr><th scope="row">${escape(sample.sample_id)}</th>
          ${["fastq","bam","bigwig"].map(key => `<td>${inputStates[sample.states[key]]}</td>`).join("")}
          <td>${sample.fastp ? `${count(sample.fastp.raw_reads)} → ${count(sample.fastp.clean_reads)}` : "—"}</td></tr>`).join("")}
      </tbody></table></div>
      ${issues.length ? `<ul>${issues.map(([id, issue]) => `<li>${escape(id)} ${escape(issue)}</li>`).join("")}</ul>` : ""}
      ${qcUrl ? `<a href="${escape(qcUrl)}" download>下载登记统计原表</a>` : ""}
    </details>
    ${fastqcRows.length ? `<details class="log-preview"><summary>查看双端 FastQC 检查项</summary>
      <div class="table-wrap"><table aria-label="双端 FastQC 检查项"><thead><tr><th>样本</th><th>阶段</th><th>通过</th><th>警告</th><th>未通过</th></tr></thead><tbody>
        ${fastqcRows.map(row => `<tr><th scope="row">${escape(row.sampleId)}</th><td>${escape(row.phase)} R${row.mate}</td>
          <td>${row.modules.PASS.length}</td><td>${escape(row.modules.WARN.join("、") || "—")}</td>
          <td>${escape(row.modules.FAIL.join("、") || "—")}</td></tr>`).join("")}</tbody></table></div></details>` : ""}</section>`;
}

function renderDeliveryFiles(result, prefix) {
  const reports = result.reports || [], settings = Object.entries(result.run_parameters || {});
  const tools = Object.entries(result.intake?.software_versions || {});
  const names = {"target.bw":"目标 BigWig", "igg.bw":"IgG BigWig", "baseline.bed":"无 IgG 峰 BED",
    "with-igg.bed":"带 IgG 峰 BED", "rerun.bed":"重算峰 BED"};
  const scopes = {target: "目标样本报告和日志", igg: "IgG 报告和日志", package: "整包报告、参数和来源"};
  return `<section class="library-section" aria-labelledby="delivery-files">
    <h3 id="delivery-files">交付文件与运行记录</h3>
    ${tools.length ? `<p class="field-help">${tools.map(([name, version]) => `${escape(name)} ${escape(version)}`).join(" · ")}</p>` : ""}
    ${result.intake?.delivery_notes ? `<details class="log-preview"><summary>查看计算与交付说明</summary><pre>${escape(result.intake.delivery_notes)}</pre></details>` : ""}
    ${result.intake?.delivery_notes_issue ? `<p class="field-help">${escape(result.intake.delivery_notes_issue)}</p>` : ""}
    ${settings.length ? `<div class="table-wrap"><table aria-label="轨道与找峰参数"><thead><tr><th>产物</th><th>运行参数</th><th>文件</th></tr></thead><tbody>
      ${settings.map(([name, row]) => {
        const params = [row.normalization, row.bin_bp && `${row.bin_bp} bp`, peakModeLabel(row.peak_mode),
          row.qvalue && `q = ${row.qvalue}`, row.broad_cutoff && `宽峰弱区域 q = ${row.broad_cutoff}`,
          row.duplicate_mode && (row.duplicate_mode === "remove" ? "移除宿主重复" : "标记并保留宿主重复"),
          row.spikein_fragments && `外标 ${count(row.spikein_fragments)} 对，缩放 × ${Number(Number(row.scale_factor).toPrecision(7))}`,
          row.tool_version && `MACS3 ${row.tool_version.replace(/^macs3\s+/i, "")}`, row.scope === "whole_genome" && "全基因组"].filter(Boolean);
        return `<tr><th scope="row">${escape(names[name] || name)}</th><td>${escape(params.join(" · ") || "—")}</td>
          <td><a href="${escape(prefix + "/files/" + name)}" download>下载</a></td></tr>`;
      }).join("")}</tbody></table></div>` : ""}
    <div class="library-files">${Object.entries(result.tables).map(([name, url]) => `<a href="${escape(url)}" download>${escape(name)}</a>`).join("")}
      ${result.view ? `<a href="${escape(result.view.reference.url)}" download>染色体长度表</a>` : ""}</div>
    ${Object.entries(scopes).map(([role, label]) => {
      const files = reports.filter(row => row.role === role && !["tss_matrix", "average_signal"].includes(row.kind));
      return files.length ? `<details class="log-preview"><summary>${label}（${files.length}）</summary><ul class="delivery-file-list">
        ${files.map(row => `<li><a href="${escape(row.url)}" download>${escape(row.label)}</a><span>${bytes(row.bytes)}</span></li>`).join("")}</ul></details>` : "";
    }).join("")}
  </section>`;
}

function renderExploration(data, prefix, frame) {
  const [a, b] = data.samples;
  const cpm = value => Number(value).toFixed(2);
  const confounding = a.condition !== b.condition || a.batch !== b.batch;
  const metrics = [
    ["样本编号", s => s.sample_id],
    ["处理条件", s => s.condition],
    ["测序批次", s => s.batch],
    ["有效片段", s => count(s.effective_fragments)],
    ["候选峰", s => count(s.peak_count)],
    ["落峰比例", s => percent(s.overlaps / s.effective_fragments)]
  ];
  return `<section class="library-section exploration-summary"><h2>${escape(data.target)} · ${escape(a.group)} 与 ${escape(b.group)}</h2>
    <p>探索性比较，每组一份。正式差异峰等待独立重复确认。${confounding ? "两份样本的处理或批次有差别，也可能影响信号。" : ""}</p>
    <div class="table-wrap"><table aria-label="比较样本"><thead><tr><th>样本</th><th>A · ${escape(a.group)}</th><th>B · ${escape(b.group)}</th></tr></thead>
    <tbody>${metrics.map(([name, show]) => `<tr><th scope="row">${name}</th><td>${escape(show(a))}</td><td>${escape(show(b))}</td></tr>`).join("")}</tbody></table></div>
    <p>共 ${count(data.consensus_peaks)} 个统一峰区间。按每百万有效片段计数（CPM）比较，${escape(a.group)} 较高的有 ${count(data.directions.A)} 个，${escape(b.group)} 较高的有 ${count(data.directions.B)} 个，两者相同的有 ${count(data.directions.equal)} 个。</p>
    <p>10 kb 窗口信号相关系数 ${Number(data.spearman_10kb).toFixed(3)}，峰覆盖碱基的重叠比例（Jaccard）为 ${percent(data.peak_jaccard)}。</p>
    <h3>各样本信号高出对方最多的区域</h3>
    <p class="field-help">按 CPM 差值每侧最多展示 3 个区域。点位置可查看两条轨道。</p>
    <div class="table-wrap"><table aria-label="探索性区域"><thead><tr><th>位置</th><th>${escape(a.group)} CPM</th><th>${escape(b.group)} CPM</th><th>B 减 A</th></tr></thead>
    <tbody>${(data.examples || []).map((r, i) => `<tr><th scope="row"><button type="button" class="button secondary" data-explore-region="${i}" title="在轨道中查看">${escape(r.chrom)}:${count(Number(r.start) + 1)}–<wbr>${count(Number(r.end))}</button></th><td>${cpm(r.CPM_A)}</td><td>${cpm(r.CPM_B)}</td><td>${cpm(r.CPM_B_minus_A)}</td></tr>`).join("")}</tbody></table></div>
    <div class="library-files"><a href="${prefix}/downstream/descriptive_peaks" download>下载全部区域比较</a><a href="${prefix}/downstream/counts" download>原始片段计数</a><a href="${prefix}/downstream/consensus_peaks" download>统一峰集 BED</a></div>
    ${data.publication ? `<details class="log-preview"><summary>已并列交付 · Slurm ${escape(data.job_id)}</summary><p>delivery/${escape(data.publication.archive)}<br>SHA-256 ${escape(data.publication.sha256)}</p></details>` : ""}
    </section><section class="library-section" id="exploration-tracks"><h3>两个样本的同尺度轨道</h3><div class="igv-view-area"><iframe class="igv-comparison" loading="lazy" src="${frame}" title="两组探索性比较的 IGV 轨道"></iframe></div></section>`;
}

async function loadContrasts() {
  const node = $("#history-contrasts");
  try {
    const options = (await api("/api/supercomputer-results/history-comparison")).filter(r=>!r.package_id);
    node.hidden = !options.length;
    node.innerHTML = '<h2>探索性比较</h2>' + options.map(r=>`<div class="library-section-heading"><p>${escape(r.label)}</p>
      ${r.package_id ? `<a class="button secondary" href="#${resultPackageRoute(r.package_id,r.sample_id)}">查看比较</a>` :
        r.run_id && r.status === 'remote_pending' ? `<a class="button secondary" href="#history/${escape(r.run_id)}">查看进度</a>` :
        `<button class="button primary" data-history-contrast="${escape(r.contrast)}">让 Agent 比较</button>`}</div>`).join('');
  } catch(error) {
    node.hidden = false;
    node.textContent = error.message;
  }
}

function renderResultPackage(result, packageId, pair) {
  const prefix = resultPackagePath(packageId, result.sample_id);
  const frame = `/igv-view.html?package=${encodeURIComponent(packageId)}&amp;sample=${encodeURIComponent(result.sample_id)}`;
  if (result.exploration) return renderExploration(result.exploration,prefix,frame);
  const metrics = Object.entries(result.metrics);
  const settings = (result.intake?.samples || []).map(sample => sample.tss);
  const signal = result.intake?.signal;
  const average = result.intake?.average_signal;
  const matrix = signal || settings[0];
  const showMatrix = signal || (matrix && settings.every(row => row && ["regions", "upstream_bp", "downstream_bp", "bin_bp"].every(key => row[key] === matrix[key])));
  const signalFiles = (result.reports || []).filter(row => ["tss_matrix", "average_signal"].includes(row.kind));
  const actions = pair ? `<a class="button secondary" href="#${sampleLibraryRoute(result.sample_id)}">查看样本与实验核对</a>` :
    `${sampleContextButton(result.sample_id, packageId)} <a class="button primary" href="#${workspaceRoute(result.sample_id, packageId)}">${result.summary ? "在工作台复核" : "在工作台查看"}</a>`;
  return `<section class="library-section">
    <div class="sample-heading library-section-heading"><div><h2>${escape(result.sample_id)}</h2>
      <p>参考 ${escape(result.reference)}${result.control_id ? ` · 匹配 IgG ${escape(result.control_id)}` : " · 样本表无匹配 IgG"}${result.sample_metadata?.batch ? ` · 批次 ${escape(result.sample_metadata.batch)}` : ""}${result.storage === "remote" ? " · 轨道和报告通过 SSH 读取" : ""}</p></div>
      <div class="section-actions">${actions}</div></div>
    ${result.issues.length ? `<details class="log-preview"><summary>需要补齐或核对的文件（${result.issues.length} 项）</summary>
      <ul>${result.issues.map(issue => `<li>${escape(issue)}</li>`).join("")}</ul></details>` : '<p class="field-help">登记文件已通过本次检查。</p>'}
    ${result.retained_files?.length ? `<details class="log-preview"><summary>已交付，文件留在超算（${result.retained_files.length} 项）</summary>
      <ul>${result.retained_files.map(file => `<li>${escape(file)}</li>`).join("")}</ul></details>` : ""}
    ${metrics.length ? `<div class="table-wrap"><table aria-label="已校验的峰数和落峰比例"><thead><tr>
      <th scope="col">峰集</th><th scope="col">候选峰数</th><th scope="col">平均峰宽（bp）</th><th scope="col">目标落峰比例</th><th scope="col">IgG 落峰比例</th></tr></thead><tbody>
      ${metrics.map(([key, row]) => `<tr><th scope="row">${key === "baseline" ? "无 IgG 找峰" : "带 IgG 找峰"}</th>
      <td>${count(row.peak_count)}</td><td>${result.peak_widths?.[key]?.toFixed(1) ?? "—"}</td>
      <td>${percent(row.target.frip)}</td><td>${percent(row.igg?.frip)}</td></tr>`).join("")}</tbody></table></div>` : ""}
  </section>
  ${renderProcessing(result, packageId)}
  ${renderIggPairing(result, packageId)}
  ${renderPackageIntake(result.intake, result.tables["qc.tsv"])}
  ${renderPackageRerun(result, packageId)}
  ${result.view ? `<section class="library-section" aria-labelledby="package-tracks"><div class="library-section-heading">
    <h3 id="package-tracks">交付包的轨道与候选峰</h3><div class="section-actions">
      <a class="button secondary" href="#tracks/${encodeURIComponent(packageId)}/${encodeURIComponent(result.sample_id)}">加入多样本比较</a>
      <a class="button secondary" href="${frame}" target="_blank" rel="noopener">宽屏查看</a></div></div>
    <div class="igv-view-area"><iframe class="igv-comparison" loading="lazy" src="${frame}" title="结果包的 IGV 轨道"></iframe></div></section>` : ""}
  ${Object.keys(result.images).length ? `<section class="library-section"><h3>基因起点附近的信号热图</h3>
    ${showMatrix ? `<p class="field-help">${signal?.sample_labels?.length ? `${count(signal.sample_labels.length)} 条轨道，` : ""}${count(matrix.regions)} 个基因起点区间。上游 ${count(matrix.upstream_bp)} bp，下游 ${count(matrix.downstream_bp)} bp，分箱 ${count(matrix.bin_bp)} bp。</p>` : ""}
    ${result.intake?.signal_issue ? `<p class="field-help">${escape(result.intake.signal_issue)}</p>` : ""}
    <div class="package-heatmaps">${Object.entries(result.images).map(([name, url]) => {
      const label = name === "target-tss.png" ? (signal?.sample_labels?.length > 1 ? "目标与 IgG 信号热图" : "目标热图") : "IgG 热图";
      return `<figure><img class="result-plot" src="${escape(url)}" loading="lazy" alt="${label}">
        <figcaption>${label} · <a href="${escape(url)}" download>下载 PNG</a></figcaption></figure>`;
    }).join("")}</div>
    ${signalFiles.length ? `<div class="library-files">${signalFiles.map(row => `<a href="${escape(row.url)}" download>${escape(row.label)}</a>`).join("")}</div>` : ""}
    ${average ? `<details class="log-preview"><summary>查看每个分箱的平均信号（${average.rows.length} 行）</summary>
      <div class="table-wrap"><table aria-label="TSS 平均信号"><thead><tr><th>起点（bp）</th><th>终点（bp）</th>
      ${average.labels.map(label => `<th>${escape(label)} ${escape(result.run_parameters?.["target.bw"]?.normalization || "信号")}</th>`).join("")}</tr></thead><tbody>
      ${average.rows.map(row => `<tr>${row.map(value => `<td>${escape(value)}</td>`).join("")}</tr>`).join("")}</tbody></table></div></details>` : ""}</section>` : ""}
  ${renderDeliveryFiles(result, prefix)}
  <section class="library-section" aria-labelledby="package-downstream">
    <div class="library-section-heading"><h3 id="package-downstream">下游结果</h3>
      <div class="run-actions">
        <a class="button secondary" href="${prefix}/report" download>下载样本报告</a>
        <a class="button secondary" href="/api/result-packages/${encodeURIComponent(packageId)}/reports/project" download>下载项目报告</a>
      </div></div>
    ${result.intake?.design?.targets === 1 ? '<p class="field-help">本包只有一份目标样本。重复一致性和组间差异分析需要对应的分组与生物学重复。</p>' : ""}
    ${result.comparison_options?.length ? `<form data-peak-comparison="${escape(prefix)}">
      <div class="field"><label for="peak-comparison-target">选择另一份同靶点超算交付包</label>
        <select id="peak-comparison-target" name="other_package" required><option value="">请选择样本</option>
          ${result.comparison_options.map(item => `<option value="${escape(item.package_id)}">${escape(item.sample_id)}${item.batch ? " · " + escape(item.batch) : ""}</option>`).join("")}
        </select></div>
      <p class="field-help">Agent 用现有 BAM 和候选峰提交超算，回收共同峰、片段计数和一致性结果。</p>
      <button class="button primary" type="submit">让 Agent 计算共同峰</button>
      <p class="inline-error" role="alert" hidden></p></form>` : ""}
    <button class="button secondary" type="button" data-package-downstream="${escape(prefix)}" aria-controls="package-downstream-results">查看下游结果</button>
    <div id="package-downstream-results" aria-live="polite"></div>
    ${renderPackageSources(result.evidence_sources, prefix)}
  </section>`;
}

async function loadResultPackage(packageId, sampleId, reloadCatalog = true) {
  const request = ++state.packageLoad;
  const content = $("#result-package-content"), status = $("#result-package-status");
  content.innerHTML = "";
  status.textContent = "正在读取交付…";
  try {
    if (reloadCatalog) await loadPackageTargets();
    if (request !== state.packageLoad) return;
    renderSampleSelection();
    const samples=workflowSamples().filter(row=>row.packageId);
    const chosen=packageId || samples[0]?.packageId;
    if(!chosen) {
      status.textContent="连接超算后点击「刷新同步」接收已完成的交付。";
      return;
    }
    const pair=state.catalog.pairs.flat().find(v=>v.packageId===chosen);
    if(pair) content.innerHTML='<a href="#comparisons">← 返回双样本比较</a>';
    else if(samples.some(s=>s.packageId===chosen)) content.innerHTML=`<div class="field"><label for="result-package-select">原始交付</label><select id="result-package-select">
      ${samples.map(row=>`<option value="${escape(row.packageId)}" ${row.packageId===chosen ? "selected":""}>${escape(row.sampleId)}</option>`).join("")}</select></div>`;
    else content.innerHTML='<a href="#samples">← 返回真实样本</a>';
    const {targets} = await api(`/api/result-packages/${encodeURIComponent(chosen)}`);
    if (request !== state.packageLoad) return;
    const selected = sampleId || targets[0].sample_id;
    if (targets.length > 1) content.insertAdjacentHTML("beforeend", `<div class="field"><label for="result-package-target">目标样本</label>
      <select id="result-package-target" data-package="${escape(chosen)}">${targets.map(row => `<option value="${escape(row.sample_id)}" ${row.sample_id === selected ? "selected" : ""}>${escape(row.sample_id)}</option>`).join("")}</select></div>`);
    const result = await api(resultPackagePath(chosen, selected));
    if (request !== state.packageLoad) return;
    if (result.exploration) content.querySelector('#result-package-target')?.closest('.field')?.remove();
    status.textContent = pair ? pair.ids.join(" 与 ") + (pair.job ? " · Slurm "+pair.job : "") : `${samples.length} 份样本有原始交付`;
    content.insertAdjacentHTML("beforeend", renderResultPackage(result, chosen, pair));
    if (packageId) content.scrollIntoView({block:'start'});
  } catch (error) {
    if (request === state.packageLoad) status.textContent = error.message;
  }
}

const sshPending = () => ["connecting", "waiting", "cancelling"].includes(state.ssh.login.phase);
const sshPanelVisible = () => !$("#supercomputer-access").closest(".view").hidden;
const syncRunning = (phase = state.sync.snapshot.phase) => ["discovering", "originals", "comparisons", "differential"].includes(phase);

function renderSshButtons() {
  const {connection, config, busy} = state.ssh, pending = sshPending();
  const field = $("#supercomputer-ssh-config");
  const edited = field.value !== config;
  const connected = connection === "connected", start = $("#supercomputer-ssh-start"), cancel = $("#supercomputer-ssh-cancel");
  const save = $("#supercomputer-ssh-save"), disconnect = $("#supercomputer-ssh-disconnect");
  start.hidden = pending || (connected && !edited);
  start.textContent = edited && config !== null ? "保存并连接" : "连接 SSH";
  start.disabled = field.disabled = busy || pending;
  const user = $("#supercomputer-ssh-user");
  user.disabled = busy || pending;
  if (!user.hidden && !user.value.trim()) start.disabled = true;
  save.hidden = pending || !user.hidden;
  save.disabled = busy || !edited;
  disconnect.hidden = pending || !connected;
  disconnect.disabled = busy;
  cancel.hidden = connected || !pending;
  cancel.disabled = busy || state.ssh.login.phase === "cancelling";
  $("#supercomputer-ssh-send").disabled = busy;
  const syncButton = $("#sync-supercomputer-results");
  const syncing = state.sync.starting || syncRunning();
  syncButton.textContent = syncing ? "同步中" : "刷新同步";
  syncButton.disabled = !connected || edited || busy || pending || syncing || !!state.ssh.directoryIssue;
}

function renderSupercomputerConnection({connection, login = {}, config, account, directories, directory_issue, team_login}) {
  const status = $("#supercomputer-connection"), response = $("#supercomputer-ssh-response");
  const field = $("#supercomputer-ssh-config");
  const previousPrompt = state.ssh.login.prompt?.id;
  const connected = connection === "connected", prompt = connected ? null : login.prompt;
  state.ssh.connection = connection;
  state.ssh.login = connected ? {} : login;
  state.ssh.directoryIssue = directory_issue;
  if (config !== undefined) {
    if (field.value === (state.ssh.config ?? field.defaultValue)) field.value = config;
    state.ssh.config = config;
    const user = $("#supercomputer-ssh-user");
    user.hidden = $("#supercomputer-ssh-user-label").hidden = !team_login;
    field.hidden = $("#supercomputer-ssh-config-label").hidden = !!team_login;
    if (team_login) user.value = field.value.match(/^\s*User[ \t]+([^\s]*)/m)?.[1] || "";
  }
  status.classList.toggle("running", connected || sshPending());
  status.textContent = connected ? "超算已连接" : prompt ? "等待 SSH 验证" :
    login.phase === "cancelling" ? "正在取消 SSH 登录…" : sshPending() ? "正在连接 SSH…" :
      connection === "disconnected" ? "超算未连接" : "超算连接不可用";
  $("#supercomputer-ssh-message").textContent = connected ? "" : login.message || "";
  $("#supercomputer-ssh-account").textContent = account && (connected || sshPending()) ?
    `${connected ? "当前账号" : "登录账号"} ${account}` : "";
  if (directories !== undefined) {
    $("#supercomputer-delivery-directory").textContent = directories.length ?
      `交付目录 ${directories[0]}${directories.length > 1 ? ` · 另登记 ${directories.length - 1} 个交付目录` : ""}` : directory_issue;
  }
  $("#supercomputer-ssh-challenge").hidden = !prompt;
  if (!prompt || prompt.id !== previousPrompt) response.value = "";
  if (prompt) {
    const label = {password: "SSH 密码", code: "验证码", passphrase: "SSH 私钥口令"}[prompt.kind];
    $("#supercomputer-ssh-prompt").textContent = label;
    $("#supercomputer-ssh-send").textContent = prompt.kind === "password" ? "提交密码" : `提交${label}`;
    response.inputMode = prompt.kind === "code" ? "numeric" : "text";
    if (prompt.id !== previousPrompt && sshPanelVisible()) response.focus();
  }
  renderSshButtons();
}

function renderFirstPassLogin() {
  const {intent} = state.firstPass;
  $("#first-pass-login").hidden = !intent;
  $("#first-pass-login-message").textContent = intent ? `${intent} · 登录后请返回核对文件和设置，再确认提交。` : "";
}

$("#return-first-pass").addEventListener("click", () => {
  if (!state.firstPass.intent) return;
  const route = iggPairing.dataset.route;
  state.firstPass.intent = null;
  go(route);
  clearIggPairingCheck();
  renderIggPairingControls();
  iggPairing.showModal();
});

async function loadSupercomputerConnection() {
  clearTimeout(state.ssh.poll);
  const request = ++state.supercomputerCheck;
  try {
    const response = await api("/api/supercomputer-results");
    if (request === state.supercomputerCheck) renderSupercomputerConnection(response);
  } catch {
    if (request === state.supercomputerCheck) {
      state.ssh.connection = null;
      $("#supercomputer-connection").textContent = "暂时无法检查超算连接。";
      renderSshButtons();
    }
  } finally {
    if (request === state.supercomputerCheck && sshPending() && sshPanelVisible()) {
      state.ssh.poll = setTimeout(loadSupercomputerConnection, 650);
    }
  }
}

async function postSupercomputerLogin(action, payload = {}) {
  if (state.ssh.busy) return;
  if (action === "cancel") {
    state.firstPass.intent = null;
    renderFirstPassLogin();
  }
  state.ssh.busy = true;
  state.supercomputerCheck++;
  clearTimeout(state.ssh.poll);
  $("#supercomputer-ssh-error").textContent = "";
  $("#supercomputer-ssh-feedback").textContent = "";
  renderSshButtons();
  try {
    await api(`/api/supercomputer-results/ssh/${action}`, {method: "POST", body: JSON.stringify(payload)});
    if (payload.config !== undefined) state.ssh.config = payload.config;
    if (action === "settings") $("#supercomputer-ssh-feedback").textContent = "SSH 配置已保存。";
  } catch (error) {
    $("#supercomputer-ssh-error").textContent = error.message;
  } finally {
    await loadSupercomputerConnection();
    state.ssh.busy = false;
    renderSshButtons();
  }
}

$("#supercomputer-ssh-form").addEventListener("submit", event => {
  event.preventDefault();
  if ($("#supercomputer-ssh-start").hidden || $("#supercomputer-ssh-start").disabled) return;
  postSupercomputerLogin("connect", {config: $("#supercomputer-ssh-config").value});
});
$("#supercomputer-ssh-user").addEventListener("input", event => {
  const field = $("#supercomputer-ssh-config");
  field.value = field.value.replace(/^([ \t]*User)[ \t]*.*$/m, (_, key) => key + " " + event.target.value.trim());
  field.dispatchEvent(new Event("input"));
});
$("#supercomputer-ssh-config").addEventListener("input", () => {
  $("#supercomputer-ssh-feedback").textContent = "";
  renderSshButtons();
});
$("#supercomputer-ssh-save").addEventListener("click", () =>
  postSupercomputerLogin("settings", {config: $("#supercomputer-ssh-config").value}));
$("#supercomputer-ssh-disconnect").addEventListener("click", () =>
  postSupercomputerLogin("disconnect", {config: state.ssh.config}));
$("#supercomputer-ssh-challenge").addEventListener("submit", event => {
  event.preventDefault();
  const prompt = state.ssh.login.prompt, field = $("#supercomputer-ssh-response");
  if (!prompt || state.ssh.busy || !field.value) return;
  const response = field.value;
  field.value = "";
  postSupercomputerLogin("respond", {prompt_id: prompt.id, response});
});
$("#supercomputer-ssh-cancel").addEventListener("click", () => postSupercomputerLogin("cancel"));

function syncMessage(sync) {
  if (sync.phase === "idle") return "";
  if (sync.phase === "failed") return sync.error;
  if (sync.phase === "finished") {
    const {packages, errors, originals, differential = [], reruns = []} = sync.result;
    const ready = originals ? `已同步 ${count(originals)} 份原始交付，可在分析工作台选样本。` : "未找到可同步的原始交付。";
    const comparisons = packages.length - originals;
    return ready + (comparisons ? ` 双样本比较 ${count(comparisons)} 份。` : "") +
      (reruns.length ? ` 重跑记录 ${count(reruns.length)} 份。` : "") +
      (differential.length ? ` 差异分析及验收记录 ${count(differential.length)} 份。` : "") +
      (errors.length ? ` 部分内容同步失败。 ${errors.map(row => `${row.folder} · ${row.message}`).join("。")}` : "");
  }
  const phaseText = {
    discovering: "正在查找超算交付…",
    originals: `正在核对第 ${count(sync.current)} / ${count(sync.total)} 份原始交付…`,
    comparisons: "正在同步双样本比较和重跑记录…",
    differential: "正在同步差异分析及验收记录…",
  }[sync.phase];
  const ready = sync.originals ? ` 已有 ${count(sync.originals)} 份原始交付可用。` : "";
  const seconds = Math.max(0, Math.floor((Date.now() - Date.parse(sync.started_at)) / 1000));
  const elapsed = Number.isFinite(seconds) && seconds > 0 ? ` 已用时 ${count(seconds)} 秒。` : "";
  return phaseText + ready + elapsed;
}

async function refreshImportedDeliveries() {
  await loadPackageTargets();
  state.libraryData = null;
  renderSampleSelection();
  const workspace = workspacePackagePath();
  state.workspaceData = null;
  if (!$("#view-workspace").hidden) {
    if (workspace) loadWorkspacePackage(workspace);
    renderRun();
  }
  if (!$("#view-samples").hidden) {
    if (!$("#samples-content").hidden) renderSamples();
    if (!$("#comparison-panel").hidden) renderComparisons();
  }
  const match = /^#result-packages(?:\/([^/]+)(?:\/([^/]+))?)?$/.exec(location.hash);
  if (match) loadResultPackage(match[1], match[2], false);
}

async function loadSupercomputerSync(start = false) {
  const sync = state.sync, status = $("#supercomputer-sync-status");
  if (sync.starting || (start && syncRunning())) return;
  clearTimeout(sync.timer);
  const request = ++sync.request;
  if (start) {
    sync.starting = true;
    status.textContent = "正在查找超算交付…";
    renderSshButtons();
  }
  try {
    const next = await api("/api/supercomputer-results/sync", start ?
      {method: "POST", body: JSON.stringify({background: true})} : {});
    if (request !== sync.request) return;
    sync.snapshot = next;
    status.textContent = syncMessage(next);
    const version = [next.id, next.originals, next.phase === "finished"].join("/");
    if ((next.originals || next.phase === "finished") && version !== sync.viewVersion) {
      await refreshImportedDeliveries();
      if (request === sync.request) sync.viewVersion = version;
    }
  } catch (error) {
    if (request === sync.request) status.textContent = error.message;
  } finally {
    if (request === sync.request) {
      sync.starting = false;
      renderSshButtons();
      if (syncRunning()) sync.timer = setTimeout(loadSupercomputerSync, 1500);
      else if (sshPanelVisible() && sync.snapshot.phase === "failed") loadSupercomputerConnection();
    }
  }
}

async function loadRerunResults(runId, packageId, sampleId) {
  const request = ++state.rerunLoad;
  const content = $("#rerun-results-content"), status = $("#rerun-results-status");
  const subtitle = $("#rerun-results-sample"), back = $("#rerun-results-back");
  content.replaceChildren();
  subtitle.hidden = true;
  back.href = "#" + (packageId ? workspaceRoute(sampleId, packageId) : "workspace");
  status.textContent = "正在读取重跑结果…";
  $("#rerun-results-heading").focus({preventScroll: true});
  window.scrollTo(0, 0);
  try {
    let details, identity, sourceRun;
    if (packageId) {
      const result = await api(resultPackagePath(packageId, sampleId));
      if (request !== state.rerunLoad) return;
      if (!result.rerun) throw new Error("这份交付包暂无通过核对的重跑结果。");
      const sourceId = result.rerun.source_run_id;
      const run = await api(`/api/runs/${encodeURIComponent(sourceId)}`).catch(() => null);
      if (run?.id === sourceId && run.sample_id === result.sample_id) sourceRun = run;
      const frame = `/igv-view.html?package=${encodeURIComponent(packageId)}&sample=${encodeURIComponent(sampleId)}&comparison=rerun`;
      const signals = result.view?.tracks.filter(track => track.format === "bigwig") || [];
      const sameScale = signals.length === 2 && signals[0].autoscaleGroup === signals[1].autoscaleGroup;
      const signalNote = sameScale ? "目标与 IgG 信号共用纵轴。" :
        signals.length < 2 ? "覆盖轨道待补齐。" : "目标与 IgG 信号按各自计算口径显示。";
      identity = [result.sample_id, result.control_id && `匹配 IgG ${result.control_id}`, result.reference, `交付包 ${packageId}`];
      details = renderPackageRerun(result, packageId, true) + `<section class="rerun-visuals" aria-label="重跑轨道对比">
        ${renderIgvViewer(frame, "同一坐标下查看重跑前后的峰。" + signalNote)}
      </section>`;
    } else {
      const run = await api(`/api/runs/${encodeURIComponent(runId)}`);
      if (request !== state.rerunLoad) return;
      back.href = "#" + workspaceRoute(run.sample_id);
      const route = runRerunRoute(run);
      if (!route) throw new Error("这条运行暂无可查看的重跑结果。");
      if (run.calculation_return) return go(route);
      sourceRun = run;
      if (run.remote_rerun?.after) {
        const {plan, job_id: job, after} = run.remote_rerun;
        const base = `/api/runs/${encodeURIComponent(run.id)}`;
        const original = await api(resultPackagePath(run.result_package, run.sample_id)).catch(() => null);
        if (request !== state.rerunLoad) return;
        back.href = "#" + workspaceRoute(run.sample_id, run.result_package);
        identity = [run.sample_id, `匹配 IgG ${plan.control}`, `Slurm 作业 ${job}`];
        details = `<section class="rerun-comparison"><h3>超算重跑前后</h3>${renderRerunMetrics(plan.before, after)}
          <div class="library-files"><a href="${resultPackagePath(run.result_package,run.sample_id)}/files/with-igg.bed" download>首版峰 BED</a>
          <a href="${base}/artifacts/rerun.bed" download>重跑峰 BED</a>
          <a href="${base}/artifacts/peak_qc.tsv" download>重跑统计</a><a href="${base}/artifacts/receipt.json" download>参数与作业记录</a>
          <a href="${base}/artifacts/macs3.log" download>找峰运行日志</a></div></section>
          <section class="library-section"><h3>本次重跑的下游结果</h3>
            ${plan.downstream_version ? rerunDownstream(run.id) : '<p>此历史任务只重算了找峰和落峰统计。</p>'}
          </section>
          ${renderRerunOriginal(original, run.result_package, run.sample_id)}
          ${renderIgvViewer(`/igv-view.html?run=${encodeURIComponent(run.id)}`, "这次只调整了找峰阈值。两轮共用同一份信号，下面的色条显示哪些位置被判为峰。")}
          <a href="#history/${encodeURIComponent(run.id)}">查看对应任务</a>`;
      } else {
        const sample = state.samples.find(item => item.id === run.sample_id);
        const control = sample?.pair?.control_id;
        identity = [run.sample_id, control && `匹配 IgG ${control}`, stamp(run.created_at)];
        details = renderRerunComparison(run, true) + renderRerunImages(run, ["pair-static-figure"]) +
          `<a href="#history/${encodeURIComponent(runId)}">查看对应任务</a>`;
      }
    }
    if (request !== state.rerunLoad) return;
    subtitle.textContent = identity.filter(Boolean).join(" · ");
    subtitle.hidden = false;
    status.textContent = "";
    content.innerHTML = (sourceRun ? `<div id="rerun-results-advice" data-run-id="${escape(sourceRun.id)}"></div>` : "") + details;
    renderVisibleRerunAdvice(sourceRun);
  } catch (error) {
    if (request === state.rerunLoad) status.textContent = error.message;
  }
}

function renderStartButton(run = workspaceRun()) {
  const button = $("#start-demo"), note = $("#input-note");
  const mode = $("#run-mode").value, sample = currentSample();
  const result = state.workspaceData?.result, connected = state.setup.model_connected && state.setup.minimal_summary_allowed;
  const packageMode = !!state.workspacePackage, review = packageMode || mode === "review" || mode === "paired_agent";
  const preset = mode === "normalization" || mode === "igg", toolsReady = state.setup.pipeline_runtime?.ready;
  const local = packageMode && result?.local_review_supported && result.experiment_verification?.has_supplement;
  const model = packageMode ? local || (result?.model_allowed && connected) : modelReady();
  let blocker = "";
  if (packageMode && !local) {
    if (result?.review_issue) blocker = result.igg_pairing_available ? "配对交付核验完成后可复核。" : result.review_issue;
    else if (result && !state.setup.model_key_configured) blocker = state.setup.team_model_setup_available ?
      "请到接入设置填写自己的模型密钥并验证。" : "本机尚未配置模型。请在接入设置查看部署步骤。";
    else if (result && !state.setup.minimal_summary_allowed) blocker = "本机尚未启用交付摘要复核，请检查团队模型设置。";
    else if (result && !result.model_allowed) blocker = "请在接入设置核对这份交付所需的团队授权与模型配置。";
    else if (result && !connected) blocker = "请在接入设置点击「测试模型」，通过后即可复核。";
  } else if (!packageMode && sample?.pair && !model) {
    blocker = modelAuthorized() ? "请在接入设置检查模型连接。" : "该样本的模型复核权限待登记。";
  } else if (!packageMode && ((review && modelAuthorized()) || preset) && !model) {
    blocker = "请在接入设置检查模型连接。";
  } else if (!packageMode && sample && !toolsReady && mode !== "igg") {
    blocker = "本地分析工具尚未就绪。";
  }
  const ready = packageMode ? !!result?.summary && model :
    mode === "paired_agent" ? model :
      preset ? model && !!presetReview(mode) : review ? !!cpmBaseline() : sample?.report_available;
  const busy = state.runs.some(activeRun), runningHere = activeRun(run);
  button.hidden = runningHere || run?.status === "awaiting_rerun";
  button.disabled = busy || state.busy || !ready || !!blocker;
  const hasReview = !!run?.remote_rerun?.after || (run?.mode === "review" && run.status === "completed_review");
  button.classList.toggle("primary", !hasReview || !review);
  button.classList.toggle("secondary", hasReview && review);
  button.textContent = state.busy ? "正在启动…" : packageMode ? (local ? "图文复核" : "模型复核") : review ? (model || sample?.pair ?
    (hasReview ? "再次复核" : "启动模型复核") : "整理本地质控证据") :
    preset ? "运行预设" : model ? "开始分析并复核" : "开始分析";
  note.textContent = blocker || (busy && !runningHere ? "工作台有任务正在运行。" :
    local ? "使用已保存的实验资料和峰统计，在本机复核。" : "");
  const settings = $("#review-settings");
  settings.hidden = !(local || (packageMode && result?.summary && !result.review_issue && blocker));
  settings.textContent = local ? "本地图文模型设置" : "去接入设置";
}

function modelAuthorized(sample = currentSample()) {
  return sample?.pair ? sample.pair.external_model_allowed : state.setup.qc_review_sample_ids?.includes(sample?.id);
}

function modelReady(sample = currentSample()) {
  return state.setup.model_connected && state.setup.minimal_summary_allowed && modelAuthorized(sample);
}

function presetReview(mode) {
  return state.runs.find(run => {
    if (run.mode !== "review" || run.status !== "completed_review" || run.sample_id !== currentSample()?.id || !listedRun(run)) return false;
    const qc = run.track_review?.sent_summaries?.[0]?.qc;
    return mode === "normalization" ? qc?.spikein?.spikein_fragments > 0 :
      qc?.experiment_context?.matched_igg === "unavailable";
  });
}

function renderMode() {
  const select = $("#run-mode"), baseline = cpmBaseline();
  const pair = currentSample()?.pair, name = $("#task-name");
  const options = $("#analysis-options");
  if (!pair && !baseline) options.open = true;
  const pairedOption = select.querySelector('[value="paired_agent"]');
  pairedOption.hidden = pairedOption.disabled = !pair;
  select.querySelector('[value="pipeline"]').disabled = !!pair;
  select.querySelector('[value="review"]').disabled = !pair && !baseline;
  for (const mode of ["normalization", "igg"]) select.querySelector(`[value="${mode}"]`).disabled = !!pair || !presetReview(mode);
  if (pair) select.value = "paired_agent";
  else if (!options.open || select.selectedOptions[0]?.disabled) select.value = baseline ? "review" : "pipeline";
  options.hidden = !!pair || !!state.workspacePackage;
  name.disabled = options.hidden || !options.open;
  if (Object.values(taskNames).includes(name.value)) name.value = taskNames[select.value];
  renderStartButton();
}

function logPreview(url, key, open, title = "工具日志") {
  return `<details class="log-preview" data-detail="${escape(key)}" data-log-url="${escape(url)}" ${open.includes(key) ? "open" : ""}>
    <summary>${escape(title)}</summary><pre tabindex="0" aria-label="${escape(title)}">正在读取日志…</pre>
    <a href="${escape(url)}" download>下载完整日志</a></details>`;
}

const logRequests = new Map();
document.addEventListener("toggle", async (event) => {
  const detail = event.target, url = detail.dataset?.logUrl;
  if (!url || !detail.open) return;
  const pre = detail.querySelector("pre");
  pre.textContent = "正在读取日志…";
  if (!logRequests.has(url)) logRequests.set(url, fetch(url, {headers: {Range: "bytes=-65536"}}).then(async response => {
    if (response.status === 416) return "日志文件暂时为空。";
    if (!response.ok) throw new Error("日志暂时无法读取，可以稍后重试。");
    const text = (await response.text()).trimEnd();
    return text || "日志文件暂时为空。";
  }).finally(() => logRequests.delete(url)));
  try { pre.textContent = await logRequests.get(url); }
  catch (error) { pre.textContent = error.message; }
}, true);

function coverageChart(result, title = "本次区域覆盖轨道") {
  const values = result.preview.points;
  const max = Math.max(1, ...values.filter((value) => value != null));
  const left = 68, right = 568, top = 20, bottom = 185;
  let gap = true;
  const line = values.map((value, index) => {
    if (value == null) { gap = true; return ""; }
    const segment = `${gap ? "M" : "L"}${(left + (index + .5) / values.length * (right - left)).toFixed(1)},${(bottom - value / max * (bottom - top)).toFixed(1)}`;
    gap = false;
    return segment;
  }).join(" ");
  return `<section class="chart-section coverage-chart"><h3>${escape(title)}</h3><p class="chart-unit">覆盖信号（未标准化）</p><div class="fragment-chart"><svg viewBox="0 0 600 245" role="img" aria-label="本次真实 bamCoverage 生成的 chr1 区域覆盖轨道">${[0, .5, 1].map((v) => { const y = bottom - v * (bottom - top); return `<line class="chart-grid" x1="${left}" x2="${right}" y1="${y}" y2="${y}"/><text class="chart-axis" x="${left - 8}" y="${y + 4}" text-anchor="end">${(max * v).toFixed(1)}</text>`; }).join("")}<path class="chart-line" d="${line}"/>${[0, .25, .5, .75, 1].map((v) => `<text class="chart-axis" x="${left + v * (right - left)}" y="208" text-anchor="${v === 1 ? "end" : "middle"}">${(1 + v).toFixed(2)}</text>`).join("")}<text class="chart-axis" x="${right}" y="237" text-anchor="end">chr1 位置（Mb）</text></svg></div><p class="source-note">来自本次 BW，按 200 段均值预览。仅为区域试跑，非全基因组结果。</p></section>`;
}

const evidenceLabels = {sequencing_qc:"测序与清理", pair_filter:"双端过滤", bam_counts:"BAM 比对统计", fragment_qc:"片段与重复",
  bw_statistics:"BigWig 局部信号", global_track:"BigWig 全基因组统计", narrow_peaks:"窄峰与 FRiP", broad_peaks:"宽峰与 FRiP",
  tss_profile:"TSS 平均信号", spikein:"Spike-in", experiment_context:"实验背景与对照", comparison:"本次比较",
  baseline:"无 IgG 候选峰与落峰比例", settings:"分析参数", igv_screen:"被筛掉的峰与 IGV 探索统计", rerun:"重算候选峰与落峰比例"};
const contextLabels = {matched_igg:"匹配 IgG 的情况", target_expectation:"实验靶点与预期富集位点",
  biological_replicates:"生物学重复与分组", spikein_design:"Spike-in 实验设计", target_antibody:"确切修饰与抗体",
  control_design:"实验对照设计", igv_review:"人工 IGV 复核", spikein_quantitation:"Spike-in 定量可比性"};

function renderReviewEvidence(review, open) {
  const payload = review.evidence, qc = payload.qc;
  const sent = review.sent_summaries?.length;
  if (!qc) return `<section class="reused-results"><h3>配对质控证据</h3>
    ${(sent ? review.sent_summaries : [payload]).map((summary, index) => `<details class="log-preview" data-detail="pair-qc-${index}" ${open.includes(`pair-qc-${index}`) ? "open" : ""}>
    <summary>${sent ? index || summary.comparison?.rerun ? "查看比较后请求的摘要" : "查看首轮请求的摘要" : "查看尚未发送的摘要"}</summary>
    <pre>${escape(JSON.stringify(summary, null, 2))}</pre></details>`).join("")}</section>`;
  const included = ["bam_counts", "bw_statistics", ...Object.keys(qc)].map(key => evidenceLabels[key]);
  const absent = ["sequencing_qc", "pair_filter", "tss_profile", "spikein"].filter(key => !qc[key]).map(key => evidenceLabels[key]);
  const context = qc.experiment_context;
  const igg = context.matched_igg === "unavailable" ? "当前样本已确认无匹配 IgG。" : "匹配 IgG 的情况待确认。";
  const unknown = ["target_expectation", "biological_replicates", "spikein_design"]
    .filter(key => context[key] === "unconfirmed").map(key => contextLabels[key]);
  const bam = payload.core.bam_counts, narrow = qc.narrow_peaks, broad = qc.broad_peaks;
  const highlights = [
    qc.sequencing_qc && bam.pre_filter_primary_segments > 0 ?
      `清理后 Q30 碱基比例 ${percent(qc.sequencing_qc.clean_q30)}，主比对率 ${percent(bam.pre_filter_primary_mapped_segments / bam.pre_filter_primary_segments)}。` : "",
    narrow && broad ? `窄峰 FRiP ${percent(narrow.frip)}，宽峰 FRiP ${percent(broad.frip)}。两套峰的覆盖范围不同。` : "",
    qc.spikein ? `有 ${count(qc.spikein.spikein_fragments)} 个 Spike-in 片段。${qc.spikein.same_alignment_processing_as_cpm === false ?
      "轨道使用的 BAM 处理和 CPM 不同。" : "两条轨道的 BAM 可比性尚未确认。"}` : ""
  ].filter(Boolean);
  return `<section class="reused-results"><h3>质控证据</h3>
    <p>${escape(included.join("、"))}</p>
    ${highlights.length ? `<ul class="decision-evidence">${highlights.map(row => `<li>${escape(row)}</li>`).join("")}</ul>` : ""}
    <p class="field-help">${igg}${unknown.length ? `待确认的信息包括${escape(unknown.join("、"))}。` : ""}</p>
    ${absent.length ? `<p class="field-help">缺少经核对的本地产物：${escape(absent.join("、"))}。</p>` : ""}
    <details class="log-preview" data-detail="qc-payload" ${open.includes("qc-payload") ? "open" : ""}><summary>${sent ? "查看首轮请求的证据摘要" : "查看本地尚未发送的证据摘要"}</summary>
      <pre>${escape(JSON.stringify(sent ? review.sent_summaries[0] : payload, null, 2))}</pre>
    </details>
    ${review.comparison ? `<details class="log-preview" data-detail="qc-comparison" ${open.includes("qc-comparison") ? "open" : ""}><summary>比较结果</summary>
      <pre>${escape(JSON.stringify(review.comparison, null, 2))}</pre></details>` : ""}
  </section>`;
}

function renderModelTrace(run, open = [], includeEvidence = true) {
  const entry = (title, d, effect, summary, key, context) => {
    const size = summary?.parameters?.bin_size, stat = summary?.bw_statistics, bam = summary?.bam_counts;
    const hasUpstream = bam?.pre_filter_primary_segments > 0 && bam?.pre_filter_primary_mapped_segments != null;
    const regional = stat?.interval_count > 0 && stat?.nonzero_intervals != null;
    const legacyEvidence = [hasUpstream ? `<li>清理后的主比对率：${percent(bam.pre_filter_primary_mapped_segments / bam.pre_filter_primary_segments)}（过滤前 BAM）</li>` : "",
      bam?.mapped_segments != null ? `<li>过滤后的 BAM：${count(bam.mapped_segments)} 条已比对读段${bam.post_filter_duplicate_segments != null ? `，其中 ${count(bam.post_filter_duplicate_segments)} 条标记为重复` : ""}</li>` : "",
      size != null ? `<li>信号窗口：${escape(size)} bp${regional ? `；所查区域 ${percent(stat.nonzero_intervals / stat.interval_count)} 的窗口有信号` : ""}</li>` : ""].join("");
    const evidence = d.evidence_used?.length ? d.evidence_used.map(name => `<li>${escape(evidenceLabels[name] || name)}</li>`).join("") : legacyEvidence;
    const current = key === "current-track-review";
    const missing = d.missing_information || [];
    const iggCorrection = context?.matched_igg === "unavailable" && missing.some(item => /igg/i.test(item));
    return `<section class="agent-decision${current ? " current-decision" : ""}"><h4>${escape(title)}</h4>
      <p class="decision-result"><span>模型建议</span><strong>${escape(decisionLabel(d))}</strong></p>
      <dl class="decision-summary"><div><dt>实际执行</dt><dd>${escape(effect)}</dd></div>${iggCorrection ? "" : `<div><dt>理由</dt><dd>${escape(modelText(d.reason))}</dd></div>`}</dl>
      ${iggCorrection ? '<p class="field-help">当前样本已确认无匹配 IgG。此轮模型将它错列为待补证据。</p>' : ""}
      <details data-detail="${escape(key)}" ${open.includes(key) ? "open" : ""}><summary>${iggCorrection ? "引用的证据与模型原回复" : "引用的证据和缺失信息"}</summary>
        ${evidence ? `<ul class="decision-evidence">${evidence}</ul>` : ""}<p>${escape(modelText(d.assessment))}</p>
        ${iggCorrection ? `<p>${escape(d.reason)}</p>` : ""}
        ${missing.length ? `<p class="field-help">${iggCorrection ? "原回复所列信息" : run.paired_adaptive && ["exploratory_reviewed", "automated_screened"].includes(context?.igv_review) ? "生信验收时确认" : "模型认为还需确认"}</p><ul class="decision-evidence">${missing.map(item => `<li>${escape(context && Object.hasOwn(contextLabels, item) ? contextLabels[item] : item)}</li>`).join("")}</ul>` : ""}</details></section>`;
  };
  const decisions = run.decisions || [], requests = run.model_requests || [], later = run.linked_reviews || [], review = run.track_review;
  let rows = decisions.map(d => {
    const previous = run.rounds?.find(r => r.index === d.round_index), next = run.rounds?.find(r => r.index === d.round_index + 1);
    const req = requests.find(r => r.round_index === d.round_index);
    const effect = d.action === "finish" ? "未继续重跑。" : next?.status === "completed" ?
      `已重跑：${previous?.parameters?.bin_size ?? "—"} → ${next.parameters.bin_size} bp，产物检查通过。` :
      next ? "已尝试重跑，未产出通过检查的结果。" : activeRun(run) ? "尚未完成重跑。" : "未执行重跑。";
    return entry(d.round_index ? "重跑后 · 模型复评" : "基线后 · 模型建议", d, effect, req?.summary, `assessment-${d.round_index}`);
  }).join("");
  rows += requests.filter(r => r.error && !decisions.some(d => d.round_index === r.round_index)).map(r =>
    `<p class="field-help">${r.round_index ? "重跑后" : "基线后"}未取得可执行的模型建议：${escape(r.error)}。没有据此调整。</p>`).join("");
  const trackEntry = (r, title, key) => {
    const d = r.answer?.decision;
    if (!d) return `<section class="agent-decision"><h4>${escape(title)}</h4><p>${escape(r.error || (r.status === "reviewing" ?
      "尚未收到模型建议。" : r.status === "evidence_ready" ? "完整质控摘要待确认使用范围，暂无本次模型决定。" : "未取得可执行的模型建议，未调整。"))}</p></section>`;
    const effect = run.paired_adaptive ? d.action === "tune_igg_qvalue" ? (run.calculation_return ? "已核对回传的候选峰和落峰统计。" :
      run.calculation_handoff ? "已确认参数，等待计算同学回传。" : r.rerun ? "已生成新的 BED 和落峰统计。" :
      r.error ? "重跑未生成经过校验的结果。" : r.rerun_started ? "正在执行找峰和落峰统计。" :
      run.paired_rerun_accepted === false ? "已选择保留原结果。" : run.paired_rerun_accepted ? "已接受建议，等待工具开始。" : "等待你确认是否重跑。") :
      "采用已有结果，本轮无需重跑。" : r.comparison ? comparisonEffect(r.comparison) : d.action.startsWith("compare_") ?
      "比较未完成。" : "本次无需重跑，保留现有产物。";
    return entry(title, d, effect, r.summary, key, r.evidence?.qc?.experiment_context || r.evidence?.experiment_context);
  };
  if (review) {
    rows += trackEntry(review, review.status === "failed" && !review.answer ? "复核失败原因" : "下一步怎么做", "current-track-review");
    if (review.reassessment?.decision) rows += entry(run.paired_adaptive ? "重跑后 · 模型复评" : "比较后 · 模型复评",
      review.reassessment.decision, run.result_package ? "已复评结果包里已有的两套峰。" : "复评完成，新旧产物均已保存。", null, "qc-reassessment", review.evidence?.qc?.experiment_context || review.evidence?.experiment_context);
    else if (review.answer && review.error) rows += `<p class="inline-error">${escape(review.error)}</p>`;
  }
  if (!rows) rows = `<p class="field-help">${(run.mode === "agent" || run.mode === "review" || run.model_review_requested) && activeRun(run) ? "尚未收到模型建议。" : run.actual_model_requests ? "有模型请求，但没有可执行的建议。" : "本次运行未调用模型，没有模型调整。"}</p>`;
  rows += later.map((r, i) => trackEntry(r, `事后复核 · ${stamp(r.at)}`, `review-${i}`)).join("");
  return `<section class="model-trace agent-decisions" aria-label="模型决策记录"><h3>模型决策记录</h3>${rows}</section>
    ${includeEvidence && review?.evidence ? renderReviewEvidence(review, open) : ""}`;
}

function comparisonEffect(comparison) {
  if (comparison.action === "compare_peak_sets") return "已比较同一 BAM 的候选窄峰与宽峰，保留两套结果。";
  if (comparison.action === "compare_igg") return `已读取带 IgG 的 ${count(comparison.peak_count)} 个候选峰。目标 FRiP ${percent(comparison.target.frip)}，IgG FRiP ${percent(comparison.igg.frip)}。`;
  return `已用 ${comparison.bin_bp ?? comparison.window_bp} bp 对比现有区域信号，保留原轨道。`;
}

function renderAgent(run, content) {
  const open = content.dataset.runId === run.id ? Array.from(content.querySelectorAll("details[open]")).map(n => n.dataset.detail) : [];
  const rounds = run.rounds || [], decisions = run.decisions || [];
  const link = (round, name) => `/api/runs/${encodeURIComponent(run.id)}/rounds/${round}/artifacts/${name}`;
  content.dataset.runId = run.id;
  content.innerHTML = `<div class="run-topline"><h3>${escape(run.name)}</h3><p>${escape(run.sample_id)} · ${stamp(run.created_at)}</p></div>
    ${activeRun(run) ? `<p class="run-disclaimer" role="status">${escape(run.message)}</p>` : ""}
    <p class="source-note">工程目标：生成 50 bp 区域轨道，基线为 25 bp。窗口调整不代表实验质量改善。</p>
    ${rounds.length ? `<div class="table-wrap agent-comparison"><table><thead><tr><th>轮次</th><th>窗口</th><th>执行 / 文件检查</th><th>结果</th></tr></thead><tbody>${rounds.map(r => `<tr><td>${r.index ? "重跑" : "基线"}</td><td>${r.parameters.bin_size} bp</td><td>${r.status === "completed" ? "退出正常 / 通过" : escape(runLabel(r))}</td><td>${r.status === "completed" ? `<a href="${link(r.index, "coverage.bw")}" download>BW</a> <a href="${link(r.index, "tool.log")}" download>日志</a>` : "—"}</td></tr>`).join("")}</tbody></table></div>` : ""}
    ${renderModelTrace(run, open)}
    ${!activeRun(run) && !(run.status === "completed_agent" && decisions.at(-1)?.reason === run.end_reason) ? `<p class="run-disclaimer ${run.status === "failed" ? "inline-error" : ""}" role="${run.status === "failed" ? "alert" : "status"}">结束原因：${escape(modelText(run.end_reason || run.message))}</p>` : ""}
    ${state.pollError ? `<p class="inline-error" role="alert">${escape(state.pollError)}</p>` : ""}${state.runError ? `<p class="inline-error" role="alert">${escape(state.runError)}</p>` : ""}
    <div class="agent-rounds">${rounds.filter(r => r.status === "completed").map(r => coverageChart(r.result, `${r.index ? "重跑" : "基线"} · ${r.parameters.bin_size} bp`)).join("")}</div>
    ${rounds.filter(r => r.artifacts?.some(f => f.name === "tool.log")).map(r => logPreview(link(r.index, "tool.log"), `round-log-${r.index}`, open, r.index ? "重跑工具日志" : "基线工具日志")).join("")}
    <div class="run-actions">${activeRun(run) ? `<button class="button danger" data-cancel="${escape(run.id)}" ${state.stopping.has(run.id) ? "disabled" : ""}>${state.stopping.has(run.id) ? "正在停止…" : "停止任务"}</button>` : ""}<a class="button secondary" href="/api/runs/${encodeURIComponent(run.id)}/report" download>下载运行记录</a></div>
    <details data-detail="steps" ${open.includes("steps") ? "open" : ""}><summary>运行步骤</summary><ol class="timeline">${run.steps.map((step, i) => `<li class="timeline-step"><span class="step-number">${i + 1}</span><div><strong>${escape(step.label)}</strong><span class="step-state">${escape({pending:"未开始",running:"进行中",done:"完成",failed:"失败",cancelled:"已停止",skipped:"未执行"}[step.status] || step.status)}</span><p>${escape(step.detail)}</p></div></li>`).join("")}</ol></details>
    <details data-detail="events" ${open.includes("events") ? "open" : ""}><summary>事件记录</summary><ul class="event-list">${run.events.map(event => `<li><time>${stamp(event.at, true)}</time><span>${escape(event.message)}</span></li>`).join("")}</ul></details>`;
}

function renderSampleSelection() {
  const groups = new Map();
  const chosen = state.workspacePackage;
  const bySample = new Map(workflowSamples().filter(row => row.packageId).map(row => [row.sampleId, row]));
  if (chosen && state.packageTargets.some(p => p.packageId === chosen.packageId && p.fromSupercomputer)) {
    bySample.set(chosen.sampleId, {...chosen, fromSupercomputer: true});
  }
  const cases = [...bySample.values(), ...state.packageTargets.filter(row => !row.fromSupercomputer)];
  if (chosen && !cases.some(row => row.packageId === chosen.packageId && row.sampleId === chosen.sampleId)) cases.push(chosen);
  const occurrences = new Map(state.samples.map(item => [item.id, 1]));
  for (const {sampleId} of cases) occurrences.set(sampleId, (occurrences.get(sampleId) || 0) + 1);
  for (const {packageId, sampleId, fromSupercomputer} of cases) {
    const group = fromSupercomputer ? "超算样本" : `交付包 ${packageId}`;
    const options = groups.get(group) || [];
    options.push(`<option value="${escape(packageId)}/${escape(sampleId)}">${escape(sampleId)}</option>`);
    groups.set(group, options);
  }
  const local = state.samples.map(item => `<option value="${escape(item.id)}">${escape(item.label)}${occurrences.get(item.id) > 1 ? "（本地）" : ""}</option>`);
  const packages = [...groups].map(([label, options]) => `<optgroup label="${escape(label)}">${options.join("")}</optgroup>`);
  const select = $("#sample-select");
  const options = packages.join("") + (local.length ? `<optgroup label="本地样本">${local.join("")}</optgroup>` : "");
  select.innerHTML = options ? '<option value="" disabled>请选择样本</option>' + options : '<option value="">暂无样本</option>';
  const desired = chosen ? `${chosen.packageId}/${chosen.sampleId}` : currentSample()?.id || "";
  select.value = desired;
  if (select.selectedIndex < 0) select.value = "";
  select.disabled = !options;
}

function evidenceTable(columns, rows) {
  return `<div class="table-wrap workspace-quick-table"><table class="workspace-evidence-table" aria-label="复核统计"><thead><tr>
    <th scope="col">指标</th>${columns.map(column => `<th scope="col" class="numeric">${column}</th>`).join("")}</tr></thead>
    <tbody>${rows.map(([label, ...values]) => `<tr><th scope="row">${label}</th>
      ${values.map(value => `<td class="numeric">${value}</td>`).join("")}</tr>`).join("")}</tbody></table></div>`;
}

function pairedEvidenceTable(baseline, comparison, phaseLabels = false) {
  const sets = [
    [baseline, "无 IgG 找峰", "首轮摘要"],
    [comparison, "带 IgG 找峰", "比较时补充"],
  ].filter(([row]) => row);
  if (!sets.length) return "";
  const metric = (name, format) => [name, ...sets.map(([row]) => format(row))];
  const rows = [
    metric("候选峰数", row => count(row.peak_count)),
    metric("目标落峰比例", row => percent(row.target?.frip)),
    ...(sets.some(([row]) => row.igg) ? [metric("IgG 落峰比例", row => percent(row.igg?.frip))] : []),
  ];
  return evidenceTable(sets.map(([, name, phase]) => name + (phaseLabels ? ` <span>${phase}</span>` : "")), rows);
}

function summaryDetails(title, summaries, open = []) {
  if (!summaries.length) return "";
  return `<details class="log-preview workspace-disclosure" data-detail="model-input" ${open.includes("model-input") ? "open" : ""}>
    <summary>${title}</summary>
    ${summaries.map(([label, payload]) => `${label ? `<h4>${label}</h4>` : ""}
    <pre>${escape(JSON.stringify(payload, null, 2))}</pre>`).join("")}</details>`;
}

function renderPackageBasis(result, prefix) {
  const summary = result.summary;
  const comparison = result.comparison;
  const table = pairedEvidenceTable(result.metrics?.baseline, result.metrics?.comparison, !!summary && !summary.comparison);
  if (!summary) return table || "<p>暂无通过核对的峰统计。</p>";
  const {settings, baseline, spikein} = summary;
  const counts = result.processing?.spikein_fragments, cutoff = result.run_parameters?.["baseline.bed"]?.broad_cutoff;
  const manual = counts?.[result.sample_id] && counts?.[result.control_id] ?
    `${count(counts[result.sample_id])} / ${count(counts[result.control_id])}（人工录入，用于缩放）` : "";
  return `<p>比较目标信号保留和 IgG 背景，判断是否保留候选峰或补充证据。</p>
    <dl class="workspace-facts evidence-settings">
      <div><dt>覆盖轨道</dt><dd>${escape(settings.normalization)} · ${count(settings.bin_bp)} bp</dd></div>
      <div><dt>找峰参数</dt><dd>${escape(peakModeLabel(settings.peak_mode))} · q ≤ ${escape(settings.qvalue)}${cutoff ? " · 宽区域 q ≤ " + escape(cutoff) : ""}</dd></div>
      <div><dt>有效片段（目标 / IgG）</dt><dd>${count(baseline.target.fragments)} / ${count(baseline.igg.fragments)}</dd></div>
      <div><dt>Spike-in 片段（目标 / IgG）</dt><dd>${manual || (spikein ? `${count(spikein.target)} / ${count(spikein.igg)}` : "本次交付待确认")}</dd></div>
    </dl>
    ${table}
    <div class="workspace-evidence-details">
      ${summaryDetails("查看拟发送摘要", [["首轮", summary], ...(comparison && !summary.comparison ? [["需要比较时", { ...summary, comparison }]] : [])])}
      ${renderPackageSources(result.evidence_sources, prefix)}
    </div>`;
}

function renderLocalBasis(sample, baseline, review) {
  const pair = sample.pair, payload = review?.evidence;
  const sent = review?.sent_summaries || [];
  const details = sent.length ? summaryDetails("查看本次发送摘要", sent.map((item, index) => [`第 ${index + 1} 次请求`, item])) : "";
  if (pair) {
    const metrics = key => ({
      peak_count: pair.peak_counts[key], target: {frip: pair.fragment_overlap.target[key].fraction},
      igg: {frip: pair.fragment_overlap.igg[key].fraction},
    });
    return `<p>模型结合两套候选峰、目标和 IgG 的落峰比例、外标计数及 IGV 信号统计复核。</p>
      ${pairedEvidenceTable(payload?.baseline || metrics("baseline"), payload?.comparison || metrics("with-igg"))}
      ${details || `<a class="workspace-evidence-link" href="${pairUrl(sample)}/review-summary" download>下载现有复核摘要</a>`}`;
  }
  if (!baseline && !payload) return "<p>该样本暂无可复用的计算结果。</p>";
  const qc = baseline?.result?.qc;
  const modelQc = payload?.qc;
  return `<p>模型结合 BAM 质控、覆盖信号及候选峰统计复核。</p>
    ${evidenceTable(["窄峰", "宽峰"], [
      ["候选峰数", count(modelQc?.narrow_peaks?.peaks ?? qc?.peaks?.narrow?.count), count(modelQc?.broad_peaks?.peaks ?? qc?.peaks?.broad?.count)],
      ["落峰比例", percent(modelQc?.narrow_peaks?.frip ?? qc?.frip?.narrow?.fraction), percent(modelQc?.broad_peaks?.frip ?? qc?.frip?.broad?.fraction)],
    ])}
    ${details}`;
}

function renderSampleFacts(facts) {
  return `<dl class="workspace-facts">${facts.filter(([, value]) => value).map(([label, value]) =>
    `<div><dt>${label}</dt><dd>${escape(value)}</dd></div>`).join("")}</dl>`;
}

function packageSampleFacts(result) {
  const metadata = result.sample_metadata || {};
  return [
    ["匹配 IgG", result.control_id || "样本表未登记"],
    ["靶点", metadata.biological_target || metadata.target || "待确认"],
    [metadata.organism ? "物种 / 参考" : "参考基因组", [metadata.organism, result.reference].filter(Boolean).join(" · ")],
    ["细胞类型", metadata.cell_type || metadata.cell_or_organoid_background], ["抗体", metadata.antibody],
    ...(metadata.condition || metadata.biological_replicate ?
      [["实验条件", metadata.condition || "待确认"], ["生物学重复", metadata.biological_replicate || "待确认"]] : [["分组与重复", "待确认"]]),
  ];
}

function renderWorkspaceContext(run) {
  const selected = state.workspacePackage;
  const sample = selected ? state.workspaceData?.result : currentSample();
  const node = $("#workspace-context"), status = $("#workspace-status");
  node.hidden = $("#workspace-review").hidden = !sample;
  status.hidden = !!sample;
  if (!sample) {
    status.textContent = selected ? state.workspaceData?.error || "正在读取样本结果…" :
      $("#sample-select").disabled ? "请先到「导入计算结果」连接超算并刷新同步。" : "请选择样本，查看计算结果和可用的复核操作。";
    return;
  }
  const selectedId = selected?.sampleId ?? sample.id;
  const review = run?.track_review;
  const baseline = state.runs.find(item => item.id === run?.baseline_id && item.sample_id === selectedId) || cpmBaseline();
  const spikein = completedFor(selectedId, "spikein", "completed_spikein")[0];
  const source = selected ? `<a href="#${resultPackageRoute(selected.packageId, selectedId)}">交付包详情</a>` :
    `<a href="#${sampleLibraryRoute(selectedId)}">样本结果</a>`;
  const knownMissingIgg = review?.evidence?.qc?.experiment_context?.matched_igg === "unavailable" || spikein?.matched_igg === false;
  const batch = sample.sample_metadata?.batch;
  const facts = selected ? [
    [batch ? "交付包 / 批次" : "交付包", [selected.packageId, batch].filter(Boolean).join(" · ")],
    ...packageSampleFacts(sample),
  ] : [
    ["来源", sample.pair ? "本地配对结果" : "本地样本"],
    ["匹配 IgG", sample.pair?.control_id || (knownMissingIgg ? "无匹配 IgG" : "待确认")],
  ];
  const markup = `<section class="workspace-identity" aria-label="样本信息">
    <div class="workspace-stage-heading"><h3>${escape(selectedId)}</h3>
      <div class="section-actions">${source}${selected ? sampleContextButton(selectedId, selected.packageId) : ""}</div></div>
    ${renderSampleFacts(facts)}</section>
    ${selected ? renderIggPairing(sample, selected.packageId) : ""}
    <section class="workspace-stage" aria-labelledby="workspace-evidence-heading">
      <h3 id="workspace-evidence-heading">复核依据</h3>
      ${selected ? renderPackageBasis(sample, workspacePackagePath()) : renderLocalBasis(sample, baseline, review)}
    </section>`;
  if (state.workspaceMarkup !== markup) {
    state.workspaceMarkup = markup;
    node.innerHTML = markup;
  }
}

function chartMarkup(sample) {
  const counts = sample?.fragment_distribution?.counts || [];
  const max = Math.max(0, ...counts);
  if (!max) return '<div class="empty-state"><p>暂无片段长度统计。</p></div>';
  const left = 68, right = 568, top = 18, bottom = 205;
  const line = counts.map((value, index) => `${index ? "L" : "M"}${(left + (index + .5) / counts.length * (right - left)).toFixed(1)},${(bottom - value / max * (bottom - top)).toFixed(1)}`).join(" ");
  return `<p class="chart-unit">片段数</p><svg viewBox="0 0 600 258" role="img" aria-label="历史片段长度分布，横轴为片段长度（bp），纵轴为每 10 bp 分箱的片段数">${[0, .5, 1].map((v) => { const y = bottom - v * (bottom - top); return `<line class="chart-grid" x1="${left}" x2="${right}" y1="${y}" y2="${y}"/><text class="chart-axis" x="${left - 8}" y="${y + 4}" text-anchor="end">${v ? (max * v / 10000).toFixed(1) + "万" : "0"}</text>`; }).join("")}<path class="chart-line" d="${line}"/>${[0, 200, 400, 600, 800, 1000].map((v) => `<text class="chart-axis" x="${left + v / 1000 * (right - left)}" y="227" text-anchor="${v === 1000 ? "end" : "middle"}">${v}</text>`).join("")}<text class="chart-axis" x="${right}" y="250" text-anchor="end">片段长度（bp）</text></svg>`;
}

function setSampleTab(tab, focus = false) {
  state.sampleTab = sampleTabs.includes(tab) ? tab : "results";
  document.querySelectorAll("[data-sample-tab]").forEach((node) => {
    const selected = node.dataset.sampleTab === state.sampleTab;
    node.setAttribute("aria-selected", String(selected));
    node.tabIndex = selected ? 0 : -1;
    if (selected && focus) node.focus();
  });
  sampleTabs.forEach((name) => { const panel = $("#sample-panel-" + name); if (panel) panel.hidden = name !== state.sampleTab; });
}

function completedFor(id, mode, status) {
  return state.runs.filter(r => r.sample_id === id && r.mode === mode && r.status === status && r.result?.validation === "passed");
}

function sampleResults(sample) {
  const baselines = completedFor(sample.id, "pipeline", "completed_pipeline");
  const spikein = completedFor(sample.id, "spikein", "completed_spikein");
  const chosen = baselines.find(r => r.id === state.libraryBaselines.get(sample.id)) || baselines[0];
  const file = (run, name) => `/api/runs/${encodeURIComponent(run.id)}/artifacts/${encodeURIComponent(name)}`;
  const exists = (run, name) => run.artifacts?.some(a => a.name === name);
  const download = (run, name, label) => exists(run, name) ? `<a href="${file(run, name)}" download>${escape(label)}</a>` : "";
  const picker = baselines.length > 1 ? `<div class="field library-baseline-picker"><label for="library-baseline">CPM 分析版本</label>
    <select id="library-baseline">${baselines.map(r => `<option value="${escape(r.id)}" ${r.id === chosen.id ? "selected" : ""}>${stamp(r.updated_at)} · ${escape(r.name)}</option>`).join("")}</select></div>` : "";
  let cpm = "";
  if (chosen) {
    const qc = chosen.result.qc, meta = chosen.result.coverage;
    const metrics = [["主比对率（清理后）", chosen.report_metrics?.primary_mapping_rate, percent],
      ["用于分析的配对片段", qc?.fragments, count], ["标记为重复的片段比例", qc?.duplicate_fraction, percent]].filter(([,v]) => v != null);
    const reviews = state.runs.filter(r => listedRun(r) && r.sample_id === sample.id && (r.id === chosen.id || r.baseline_id === chosen.id) &&
      (r.track_review?.status === "evidence_ready" || (r.track_review?.status === "completed_review" && r.track_review.answer?.decision)))
      .sort((a,b) => Date.parse(b.updated_at) - Date.parse(a.updated_at));
    const latest = reviews.find(r => r.track_review.status === "completed_review");
    const prepared = reviews[0]?.track_review?.status === "evidence_ready" ? reviews[0] : null;
    const iggKnownAbsent = (latest?.track_review?.evidence || prepared?.track_review?.evidence)?.qc?.experiment_context?.matched_igg === "unavailable";
    cpm = `<section class="library-section" aria-labelledby="library-cpm-heading">
      <div class="library-section-heading"><div><h3 id="library-cpm-heading">CPM · 全基因组分析</h3><p class="field-help">hg38 · ${escape(meta.bin_size)} bp · ${stamp(chosen.updated_at)}</p></div>
        <button class="table-action" data-run="${escape(chosen.id)}">查看完整分析</button></div>
      ${metrics.length ? `<dl class="library-metrics">${metrics.map(([label,value,format]) => `<div><dt>${label}</dt><dd>${format(value)}</dd></div>`).join("")}</dl>` : ""}
      <div class="library-files">${download(chosen, "coverage.cpm.bw", "全基因组 BigWig（IGV）")}${download(chosen, "report.md", "分析说明")}${download(chosen, "fragment-qc.json", "质控数据")}</div>
      <div class="library-detail-grid">
        <section aria-labelledby="library-peaks-heading"><h3 id="library-peaks-heading">候选峰</h3>
          <div class="table-wrap"><table class="library-peaks"><thead><tr><th scope="col">类型</th><th scope="col" class="numeric">数量</th><th scope="col" class="numeric">FRiP</th><th scope="col">文件</th></tr></thead>
          <tbody>${[["narrow","窄峰"],["broad","宽峰"]].map(([key,label]) => `<tr><th scope="row">${label}</th><td class="numeric">${count(qc?.peaks?.[key]?.count)}</td><td class="numeric">${percent(qc?.frip?.[key]?.fraction)}</td><td>${download(chosen, `${key}.peaks.bed`, `下载${label} BED`)}</td></tr>`).join("")}</tbody></table></div>
          <p class="source-note">${iggKnownAbsent ? "当前样本已确认无匹配 IgG。" : "本流程未使用匹配的 IgG。"}FRiP 是与对应候选峰重叠的片段比例，不可用来直接比较窄峰与宽峰优劣。</p>
        </section>
        ${exists(chosen,"tss.profile.png") ? `<section aria-labelledby="library-tss-heading"><h3 id="library-tss-heading">转录起始位点（TSS）周围信号</h3><img class="library-plot" src="${file(chosen,"tss.profile.png")}" alt="CPM 平均信号曲线，横轴为转录起始位置前后 3 kb" loading="lazy"><p class="source-note">用来观察平均信号，不作为所有靶点的通用合格线。</p></section>` : ""}
      </div>
      ${prepared ? `<div class="library-review"><div><h3>本地质控证据</h3><p>已整理，待确认外部使用范围。</p></div>
        <button class="table-action" data-run="${escape(prepared.id)}">查看证据</button></div>` : ""}
      ${latest ? `<a href="#history/${escape(latest.id)}">查看该版本的模型依据</a>` : ""}
    </section>`;
  }
  const spike = spikein.length ? `<section class="library-section library-spikein" aria-labelledby="library-spikein-heading"><h3 id="library-spikein-heading">Spike-in · 独立轨道</h3>
    <ul>${spikein.map(r => `<li><span>${stamp(r.updated_at)} · ${escape(r.result.bin_size)} bp · ${count(r.spikein_fragments)} 个 spike-in 片段</span><div class="library-files">
      ${download(r, "coverage.spikein.bw", "Spike-in BigWig")}<button class="table-action" data-run="${escape(r.id)}">查看来源</button></div></li>`).join("")}</ul>
    <p class="source-note">使用配套历史输入生成。若要和 CPM 比标准化，先确认两边的 BAM 来源和窗口一致。</p></section>` : "";
  const pending = state.runs.find(r => r.sample_id === sample.id && r.mode === "pipeline" && activeRun(r));
  const empty = !chosen && !spikein.length ? (pending ? `<div class="empty-state"><h3>分析进行中</h3><button class="table-action" data-run="${escape(pending.id)}">查看进度</button></div>` :
    `<div class="empty-state"><h3>这个样本还没有可复用的分析结果</h3><p>可以先看历史报告，或在工作台启动分析。</p><button class="button secondary" data-go="${workspaceRoute(sample.id)}">前往工作台</button></div>`) : "";
  return picker + cpm + spike + empty;
}

const pairUrl = (sample) => `/api/samples/${encodeURIComponent(sample.id)}`;

function pairResults(sample) {
  const pair = sample.pair;
  const file = (name, label) => `<a href="${pairUrl(sample)}/artifacts/${name}" download>${label}</a>`;
  const peaks = [["baseline", "无 IgG 基线"], ["with-igg", "使用 IgG"]].map(([key, label]) =>
    `<tr><th scope="row">${label}</th><td class="numeric">${count(pair.peak_counts[key])}</td><td class="numeric">${percent(pair.fragment_overlap.target[key].fraction)}</td><td class="numeric">${percent(pair.fragment_overlap.igg[key].fraction)}</td><td>${file(`${key}.peaks.bed`, "下载 BED")}</td></tr>`).join("");
  const tracks = [["target", "目标样本"], ["igg", "IgG 对照"]].map(([role, label]) =>
    `<li><strong>${label}</strong><div class="library-files">${file(`${role}-cpm.bw`, "CPM BigWig（IGV）")}${file(`${role}-tss-profile.png`, "TSS 曲线")}${file(`${role}-tss-heatmap.png`, "TSS 热图")}${file(`${role}-spikein.bw`, "院方历史 Spike-in BigWig")}</div></li>`).join("");
  return `<section class="library-section" aria-labelledby="pair-peaks-heading">
    <h3 id="pair-peaks-heading">候选峰对比</h3>
    <p class="field-help">基于院方过滤 BAM 的本地全基因组计算 · ${escape(pair.peak_settings.execution)} · q = ${escape(pair.peak_settings.qvalue)}</p>
    <div class="table-wrap"><table class="library-peaks"><thead><tr><th scope="col">方案</th><th scope="col" class="numeric">候选峰数</th><th scope="col" class="numeric">目标 FRiP</th><th scope="col" class="numeric">IgG FRiP</th><th scope="col">文件</th></tr></thead><tbody>${peaks}</tbody></table></div>
    <p class="source-note">FRiP 是落在该套候选峰上的片段比例。两套峰的范围不同，峰数和 FRiP 要结合 IGV 峰形判断。这轮试算尚未过滤 blacklist。</p>
  </section><section class="library-section library-spikein" aria-labelledby="pair-tracks-heading">
    <h3 id="pair-tracks-heading">轨道与 TSS 质控</h3><p class="field-help">本地 CPM · hg38 · ${count(pair.bin_size)} bp</p><ul>${tracks}</ul>
  </section>`;
}

function pairEvidence(sample) {
  const { spikein, manual_windows: windows, unconfirmed, igv_screen: screen } = sample.pair;
  const removed = screen?.removed;
  return `<section class="library-section" aria-labelledby="pair-spikein-heading">
    <div class="library-section-heading"><h3 id="pair-spikein-heading">Spike-in 加样记录</h3><a href="${pairUrl(sample)}/pair-evidence" download>下载本地证据 JSON</a></div>
    <p>两份样本均在片段化后加入，标称用量为每 ${count(spikein.cells_per_dose)} 个细胞 ${count(spikein.dose_pg)} pg。</p>
    <p class="field-help">实验端补充于 ${escape(spikein.report_date)}。${spikein.actual_cell_counts == null ? "每份样本的实际投入细胞数待确认。" : ""}</p>
    <dl class="library-metrics"><div><dt>目标历史过滤后 Spike-in 片段</dt><dd>${count(spikein.historical_fragments.target)}</dd></div>
      <div><dt>IgG 历史过滤后 Spike-in 片段</dt><dd>${count(spikein.historical_fragments.igg)}</dd></div></dl>
    ${spikein.quantitative_review_pending ? '<p class="source-note">两份历史计数相差约 100 倍，待核对计数口径和实际投入量后再判断能否用于定量标准化。</p>' : ""}
  </section>${windows.length ? `<section class="library-section" aria-labelledby="pair-igv-heading"><h3 id="pair-igv-heading">IGV 复核窗口</h3>
    <p class="field-help">hg38 坐标。表里是与窗口重叠的候选峰数量，供人工检查峰形和背景。</p>
    <div class="table-wrap"><table><thead><tr><th scope="col">区域</th><th scope="col">IGV 坐标</th><th scope="col" class="numeric">无 IgG</th><th scope="col" class="numeric">使用 IgG</th></tr></thead><tbody>${windows.map(window =>
      `<tr><td>${escape(window.label)}</td><td>${escape(window.hg38_igv_locus)}</td><td class="numeric">${count(window.peak_overlap_counts.baseline)}</td><td class="numeric">${count(window.peak_overlap_counts["with-igg"])}</td></tr>`).join("")}</tbody></table></div>
  </section>` : ""}${removed ? `<section class="library-section" aria-labelledby="pair-igv-screen-heading"><h3 id="pair-igv-screen-heading">被筛掉的峰 · IGV 探索复核</h3>
    <p>${screen.igv_examples_reviewed ? `另有 ${count(screen.igv_examples_reviewed)} 个已查看的 IGV 窗口。` : "从两条现有 CPM 轨道自动统计。"}全基因组有 ${count(removed.total)} 个原峰与带 IgG 峰完全不重叠。</p>
    <p class="field-help">峰内平均 CPM：目标达到 IgG 两倍的有 ${count(removed.target_higher)} 个，IgG 达到目标两倍的有 ${count(removed.igg_higher)} 个，两者差距不到两倍的有 ${count(removed.similar)} 个。</p>
  </section>` : ""}<section class="library-section" aria-labelledby="pair-pending-heading"><h3 id="pair-pending-heading">待确认</h3>
    <ul>${unconfirmed.map(label => `<li>${escape(screen && label === "人工 IGV 复核结论" ? "生信同学对 IGV 示例及靶点的确认" : label)}</li>`).join("")}</ul>
    <a href="${pairUrl(sample)}/review-summary" download>下载拟发给模型的摘要</a>
  </section>`;
}

function renderLocalSample(sample) {
  const m = sample.metrics || {};
  const metrics = [
    ["原始测序读段", count(m.total_reads), "fastp · 清理前"],
    ["保留测序读段", count(m.retained_reads), "fastp · 清理后"],
    ["清理前 Q30 占比", percent(m.q30_rate), "fastp · 清理前"],
    ["去重后人源片段", count(m.human_fragments), "summary.tsv"],
    ["spike-in 片段", count(m.spikein_fragments), "summary.tsv"],
    ["过滤片段去重比例", percent(m.duplicate_fraction_filtered), "summary.tsv"],
  ];
  return `<div class="report-tabs" role="tablist" aria-label="样本详情">
      <button class="report-tab" id="sample-tab-results" role="tab" aria-controls="sample-panel-results" data-sample-tab="results">分析结果</button>
      <button class="report-tab" id="sample-tab-report" role="tab" aria-controls="sample-panel-report" data-sample-tab="report">${sample.pair ? "本地证据" : "历史报告"}</button>
      <button class="report-tab" id="sample-tab-files" role="tab" aria-controls="sample-panel-files" data-sample-tab="files">输入文件</button>
    </div>
    <section id="sample-panel-results" role="tabpanel" aria-labelledby="sample-tab-results" tabindex="0" hidden>${sample.pair ? pairResults(sample) : sampleResults(sample)}</section>
    <section id="sample-panel-report" role="tabpanel" aria-labelledby="sample-tab-report" tabindex="0" hidden>
      ${sample.pair ? pairEvidence(sample) : `<p class="source-note">来自本地历史报告，不是本次重新分析的结果；不据此判定实验是否合格。</p>
      <div class="report-layout"><div class="table-wrap"><table class="metrics-table"><caption>历史质控指标</caption><thead><tr><th scope="col">指标</th><th scope="col" class="numeric">数值</th><th scope="col">来源</th></tr></thead><tbody>${metrics.map(([label, value, source]) => `<tr><td>${label}</td><td class="numeric">${value}</td><td class="metric-source">${source}</td></tr>`).join("")}</tbody></table></div>
      <section class="chart-section" aria-labelledby="fragment-heading"><h2 id="fragment-heading">历史片段长度分布</h2><div id="fragment-chart" class="fragment-chart">${chartMarkup(sample)}</div><p class="source-note">来源：hg38.dedup.fragment_length_counts.txt<br>10 bp 分箱，仅显示 0–999 bp。</p></section></div>`}
    </section>
    <section id="sample-panel-files" role="tabpanel" aria-labelledby="sample-tab-files" tabindex="0" hidden>
      <div class="files-heading"><h2>输入文件</h2><p>${sample.files.length} 个源文件 · ${bytes(sample.total_bytes)}</p></div>
      ${sample.pair ? "" : `<p class="verification-note">${sample.verification_status === "passed" ? `基本校验：${sample.verification_checks} 项通过（已保存记录）。` : "基本校验：待检查。"}<span class="muted">仅表示传输与格式检查。</span></p>`}
      <div class="table-wrap"><table class="files-table"><thead><tr><th scope="col">文件</th><th scope="col">类型</th><th scope="col" class="numeric">大小</th><th scope="col">大小核对</th></tr></thead><tbody>${sample.files.map((file) => `<tr><td class="file-name">${escape(file.name)}</td><td>${escape({ raw: "原始数据", processed: "已处理数据", qc: "质控报告" }[file.group] || file.group)}</td><td class="numeric">${bytes(file.bytes)}</td><td class="file-status ${file.present && file.size_matches ? "" : "error"}">${!file.present ? "文件缺失" : file.size_matches ? "匹配" : "大小不匹配"}</td></tr>`).join("")}</tbody></table></div>
      <p class="table-note">对照来源清单核对大小；原始数据不提供网页下载。</p>
    </section>`;
}

function renderLibraryReview(runs, verification) {
  const review = runs.find(run => activeRun(run) && run.mode === "review") ||
    runs.find(run => run.status === "awaiting_rerun" || finalReviewDecision(run.track_review));
  if (!review) return "";
  const decision = finalReviewDecision(review.track_review);
  const before = review.track_review?.evidence?.settings?.qvalue;
  const label = !decision ? "正在复核" : decision.action === "tune_igg_qvalue" && before != null ?
    `带 IgG 找峰 q ${before} → ${decision.qvalue}` : decisionLabel(decision);
  const awaitingDecision = review.status === "awaiting_rerun" ||
    (review.status === "completed_review" && decision && decision.action !== "tune_igg_qvalue");
  const human = review.human_review ? (review.human_review.accepted ? "已接受建议" : "未接受建议") :
    review.calculation_handoff || review.paired_rerun_accepted === true ? "已确认重跑" :
      review.paired_rerun_accepted === false ? "已保留原结果" :
        awaitingDecision ? "待人工决定" : "";
  const updated = verification?.updated_at && verification.revision !== review.experiment_verification?.revision;
  const action = updated ? "查看上次复核" : review.status === "awaiting_rerun" ? "查看并确认建议" :
    activeRun(review) ? "查看进度" : "查看模型依据";
  const reviewStatus = review.remote_rerun?.after ? runLabel(review) :
    review.track_review?.reassessment?.decision ? "模型复评" :
      decision && (activeRun(review) || review.status === "awaiting_external_results") ? runLabel(review) : "";
  const status = [human, reviewStatus].filter(Boolean).join(" · ");
  return `<section class="workspace-advice library-advice" aria-labelledby="library-advice-heading">
    <div class="library-section-heading">
      <div><h3 id="library-advice-heading">模型建议</h3><p class="workspace-verdict">${escape(label)}</p></div>
      <a class="button secondary" href="#history/${escape(review.id)}">${action}</a>
    </div>
    ${status ? `<p>${status}</p>` : ""}
    ${updated ? '<p class="field-help">已有更新的实验核对。可用最新信息重新复核。</p>' : ""}
    ${review.remote_rerun && (activeRun(review) || needsRemoteReassessment(review)) ? renderRemoteProgress(review) : ""}
  </section>`;
}

function renderLibraryPackage(entry, data) {
  if (!data?.result) {
    return `<p class="library-package-status" role="status">${escape(data?.error || "正在读取交付包…")}</p>
      ${data?.error ? '<button class="button secondary" type="button" data-retry>重新读取</button>' : ""}`;
  }
  const result = data.result;
  const route = resultPackageRoute(entry.packageId, entry.sampleId);
  const prefix = resultPackagePath(entry.packageId, entry.sampleId);
  const metrics = pairedEvidenceTable(result.metrics?.baseline, result.metrics?.comparison);
  return `<section class="library-section library-package-overview" aria-labelledby="library-package-heading">
    <div class="library-section-heading">
      <h3 id="library-package-heading">原始交付</h3>
      <a class="button secondary" href="#${route}">查看原始交付</a>
    </div>
    ${metrics || "<p>暂无通过核对的峰统计。</p>"}
    ${result.storage === "remote" ? "<p>轨道和原始报告通过 SSH 读取。</p>" : ""}
    <div class="library-files">
      ${result.view ? `<a href="/igv-view.html?package=${encodeURIComponent(entry.packageId)}&amp;sample=${encodeURIComponent(entry.sampleId)}" target="_blank" rel="noopener">打开 IGV</a>` : ""}
      ${result.view ? `<a href="#tracks/${encodeURIComponent(entry.packageId)}/${encodeURIComponent(entry.sampleId)}">加入多样本比较</a>` : ""}
      <a href="${prefix}/report" download>下载样本报告</a>
      ${result.issues?.length ? `<a href="#${route}">查看待核对项（${count(result.issues.length)}）</a>` : ""}
    </div>
  </section>${renderProcessing(result, entry.packageId)}${renderIggPairing(result, entry.packageId)}`;
}

async function loadLibraryPackage(path) {
  const data = state.libraryData = {path};
  try {
    data.result = await api(path);
  } catch (error) {
    data.error = error.message;
  }
  if (state.libraryData === data && !$("#view-samples").hidden) renderSamples();
}

function workflowSamples() {
  const rows = new Map(state.catalog.samples.map(row=>[row.sampleId,{...row}]));
  for (const input of state.firstPass.inputs) {
    const row = rows.get(input.sample_id);
    rows.set(input.sample_id, {...row, profile:{batch:input.batch,...row?.profile}, sampleId: input.sample_id,
      controlId: input.control_id, reference: input.reference, input});
  }
  const latest = new Map();
  for (const run of state.runs) {
    if (run.remote_fastq && run.result_package && !latest.has(run.sample_id)) latest.set(run.sample_id, run.result_package);
  }
  for (const row of state.packageTargets.filter(item => item.fromSupercomputer)) {
    const entry = rows.get(row.sampleId);
    const preferred = entry?.originals?.[0]?.packageId || latest.get(row.sampleId);
    if (!entry?.packageId || preferred === row.packageId) rows.set(row.sampleId, {...entry, ...row});
  }
  return [...rows.values()].sort((a,b)=>Number(!!b.packageId)-Number(!!a.packageId) || a.sampleId.localeCompare(b.sampleId));
}

function firstPassRun(sampleId) {
  return state.runs.find(run => run.remote_fastq && run.sample_id === sampleId && listedRun(run));
}

function renderPendingSample(entry) {
  const {sampleId, input} = entry;
  const run = firstPassRun(sampleId);
  const busy = state.runs.some(item => item.status === "remote_pending");
  const peak = input?.peak_setting;
  const issue = (input?.issue && !peak ? input.issue : "") || (!input && (entry.history_registered ?
    "已登记历史 BAM。有配对 IgG 可一起计算，暂时没有也可以先算这个样本。" : "选择对照情况，核对超算上的输入文件。"));
  return `<section class="library-section" aria-labelledby="library-first-pass-heading">
    <div class="library-section-heading">
      <h3 id="library-first-pass-heading">初步生信处理</h3>
      <div class="run-actions">
      ${peak && !activeRun(run) ? `<button class="button secondary" type="button"
        data-sample-context="/api/sample-context/${encodeURIComponent(sampleId)}" data-focus-peak aria-haspopup="dialog"
        aria-controls="sample-context">保存常用峰型</button>` : ""}
      ${(!input || input.can_configure || input.can_start || peak) && !activeRun(run) ?
        `<button class="button primary" type="button" data-register-first-pass="${escape(sampleId)}" ${busy ? "disabled" : ""}
          aria-haspopup="dialog" aria-controls="igg-pairing">${input?.can_start ? "开始生信处理" : "核对并提交首算"}</button>` : ""}
      </div>
    </div>
    ${issue ? `<p class="library-package-status">${escape(issue)}</p>` : ""}
    ${peak?.mode ? `<p>已保存的峰型为<strong>${escape(peakModeLabel(peak.mode))}</strong>，提交时可调整。</p>` : ""}
    ${run ? `<div class="library-package-status">${renderRemoteProgress(run)}</div>
      <a href="#history/${escape(run.id)}">查看作业</a>` : ""}
    ${!run && busy ? "<p>有一项超算任务正在进行。</p>" : ""}
  </section>`;
}

function renderSamples() {
  const content = $("#samples-content");
  const entries = workflowSamples();
  if (!state.librarySelection) {
    state.librarySelection = entries.find(row => row.packageId) || entries[0] || null;
  }
  const selection = state.librarySelection;
  if (!selection) {
    content.innerHTML = `<div class="empty-state"><h2>暂无超算样本</h2><p>${escape(
      state.firstPass.configError || "同步交付后，样本会显示在这里。")}</p><a href="#result-packages">连接并同步</a></div>`;
    state.libraryMarkup = "";
    return;
  }
  const entry = entries.find(row=>row.sampleId===selection.sampleId) ||
    {...selection, sample: state.samples.find(row=>row.id===selection.sampleId)};
  const {sampleId, packageId, sample} = entry;
  const path = packageId ? resultPackagePath(packageId, sampleId) : null;
  if (path && state.libraryData?.path !== path) loadLibraryPackage(path);
  const data = path ? state.libraryData : null;
  const result = data?.result;
  const runs = state.runs.filter(run => run.sample_id === sampleId &&
    (run.result_package ?? null) === (packageId ?? null) && listedRun(run))
    .sort((a, b) => b.updated_at.localeCompare(a.updated_at));
  const rerun = runRerunRoute(runs.find(run => runRerunRoute(run))) ||
    (result?.rerun ? packageRerunRoute(packageId, sampleId) : result?.remote_rerun_id ?
      `rerun-results/${encodeURIComponent(result.remote_rerun_id)}` : "");
  const profile=entry.profile || {};
  const verification = entry.verification || result?.experiment_verification;
  const label=(k)=>verification?.values?.[k] || profile[k];
  const facts = profile.alias || profile.supplemental ? [["实验编号",profile.alias],["测序批次",profile.batch],["靶点",label("target")],["细胞来源",label("cell_type")],["实验条件",label("condition")],["实验日期",profile.date],
    ["拟配对 IgG",profile.suggested_control]].filter(([,value]) => value) :
    result ? packageSampleFacts(result) : [["匹配 IgG",entry.controlId],["参考基因组",entry.reference]];
  const pairs=state.catalog.pairs.filter(([v])=>v.ids.includes(sampleId));
  const related=pairs.length ? `<section class="library-section"><h3>参与的双样本比较</h3>${pairs.map(([v])=>`<p><a href="${comparisonLink(v)}">${escape(comparisonTitle(v.ids))}</a></p>`).join("")}</section>` : "";
  const sheet=profile.row ? `<details class="library-versions"><summary>${escape(state.catalog.source)} · 第 ${escape(profile.row)} 行</summary>
    ${renderSampleFacts([["细胞来源",profile.cell_type],["实验条件",profile.condition],["方案",profile.protocol],["抗体",profile.antibody],["起始细胞量",profile.cells],["Spike-in",profile.spike],["纯化后浓度",profile.concentration && profile.concentration+" ng/μL"]])}</details>` : "";
  const suggestions=state.catalog.suggestions.filter(s=>s.sample_ids.includes(sampleId));
  const guidance=suggestions.map(s=>`<p class="library-note"><strong>生信建议</strong> ${escape(s.note)}</p>`).join("");
  const originalLink=v=>`<p><a href="#${resultPackageRoute(v.packageId,v.sampleId)}">${escape(v.sampleId)} · ${escape(v.packageId.slice(-12))}</a>
      ${v.settings ? escape([peakModeLabel(v.settings.peak_mode), v.settings.normalization,
        v.settings.duplicate_mode === "mark" ? "标记重复" : "移除重复", v.controlId ? "IgG " + v.controlId : "无 IgG"].join(" · ")) : ""}</p>`;
  const originals=(entry.originals||[]).slice().sort((a,b)=>Number(b.packageId===packageId)-Number(a.packageId===packageId));
  const versions=entry.reruns || [];
  const comparison=v=>`<div class="library-section-heading"><p>q ${escape(v.before.qvalue)} → ${escape(v.after.qvalue)} · Slurm ${escape(v.job)}${v.packageId===packageId ? "" : ` · <a href="#${resultPackageRoute(v.packageId,sampleId)}">对应原始版本</a>`}</p>
    ${state.runs.some(r=>r.id===v.id && runRerunRoute(r)) ? `<a class="text-button" href="#rerun-results/${escape(v.id)}">查看轨道与复评</a>` : ""}</div>${renderRerunMetrics(v.before,v.after)}
    ${v.hasDownstream ? rerunDownstream(v.id) : ""}`;
  const reruns=versions.length ? `<section class="library-section"><h3>重跑前后对比</h3>${comparison(versions[0])}${historical(versions,comparison)}</section>` :
    rerun ? `<section class="library-section"><a href="#${rerun}">查看重跑前后对比</a></section>` : "";
  const entryName = row => row.sample?.label || row.sampleId;
  const list = `<nav class="library-index" aria-label="样本列表"><ul>${entries.map(row => {
    const current = firstPassRun(row.sampleId);
    const status = row.role === "igg" ? "IgG 对照" : row.packageId ? "原始交付" : activeRun(current) ? "首算进行中" :
      row.input?.can_start ? "可开始处理" : row.input?.issue ? "待核对计算设置" : "待登记首算";
    const compared = !row.packageId && state.catalog.pairs.some(([v]) => v.ids.includes(row.sampleId));
    return `<li><a href="#${sampleLibraryRoute(row.sampleId)}" data-library-entry ${row.sampleId === sampleId ? 'aria-current="page"' : ""}>
      <strong>${escape(entryName(row))}</strong><small>${status}${compared ? " · 已有比较" : ""}${row.verification?.confirmed.includes("biological_replicates") ? " · 分组已核对":""}</small></a></li>`;
  }).join("")}</ul></nav>`;
  const picker = entries.length ? `<div class="library-picker"><label for="library-sample-picker">选择样本</label>
    <select id="library-sample-picker">${entries.some(row => row.sampleId === sampleId) ? "" : '<option value="" selected disabled>请选择样本</option>'}
      ${entries.map(row => `<option value="${sampleLibraryRoute(row.sampleId)}"
        ${row.sampleId === sampleId ? "selected" : ""}>${escape(entryName(row))}</option>`).join("")}
    </select></div>` : "";
  const source = packageId ? (entry.fromSupercomputer || result?.source === "supercomputer" ? "" : "本地历史交付") :
    entry.input ? "交付待补" : "";
  const verified=verification?.confirmed?.includes("biological_replicates");
  const verificationText = verified ? "分组与独立来源已核对" : "分组与独立来源待核对";
  const values=verification?.values;
  const verificationCard = verification || packageId || entry.input || sample ? `<section class="sample-verification" aria-label="实验核对">
    <div><h3>${verificationText}</h3><p>分组 ${escape(values?.group || profile.group || "待填")} · 独立来源 ${escape(values?.biological_replicate || profile.biological_replicate || "待填")}</p></div>${sampleContextButton(sampleId, packageId)}</section>` : "";
  const controls = new Map();
  for(const v of entry.controls||[]) controls.set(v.sampleId,[...(controls.get(v.sampleId)||[]),v]);
  const detail = packageId ? renderLibraryPackage(entry, data)+historical(originals,originalLink) : entry.role==="igg" ?
    `<section class="library-section"><h3>配对目标的交付</h3>${controls.size ? [...controls.values()].map(v=>originalLink(v[0])+historical(v,originalLink)).join(""):"待同步"}</section>` :
    sample ? renderLocalSample(sample) : renderPendingSample(entry);
  const unmapped=state.catalog.unmapped.map(x=>escape(x.alias)).join("、");
  const checked=entries.filter(r=>r.verification?.confirmed.includes("biological_replicates")).length;
  const delivered = entries.filter(r => r.packageId).length;
  const html = `<p class="library-tally">${entries.length} 份已登记样本 · ${delivered} 份已同步原始交付${unmapped ? ` · 另有 ${unmapped} 待定位测序文件` : ""}
    ${checked ? ` · <a href="/api/library/confirmations" download>导出已核对分组（${checked}）</a>` : ""}</p>
    ${delivered ? "" : '<p>已有计算结果可从超算导入。<a href="#result-packages">连接并同步</a></p>'}
    <div class="library-layout">${list}${picker}<div class="library-sample">
    <header class="sample-heading library-sample-heading">
      <div class="library-section-heading">
        <div><h2>${escape(entryName(entry))}</h2>${source ? `<p>${source}</p>` : ""}</div>
        <div class="section-actions">
          ${profile.batch || entry.role || entry.input ? `<button type="button" class="button secondary" data-import-samples="${escape(sampleId)}">更新样本</button>` : ""}
          ${packageId || sample ? `<a class="button ${rerun ? "secondary" : "primary"}" href="#${workspaceRoute(sampleId, packageId)}">${result?.summary || sample ? "在工作台复核" : "在工作台查看"}</a>` : ""}
        </div>
      </div>
      ${facts.length ? renderSampleFacts(facts) : ""}${sheet}
    </header>
    ${guidance}${verificationCard}
    ${detail}${reruns}${related}
    ${renderLibraryReview(runs, verification)}
  </div></div>`;
  if (html === state.libraryMarkup) return;
  const focus = document.activeElement;
  const keepEntryFocus = content.contains(focus) && focus.matches("[data-library-entry]");
  const keepPickerFocus = focus.id === "library-sample-picker";
  content.innerHTML = state.libraryMarkup = html;
  setSampleTab(state.sampleTab);
  if (keepEntryFocus) content.querySelector('[data-library-entry][aria-current="page"]')?.focus({preventScroll: true});
  if (keepPickerFocus) $("#library-sample-picker")?.focus({preventScroll: true});
}

const sampleContextDialog = $("#sample-context");
const sampleContextForm = $("#sample-context-form");
const sampleContextFields = $("#sample-context-fields");
const sampleContextSave = $("#sample-context-save");
const sampleContextReview = $("#sample-context-review");
const sampleContextClose = $("#sample-context-close");
const sampleContextUpload = $("#sample-context-image-input");
const sampleContextImages = $("#sample-context-images");
let sampleContextDraft = {};
let sampleContextRequest = 0;

function showSampleContextStatus(message, failed = false) {
  const status = $("#sample-context-status");
  status.className = failed ? "inline-error" : "field-help";
  status.textContent = message;
}

function fillSampleContext(data) {
  const peak = data.first_pass_input?.peak_setting;
  $("#first-pass-peak-field").hidden = !peak;
  $("#first-pass-peak-mode").value = peak?.mode || "";
  const suggestion=suggestionFor([data.sample_id]);
  $("#context-suggestion").hidden=!suggestion;
  $("#context-suggestion").textContent=suggestion?.note||"";
  sampleContextDraft = {...data, images: (data.images || []).slice()};
  $("#sample-context-sample").textContent = [
    data.sample_id, data.batch, data.control_id && `IgG ${data.control_id}`,
  ].filter(Boolean).join(" · ");
  for (const field of sampleContextFields.querySelectorAll(".sample-context-fields [name]")) {
    field.value = data.values?.[field.name] || "";
    const original = data.source?.[field.name];
    const fromTable = sampleContextFields.querySelector(`[data-context-source="${field.name}"]`);
    if (fromTable) {
      fromTable.hidden = !original;
      fromTable.textContent = original ? `原表 · ${original}` : "";
    }
  }
  for (const checkbox of sampleContextFields.querySelectorAll('[name="confirmed"]')) {
    checkbox.checked = (data.confirmed || []).includes(checkbox.value);
  }
  sampleContextUpload.value = "";
  sampleContextReview.hidden = !data.review_path;
  sampleContextSave.classList.toggle("primary", !data.review_path);
  sampleContextSave.classList.toggle("secondary", Boolean(data.review_path));
  renderSampleContextImages();
}

function sampleContextReviewMode() {
  const hasText = Array.from(sampleContextFields.querySelectorAll(".sample-context-fields [name]"))
    .some(field => field.value.trim());
  const local = sampleContextDraft.local_review_supported && (hasText || sampleContextDraft.images?.length > 0);
  $("#sample-context-local-review").hidden = !local;
  sampleContextReview.textContent = local ? "保存并图文复核" : "保存并复核";
}

function renderSampleContextImages() {
  const base = sampleContextForm.dataset.path;
  sampleContextImages.innerHTML = sampleContextDraft.images.map((image, index) => {
    const name = escape(image.name);
    const url = image.id ? `${base}/image/${image.id}` : image.preview;
    const thumbnail = `<img src="${escape(url)}" alt="">`;
    return `<figure>${image.id ? `<a href="${escape(url)}" target="_blank" rel="noopener" aria-label="查看 ${name}">${thumbnail}</a>` : thumbnail}
      <figcaption><span>${name}</span><button class="text-button" type="button" data-remove-context-image="${index}" aria-label="移除 ${name}">移除</button></figcaption>
    </figure>`;
  }).join("");
  sampleContextReviewMode();
}

function lockSampleContext(busy) {
  sampleContextFields.disabled = sampleContextSave.disabled = sampleContextReview.disabled = busy;
  sampleContextClose.disabled = busy;
}

function readSampleImage(file) {
  return new Promise((resolve, reject) => {
    const reader = new FileReader();
    reader.onerror = () => reject(new Error("图像读取失败"));
    reader.onload = () => resolve({name: file.name, bytes: file.size, preview: reader.result,
      base64: reader.result.slice(reader.result.indexOf(",") + 1)});
    reader.readAsDataURL(file);
  });
}

sampleContextUpload.addEventListener("change", async () => {
  const files = Array.from(sampleContextUpload.files);
  sampleContextUpload.value = "";
  if (!files.length) return;
  if (files.some(file => !file.size || file.size > 4 * 1024 ** 2 ||
      (file.type && !["image/png", "image/jpeg", "image/webp"].includes(file.type)))) {
    showSampleContextStatus("请选择 4 MB 以内的 PNG、JPEG 或 WebP。", true);
    return;
  }
  const images = sampleContextDraft.images;
  if (images.length + files.length > 4 ||
      images.reduce((sum, image) => sum + image.bytes, 0) + files.reduce((sum, file) => sum + file.size, 0) > 8 * 1024 ** 2) {
    showSampleContextStatus("最多保留 4 张图像，总大小最多 8 MB。", true);
    return;
  }
  lockSampleContext(true);
  showSampleContextStatus("正在读取图像…");
  try {
    images.push(...await Promise.all(files.map(readSampleImage)));
    renderSampleContextImages();
    showSampleContextStatus("图像待保存。");
  } catch (error) {
    showSampleContextStatus(error.message, true);
  } finally {
    lockSampleContext(false);
  }
});

sampleContextImages.addEventListener("click", event => {
  const target = event.target.closest("[data-remove-context-image]");
  if (!target) return;
  sampleContextDraft.images.splice(Number(target.dataset.removeContextImage), 1);
  renderSampleContextImages();
  showSampleContextStatus("保存后更新实验图像。");
});

const fieldConfirmations = {target: "target_antibody", antibody: "target_antibody",
  group: "biological_replicates", cell_type: "biological_replicates",
  condition: "biological_replicates", biological_replicate: "biological_replicates"};
sampleContextFields.addEventListener("input", event => {
  if (event.target.name === "confirmed" && event.target.value === "biological_replicates" && event.target.checked) {
    for (const name of ["group", "biological_replicate"]) {
      const input = sampleContextForm.elements[name];
      if (!input.value.trim() && sampleContextDraft.source?.[name]) input.value = sampleContextDraft.source[name];
    }
  }
  sampleContextReviewMode();
  const key = fieldConfirmations[event.target.name];
  if (key) sampleContextFields.querySelector(`input[name="confirmed"][value="${key}"]`).checked = false;
  if (["target", "antibody"].includes(event.target.name) && sampleContextDraft.first_pass_input?.peak_setting) {
    $("#first-pass-peak-mode").value = "";
    showSampleContextStatus("靶点或抗体已调整，请重新选择本次找峰模式。");
  }
});

function updateContextCard(data) {
  if (data.first_pass_input) {
    state.firstPass.inputs = state.firstPass.inputs.map(input => input.sample_id === data.sample_id ? data.first_pass_input : input);
  }
  const path = data.review_path?.replace(/\/review$/, "");
  const row=state.catalog.samples.find(r=>r.sampleId===data.sample_id);
  if(row) row.verification=data;
  const verification = {revision: data.revision, confirmed: data.confirmed, updated_at: data.updated_at,
    has_supplement: Object.keys(data.values).length > 0 || data.images.length > 0};
  for (const cached of [state.libraryData, state.workspaceData]) {
    if (path && cached?.path === path && cached.result) cached.result.experiment_verification = verification;
  }
  if (!$("#view-samples").hidden) renderSamples();
  if (!$("#gaps-panel").hidden) renderGaps();
  renderStartButton();
}

async function openSampleContext(path, focusPeak = false) {
  const request = ++sampleContextRequest;
  sampleContextForm.dataset.path = path;
  fillSampleContext({});
  sampleContextFields.disabled = sampleContextSave.disabled = sampleContextReview.disabled = true;
  $(".sample-context-body").scrollTop = 0;
  showSampleContextStatus("正在读取实验信息…");
  sampleContextDialog.showModal();
  try {
    const data = await api(path);
    if (request !== sampleContextRequest || !sampleContextDialog.open) return;
    fillSampleContext(data);
    lockSampleContext(false);
    if (focusPeak && data.first_pass_input?.peak_setting) $("#first-pass-peak-mode").focus();
    showSampleContextStatus(data.updated_at ? `上次保存 ${stamp(data.updated_at)}` : "");
  } catch (error) {
    if (request === sampleContextRequest && sampleContextDialog.open) showSampleContextStatus(error.message, true);
  }
}

sampleContextClose.addEventListener("click", () => sampleContextDialog.close());
sampleContextDialog.addEventListener("cancel", event => {
  if (sampleContextClose.disabled) event.preventDefault();
});
sampleContextForm.addEventListener("submit", async event => {
  event.preventDefault();
  if (sampleContextSave.disabled) return;
  const form = new FormData(sampleContextForm);
  const confirmed = form.getAll("confirmed");
  form.delete("confirmed");
  const values = Object.fromEntries(form);
  const reviewAfter = event.submitter === sampleContextReview;
  const {images, revision} = sampleContextDraft;
  const payload = {values, confirmed, revision,
    keep_images: images.filter(image => image.id).map(image => image.id),
    new_images: images.filter(image => !image.id).map(image => ({name: image.name, base64: image.base64})),
  };
  const peak = sampleContextDraft.first_pass_input?.peak_setting;
  if (peak) payload.peak_setting = {basis: peak.basis, mode: $("#first-pass-peak-mode").value};
  let saved = false;
  lockSampleContext(true);
  showSampleContextStatus("正在保存…");
  try {
    const data = await api(sampleContextForm.dataset.path, {method: "POST", body: JSON.stringify(payload)});
    saved = true;
    fillSampleContext(data);
    updateContextCard(data);
    if (reviewAfter && data.review_path) {
      const review_supplement = data.local_review_supported &&
        (Object.keys(data.values).length > 0 || data.images.length > 0);
      showSampleContextStatus(review_supplement ? "已保存，正在发起本地图文复核…" : "已保存，正在发起复核…");
      const run = await api(data.review_path, {method: "POST", body: JSON.stringify({
        context_revision: data.revision, review_supplement,
      })});
      state.runs = [run, ...state.runs.filter(item => item.id !== run.id)];
      sampleContextDialog.close();
      go(`history/${run.id}`);
      schedulePoll();
    } else if (peak && data.first_pass_input?.can_start && data.first_pass_input.peak_setting?.mode) {
      sampleContextDialog.close();
      document.querySelector(`[data-register-first-pass="${CSS.escape(data.sample_id)}"]`)?.focus();
      toast("找峰设置已保存，可以开始生信处理。");
    } else {
      showSampleContextStatus(peak ? "已保存。" + (data.first_pass_input?.issue || "") : "已保存到本机。");
    }
  } catch (error) {
    showSampleContextStatus((saved ? "核对已保存。" : "") + error.message, true);
  } finally {
    lockSampleContext(false);
  }
});

function renderPhaseProgress(title, done, total, phase, current = "phase-current") {
  const segments = Array.from({length: total}, (_, index) => {
    const status = index < done ? "phase-done" : index === done ? current : "";
    return `<span class="${status}"></span>`;
  }).join("");
  return `<div class="phase-progress">
    <div class="phase-progress-heading"><strong>${title}</strong><span>已完成 ${done} / ${total} 个阶段</span></div>
    <div class="phase-progress-track" role="progressbar" aria-label="${title}" aria-valuemin="0"
      aria-valuemax="${total}" aria-valuenow="${done}" aria-valuetext="已完成 ${done} / ${total} 个阶段，${escape(phase)}">${segments}</div>
    <p>${escape(phase)}</p>
  </div>`;
}

function renderRemoteProgress(run) {
  const current = activeRun(run) ? "phase-current" : (run.status === "failed" || needsRemoteReassessment(run)) ? "phase-failed" : "";
  if (run.remote_fastq) {
    const remote = run.remote_fastq;
    if (remote.reused_delivery) return renderPhaseProgress("现有交付核验", 1, 1, run.message);
    const done = remote.stages_complete ?? (run.result_package ? 5 : Number(!!remote.job_id));
    return renderPhaseProgress(remote.plan.pairing_id ? "配对 IgG 计算进度" : "超算首算进度", done, 5, run.message, current);
  }
  const remote = run.remote_rerun;
  if (!remote) return "";
  const done = remote.after ? (needsRemoteReassessment(run) ? 3 : 4) : (remote.stages_complete ?? Number(!!remote.job_id));
  return renderPhaseProgress("超算重跑与复评", done, 4, run.message, current) + renderReassessmentRetry(run);
}

function renderReassessmentRetry(run) {
  if (!needsRemoteReassessment(run) || activeRun(run)) return "";
  const busy = state.deciding.has(run.id);
  const error = run.track_review?.reassessment_error;
  return `<div class="reassessment-retry">
    <button class="button primary" type="button" data-retry-reassessment="${escape(run.id)}" ${busy ? "disabled" : ""}>${busy ? "正在重试…" : "重试模型复评"}</button>
    ${error ? `<details class="workspace-disclosure" data-detail="reassessment-error"><summary>查看复评失败原因</summary><p>${escape(error)}</p></details>` : ""}
  </div>`;
}

function renderPipelineProgress(run) {
  const finished = run.status === "completed_pipeline" &&
    (!run.model_review_requested || run.track_review?.status === "completed_review");
  if (!activeRun(run) && !finished) return "";
  const steps = run.steps.filter(step => step.status !== "skipped");
  const total = steps.length + Number(!!run.model_review_requested);
  if (!total) return "";
  const done = finished ? total : steps.filter(step => step.status === "done").length;
  const current = steps.find(step => step.status === "running");
  const phase = finished ? "本次分析已完成" : run.status === "queued" ? "等待执行" : run.baseline_ready ? "Agent 正在复核质控结果" :
    current?.label || "正在准备输入";
  return renderPhaseProgress(run.model_review_requested ? "完整分析进度" : "基础分析进度", done, total, phase);
}

function renderPairedProgress(run) {
  if (!run.paired_adaptive) return "";
  const review = run.track_review;
  if (run.paired_rerun_accepted || review?.rerun_started) {
    if (!activeRun(run)) {
      return run.status === "completed_review" && review?.reassessment && run.rerun_figure ?
        renderPhaseProgress("调参重跑进度", 3, 3, "重跑、复评和对照图均已完成") : "";
    }
    const done = review?.reassessment ? 2 : review?.rerun ? 1 : 0;
    const phase = run.status === "queued" ? "等待重跑" : done === 2 ? "正在生成前后对照图" :
      done === 1 ? "Agent 正在复评重跑结果" : review?.rerun_started ? "正在重跑 MACS3 找峰并统计结果" : "正在核对重跑输入";
    return renderPhaseProgress("调参重跑进度", done, 3, phase);
  }
  const waiting = run.status === "awaiting_rerun";
  if (!waiting && !activeRun(run)) return "";
  const ready = run.evidence_preparing === false || !!review?.evidence;
  const phase = waiting ? "等待你确认是否重跑" : run.status === "queued" ? "等待执行" :
    ready ? "Agent 正在根据证据选择下一步" : "正在整理轨道与候选峰证据";
  return renderPhaseProgress("首轮分析进度", waiting ? 2 : Number(ready), 2, phase);
}

function renderSingleReviewProgress(run) {
  const review = run.track_review, finished = run.status === "completed_review";
  if (!activeRun(run) && !finished) return "";
  const action = review?.answer?.decision?.action;
  if (action?.startsWith("compare_") && (!finished || review.reassessment)) {
    const done = finished ? 2 : Number(!!review.comparison);
    const phase = finished ? "比较与复评已完成" : done ? "Agent 正在复评比较结果" : "正在比较已有分析结果";
    return renderPhaseProgress("比较与复评进度", done, 2, phase);
  }
  const ready = !!review?.evidence || !!review?.summary;
  const phase = finished ? "首轮分析已完成" : run.status === "queued" ? "等待执行" :
    ready ? "Agent 正在根据证据选择下一步" : "正在整理轨道与候选峰证据";
  return renderPhaseProgress(run.result_package ? "模型复核进度" : "首轮分析进度", finished ? 2 : Number(ready), 2, phase);
}

function renderPipeline(run, content) {
  const summary = run.result;
  const open = content.dataset.runId === run.id ? Array.from(content.querySelectorAll("details[open]")).map(n => n.dataset.detail) : [];
  const link = name => `/api/runs/${encodeURIComponent(run.id)}/artifacts/${name}`;
  const files = new Map((run.artifacts || []).map(f => [f.name, f]));
  const fileRow = (name, label) => files.has(name) ? `<tr><td>${escape(label)}</td><td>${bytes(files.get(name).bytes)}</td><td><a href="${link(name)}" download>下载</a></td></tr>` : "";
  const stepLabels = {pending:"未开始",running:"进行中",done:"已完成",skipped:"已跳过",cancelled:"已停止",failed:"失败"};
  const qc = summary?.qc, reportMetrics = run.report_metrics || {};
  content.dataset.runId = run.id;
  content.innerHTML = `<div class="run-topline"><h3>${escape(run.name)}</h3><p>${escape(run.sample_id)} · ${run.source === "fastq" ? "原始 FASTQ" : run.source === "resume" ? "本轮生成的 BAM" : "已有去重 BAM"} · ${stamp(run.created_at)}</p></div>
    ${renderPipelineProgress(run)}
    <p class="run-disclaimer" role="status">${escape(run.message)}</p>
    ${run.error ? `<p class="inline-error" role="alert">${escape(run.error)}</p>` : ""}
    ${state.pollError ? `<p class="inline-error" role="alert">${escape(state.pollError)}</p>` : ""}
    ${renderModelTrace(run, open)}
    ${summary ? `<p class="source-note">本次真实计算。Peak 为无匹配 IgG 的候选结果；靶点和实验设计待确认，文件检查通过不代表实验合格。</p>
      <div class="table-wrap"><table class="pipeline-metrics"><thead><tr><th>本次统计</th><th>结果</th></tr></thead><tbody>
      ${reportMetrics.raw_reads != null ? `<tr><td>清理前 / 保留读段</td><td>${count(reportMetrics.raw_reads)} / ${count(reportMetrics.retained_reads)}</td></tr><tr><td>清理前 Q30</td><td>${percent(reportMetrics.raw_q30_rate)}</td></tr><tr><td>主比对率（清理后${run.source === "resume" ? "，原 FASTQ 任务" : ""}）</td><td>${percent(reportMetrics.primary_mapping_rate)}</td></tr>` : ""}
      <tr><td>配对片段</td><td>${count(qc.fragments)}</td></tr>
      <tr><td>重复标记比例</td><td>${percent(qc.duplicate_fraction)}${run.source === "bam" ? "（输入已去重）" : "（本次保留重复）"}</td></tr>
      <tr><td>窄峰候选 / 片段 FRiP</td><td>${count(qc.peaks.narrow.count)} / ${percent(qc.frip.narrow.fraction)}</td></tr>
      <tr><td>宽峰候选 / 片段 FRiP</td><td>${count(qc.peaks.broad.count)} / ${percent(qc.frip.broad.fraction)}</td></tr></tbody></table></div>
      <p class="field-help">FRiP：与相应候选峰重叠的片段占比。当前仅描述本次结果，不按峰数或 FRiP 自动选优。</p>
      ${run.status === "completed_pipeline" && summary.validation === "passed" ?
        `<section class="rerun-visuals">${renderIgvTracks(run.id, "可在同一坐标下查看 CPM 信号、候选窄峰和宽峰。")}</section>` : ""}
      <h3 class="result-heading">分析文件</h3><div class="table-wrap"><table><thead><tr><th>文件用途</th><th>大小</th><th>操作</th></tr></thead><tbody>
      ${fileRow("coverage.cpm.bw", "全基因组 CPM 轨道 · BW")}${fileRow("narrow.peaks.bed", "窄峰候选 · BED")}${fileRow("broad.peaks.bed", "宽峰候选 · BED")}${fileRow("report.md", "结果说明")}${fileRow("fastp.html", "本次 fastp 报告（HTML 文本）")}
      </tbody></table></div>
      <section class="chart-section"><h3>片段长度分布</h3><img class="result-plot" src="${link("fragment-length.png")}" alt="本次分析的配对片段长度分布，范围 0 到 1000 bp"></section>
      <section class="chart-section"><h3>基因 TSS 周围信号</h3><p class="field-help">GENCODE v44 基因级 TSS ±3 kb，CPM。仅供描述，不适用于所有靶点的统一合格判断。</p><img class="result-plot" src="${link("tss.profile.png")}" alt="本次计算的基因 TSS 周围平均 CPM 信号曲线"></section>
      <details data-detail="tss" ${open.includes("tss") ? "open" : ""}><summary>TSS 热图、矩阵和完整文件</summary><img class="result-plot heatmap" src="${link("tss.heatmap.png")}" alt="基因 TSS 周围信号热图"><div class="table-wrap"><table><thead><tr><th>文件</th><th>大小</th><th>操作</th></tr></thead><tbody>${[...files.keys()].filter(name => !["coverage.cpm.bw","narrow.peaks.bed","broad.peaks.bed","report.md","fastp.html"].includes(name)).map(name => fileRow(name,name)).join("")}</tbody></table></div></details>
      <details data-detail="limits" ${open.includes("limits") ? "open" : ""}><summary>参数与分析限制</summary><p class="field-help">BW：25 bp、CPM、配对片段覆盖。MACS3：BAMPE、q=0.01，宽峰 cutoff=0.1。TSS：50 bp 窗口，保留缺失值。</p><ul>${summary.warnings.map(w => `<li>${escape(w)}</li>`).join("")}</ul></details>` : ""}
    <div class="run-actions">${activeRun(run) ? `<button class="button danger" data-cancel="${escape(run.id)}" ${state.stopping.has(run.id) ? "disabled" : ""}>${state.stopping.has(run.id) ? "正在停止…" : "停止计算"}</button>` : ""}<a class="button secondary" href="/api/runs/${encodeURIComponent(run.id)}/report" download>下载运行记录</a>${files.has("commands.json") ? `<a class="button secondary" href="${link("commands.json")}" download>下载工具命令记录</a>` : ""}</div>
    ${files.has("tool.log") ? logPreview(link("tool.log"), "pipeline-log", open) : ""}
    ${files.has("bowtie2.log") ? logPreview(link("bowtie2.log"), "align-log", open, "比对日志") : ""}
    ${run.steps.length ? `<details data-detail="steps" ${open.includes("steps") || activeRun(run) ? "open" : ""}><summary>运行步骤</summary><ol class="timeline">${run.steps.map((step,index) => `<li class="timeline-step ${escape(step.status)}"><span class="step-number">${index+1}</span><div><strong>${escape(step.label)}</strong><span class="step-state">${stepLabels[step.status] || escape(step.status)}</span></div></li>`).join("")}</ol></details>` : ""}
    ${run.events.length ? `<details data-detail="events" ${open.includes("events") ? "open" : ""}><summary>事件记录</summary><ul class="event-list">${run.events.map(event => `<li><time>${stamp(event.at,true)}</time><span>${escape(event.message)}</span></li>`).join("")}</ul></details>` : ""}`;
}

function renderSpikein(run, content) {
  const base = `/api/runs/${encodeURIComponent(run.id)}`;
  const open = content.dataset.runId === run.id ? Array.from(content.querySelectorAll("details[open]")).map(n => n.dataset.detail) : [];
  content.dataset.runId = run.id;
  content.innerHTML = `<div class="run-topline"><h3>${escape(run.name)}</h3><p>${escape(run.sample_id)} · ${stamp(run.created_at)}</p></div>
    ${run.error ? `<p class="inline-error" role="alert">${escape(run.error)}</p>` : `<dl class="run-summary">
      <div><dt>Spike-in 片段</dt><dd>${count(run.spikein_fragments)}</dd></div>
      <div><dt>缩放系数</dt><dd>${count(run.scale_numerator)} ÷ ${count(run.spikein_fragments)} = ${Number(run.scale_factor).toFixed(6)}</dd></div>
      <div><dt>轨道</dt><dd>hg38 全基因组 · ${escape(run.result?.bin_size)} bp · 仅 Spike-in 缩放</dd></div></dl>
      <p class="source-note">使用与 spike-in 配套的历史人源 BAM 重新生成轨道。当前样本无匹配 IgG；未做有对照的找峰。</p>`}
    ${renderModelTrace(run)}
    <div class="run-actions">${run.status === "completed_spikein" ? `<a class="button secondary" href="${base}/artifacts/coverage.spikein.bw" download>下载 BigWig</a>
      <a class="button secondary" href="${base}/artifacts/report.md" download>下载结果说明</a>` : ""}
      <a class="button secondary" href="${base}/report" download>下载运行记录</a></div>
    ${run.artifacts?.some(f => f.name === "tool.log") ? logPreview(`${base}/artifacts/tool.log`, "spikein-log", open) : ""}`;
}

function reviewActionCard(run) {
  const id = escape(run.id), review = run.track_review;
  const q = review?.answer?.decision?.qvalue;
  const busy = state.deciding.has(run.id);
  const disabled = busy ? "disabled" : "";
  if (run.remote_rerun) {
    const {plan, job_id: job, after} = run.remote_rerun;
    return `<section class="decision-callout"><h3>超算重算</h3>
      <p class="decision-parameter">MACS3 找峰 · q 从 ${escape(plan.before.qvalue)} 调到 ${escape(plan.qvalue)}</p>
      ${job ? `<p>Slurm 作业号 ${escape(job)}</p>` : ""}
      ${after ? `<a class="button primary" href="#${runRerunRoute(run)}">查看前后对比</a>` : ""}</section>`;
  }
  if (run.remote_proposal && run.status === "awaiting_rerun") {
    return `<section class="decision-callout"><h3>确认超算重算参数</h3>
      <p class="decision-parameter">MACS3 找峰 · q 从 ${escape(review.evidence.settings.qvalue)} 调到 ${escape(q)}</p>
      <div class="run-actions"><button class="button primary" data-remote-decision="${id}" data-accept="true" ${disabled}>接受并提交超算</button>
      <button class="button secondary" data-remote-decision="${id}" data-accept="false" ${disabled}>保留原结果</button></div></section>`;
  }
  if (run.calculation_handoff) {
    const receipt = run.calculation_return;
    return `<section class="decision-callout"><h3>${receipt ? "已登记计算回传" : "待计算同学回传"}</h3>
      <p class="decision-parameter">MACS3 找峰 · q 从 0.01 调到 ${escape(run.calculation_handoff.qvalue)}</p>
      <div class="run-actions">
        <a class="button secondary" href="/api/runs/${encodeURIComponent(run.id)}/calculation-handoff" download>下载计算交接单</a>
        <a class="button secondary" href="#${receipt ? runRerunRoute(run) : "result-packages"}">
          ${receipt ? "查看结果" : "导入计算结果"}</a>
      </div></section>`;
  }
  if (run.status === "awaiting_rerun") {
    return `<section class="decision-callout" aria-labelledby="rerun-choice-${id}">
      <h3 id="rerun-choice-${id}">人工决定</h3>
      <p class="decision-parameter">MACS3 找峰 · q 从 0.01 调到 ${escape(q)}</p>
      <div class="run-actions" aria-busy="${busy}">
        <button class="button primary" data-confirm-handoff="${id}" ${disabled}>接受并生成交接单</button>
        <button class="button secondary" data-decide-rerun="${id}" data-accept="false" ${disabled}>保留原结果</button>
      </div></section>`;
  }
  const lastDecision = review?.reassessment?.decision || review?.answer?.decision;
  if (run.status === "completed_review" && lastDecision?.action === "request_evidence") {
    const pending = run.paired_review && awaitingPairAdvice(run.sample_id);
    return `<section class="decision-callout context-only" aria-label="这条建议需要补证据"><h3>这条建议需要补证据</h3>
      <p>模型给出了要核对的信息。重跑入口会在 Agent 提出具体的工具参数后出现。</p>
      ${run.paired_review ? `<div class="run-actions">${pending ? `<a class="button primary" href="#history/${escape(pending.id)}">查看待确认的调参建议</a>` : ""}
        <button class="button secondary" data-open-pair-agent="${escape(run.sample_id)}">前往启动 Agent</button></div>` : ""}</section>`;
  }
  return "";
}

const finalReviewDecision = review => review?.reassessment?.decision || review?.answer?.decision;

function renderHumanReview(run) {
  const decision = finalReviewDecision(run.track_review);
  if (run.remote_rerun || run.calculation_handoff || run.status === "awaiting_rerun") return reviewActionCard(run);
  if (run.status !== "completed_review" || !decision) return "";
  const id = escape(run.id), busy = state.deciding.has(run.id);
  if (decision.action === "tune_igg_qvalue" && run.paired_rerun_accepted !== false) return "";
  return `<section class="workspace-human"><h4>人工决定</h4>
    ${run.human_review ? `<p class="review-choice" role="status">${run.human_review.accepted ? "已接受建议" : "未接受建议"}</p>` :
      run.paired_rerun_accepted === false && decision.action === "tune_igg_qvalue" ? '<p class="review-choice">已选择保留原结果</p>' :
      `<div class="run-actions" aria-busy="${busy}">
        <button class="button primary" data-review-decision="${id}" data-accept="true" ${busy ? "disabled" : ""}>接受建议</button>
        <button class="button secondary" data-review-decision="${id}" data-accept="false" ${busy ? "disabled" : ""}>不接受</button>
      </div>`}
  </section>`;
}

function renderReviewAdvice(review, open, title = "模型建议") {
  const decision = finalReviewDecision(review);
  if (!decision) return "";
  const used = (decision.evidence_used || []).map(key => evidenceLabels[key] || key);
  const missing = (decision.missing_information || []).map(key => Object.hasOwn(contextLabels, key) ? contextLabels[key] : key);
  const corrected = review.evidence?.qc?.experiment_context?.matched_igg === "unavailable" &&
    decision.missing_information?.some(key => /igg/i.test(key));
  const initial = review.reassessment?.decision && review.answer?.decision;
  const assessment = decision.assessment && decision.assessment !== decision.reason ? decision.assessment : "";
  return `<section class="workspace-advice"><h4>${title}</h4>
    <p class="workspace-verdict">${escape(decisionLabel(decision))}</p>
    <p>${escape(modelText(decision.reason))}</p>
    ${renderSupplementEvidence(review.reassessment || review.answer)}
    ${corrected ? "<p>此历史记录的 IgG 待补提示已核对。该样本无匹配 IgG。</p>" : ""}
    ${missing.length ? `<p><strong>${corrected ? "模型原回复列出的待确认项" : "待确认"}</strong> ${escape(missing.join("、"))}</p>` : ""}
    ${assessment || used.length || initial ? `<details class="workspace-disclosure" data-detail="advice" ${open.includes("advice") ? "open" : ""}>
      <summary>查看评估详情</summary>
      ${initial ? `<p><strong>首轮建议</strong> ${escape(decisionLabel(initial))}</p>` : ""}
      ${assessment ? `<p>${escape(modelText(assessment))}</p>` : ""}
      ${used.length ? `<p><strong>引用依据</strong> ${escape(used.join("、"))}</p>` : ""}</details>` : ""}
  </section>`;
}

function renderSupplementEvidence(answer) {
  const supplement = answer?.supplement;
  if (!supplement) return "";
  return `<div class="local-review-evidence">
    <p><strong>本地图文复核</strong> · 补录 ${count(supplement.text_fields)} 项 · 图片 ${count(supplement.images.length)} 张</p>
    <p>${escape(supplement.effect)}</p>
    ${supplement.images.length ? `<details class="workspace-disclosure"><summary>查看模型读到的图片内容</summary>
      <ol>${supplement.images.map(line => `<li>${escape(line)}</li>`).join("")}</ol></details>` : ""}
  </div>`;
}

function renderRerunAdvice(run) {
  const review = run?.track_review;
  const initial = review?.answer?.decision, reassessment = review?.reassessment?.decision;
  const beforeQ = review?.evidence?.settings?.qvalue;
  const initialLabel = initial?.action === "tune_igg_qvalue" && beforeQ != null ?
    `带 IgG 找峰的 q 值从 ${beforeQ} 调至 ${initial.qvalue}` : "";
  const terms = {overlaps_controlled: "原峰重叠区间", removed: "未保留的原峰区间",
    target_higher: "目标信号偏强", igg_higher: "IgG 信号偏强", target_local_peak: "目标局部峰", FRiP: "落峰比例"};
  const phases = [
    ["重跑前的建议", initial, initialLabel, run ? "暂无调参建议记录。" : "暂时无法读取对应任务的模型建议。"],
    ["重跑后的复评", reassessment, "", needsRemoteReassessment(run) ? run.message : run ? "暂无复评记录。" : ""],
  ];
  return `<section class="workspace-advice rerun-advice" aria-labelledby="rerun-advice-heading">
    <h2 id="rerun-advice-heading">模型建议</h2>
    <div class="rerun-advice-grid">${phases.filter(([, decision, , empty]) => decision || empty).map(([title, decision, label, empty]) => {
      const assessment = decision?.assessment || decision?.reason || "";
      const summary = modelText(assessment).replace(/\b(overlaps_controlled|removed|target_higher|igg_higher|target_local_peak|FRiP)\b/g,
        key => terms[key]);
      const reason = decision?.reason;
      return `<section><h3>${title}</h3>
        ${decision ? `<p class="workspace-verdict">${escape(label || decisionLabel(decision))}</p>
          ${summary ? `<p>${escape(summary)}</p>` : ""}
          ${reason && reason !== summary ? `<details class="workspace-disclosure"><summary>查看模型原始理由</summary>
            <p>${escape(reason)}</p></details>` : ""}
          ${renderSupplementEvidence(title === "重跑后的复评" ? review.reassessment : review.answer)}` : `<p>${escape(empty)}</p>`}
        ${title === "重跑后的复评" ? renderReassessmentRetry(run) : ""}</section>`;
    }).join("")}</div>
  </section>`;
}

function renderVisibleRerunAdvice(run) {
  const node = $("#rerun-results-advice");
  if (!node || $("#view-rerun-results").hidden) return;
  run ??= state.runs.find(item => item.id === node.dataset.runId);
  if (run?.id !== node.dataset.runId) return;
  const key = JSON.stringify([run.updated_at, run.status, state.deciding.has(run.id)]);
  if (node.dataset.key === key) return;
  node.dataset.key = key;
  node.innerHTML = renderRerunAdvice(run);
}

function reviewEvents(run, open) {
  const events = run.events?.length ? run.events : [{at: run.created_at, message: "从已有结果发起模型复核。"},
    ...(activeRun(run) ? [] : [{at: run.updated_at, message: run.message}])];
  return `<details data-detail="review-events" ${open.includes("review-events") ? "open" : ""}><summary>本次执行记录</summary>
    <ul class="event-list">${events.map(event => `<li><time>${stamp(event.at, true)}</time><span>${escape(event.message)}</span></li>`).join("")}</ul>
  </details>`;
}

function renderCurrentReview(run, content, open) {
  const review = run.track_review, inHistory = content.id === "history-run-content", id = escape(run.id);
  const sent = review?.sent_summaries || [];
  const error = review?.error || state.runError || state.pollError;
  const progress = run.remote_rerun ? renderRemoteProgress(run) : activeRun(run) ?
    (run.paired_adaptive ? renderPairedProgress(run) : renderSingleReviewProgress(run)) : "";
  const href = run.result_package ? workspaceRoute(run.sample_id, run.result_package) : workspaceRoute(run.sample_id);
  const comparison = review?.comparison || review?.evidence?.comparison;
  const showBasis = inHistory && review?.evidence?.baseline;
  const verification = review?.reassessment_verification || run.experiment_verification;
  const verified = (verification?.confirmed || []).map(key => evidenceLabels[key] || key);
  content.dataset.runId = run.id;
  content.innerHTML = `${inHistory ? `<div class="run-topline"><h3>${escape(run.sample_id)}</h3>
    <p>${escape(run.result_package)} · ${stamp(run.created_at)}</p></div>` : ""}
    ${showBasis ? `<section class="workspace-stage"><h3>复核依据</h3>
      ${pairedEvidenceTable(review.evidence.baseline, comparison, true)}</section>` : ""}
    ${verified.length ? `<p class="field-help">本次采用的实验核对 · ${escape(verified.join("、"))}</p>` : ""}
    ${run.reviewed_rerun_id ? `<p class="field-help">本次复核已结合 <a href="#rerun-results/${escape(run.reviewed_rerun_id)}">此前完成的重跑结果</a>。</p>` : ""}
    ${progress}
    ${renderReviewAdvice(review, open, run.remote_rerun?.after ?
      (needsRemoteReassessment(run) ? "重跑前的模型建议" : "重跑后的模型复评") : undefined)}
    ${renderHumanReview(run)}
    ${error ? `<p class="inline-error" role="alert">${escape(error)}</p>` :
      !progress && !finalReviewDecision(review) ? `<p role="status">${escape(run.message)}</p>` : ""}
    ${(inHistory || run.result_package) && sent.length ?
      summaryDetails("查看本次发送摘要", sent.map((payload, index) => [`第 ${index + 1} 次请求`, payload]), open) : ""}
    ${inHistory && run.result_package ?
      renderPackageSources(review?.evidence_sources, resultPackagePath(run.result_package, run.sample_id)) : ""}
    ${inHistory ? reviewEvents(run, open) : ""}
    <div class="run-actions workspace-run-actions">
      ${activeRun(run) && !run.remote_rerun ? `<button class="button danger" data-cancel="${id}" ${state.stopping.has(run.id) ? "disabled" : ""}>停止复核</button>` : ""}
      ${inHistory ? `<a href="#${href}">打开样本当前记录</a>` : `<a href="#history/${id}">运行详情</a>`}
      <a href="/api/runs/${id}/report" download>下载运行记录</a>
    </div>`;
}

function signedMetric(value, digits) {
  const rounded = Number(value.toFixed(digits));
  const sign = rounded > 0 ? "+" : rounded < 0 ? "−" : "";
  return sign + Math.abs(rounded).toLocaleString("zh-CN", {minimumFractionDigits: digits, maximumFractionDigits: digits});
}

function renderRerunMetrics(before, after) {
  const metrics = [
    {label:"候选峰数", before:before.peak_count, after:after.peak_count, format:count, digits:0, unit:"个"},
    {label:"目标落峰比例", before:before.target.frip, after:after.target.frip, format:percent, digits:2, unit:"百分点", scale:100},
    {label:"IgG 落峰比例", before:before.igg.frip, after:after.igg.frip, format:percent, digits:2, unit:"百分点", scale:100},
  ];
  const beforeIgg = before.igv_screen?.overlaps_controlled?.median_igg_cpm;
  const afterIgg = after.igv_changes?.median_igg_cpm_in_rerun_overlap;
  if (Number.isFinite(beforeIgg) && Number.isFinite(afterIgg)) {
    metrics.push({label:"重叠区间的 IgG 中位信号", before:beforeIgg, after:afterIgg,
      format:value=>value.toFixed(4), digits:4, unit:"CPM"});
  }

  const rows = metrics.map(metric => {
    const max = Math.max(metric.before, metric.after) || 1;
    const valueCell = value => `<strong>${metric.format(value)}</strong><meter aria-hidden="true" min="0" max="${max}" value="${value}"></meter>`;
    const delta = signedMetric((metric.after - metric.before) * (metric.scale ?? 1), metric.digits);
    return `<tr><th scope="row">${metric.label}</th><td class="comparison-before">${valueCell(metric.before)}</td>
      <td class="comparison-after">${valueCell(metric.after)}</td><td class="comparison-delta"><strong>${delta}</strong><small>${metric.unit}</small></td></tr>`;
  }).join("");

  return `<div class="table-wrap"><table class="rerun-metrics" aria-label="找峰指标前后对比"><thead><tr><th scope="col">指标</th>
    <th scope="col">重跑前 <small>q = ${escape(before.qvalue ?? "—")}</small></th>
    <th scope="col">重跑后 <small>q = ${escape(after.qvalue)}</small></th><th scope="col">变化</th></tr></thead><tbody>${rows}</tbody></table></div>`;
}

function renderRerunComparison(run, resultPage = false) {
  const review = run.track_review, after = review.rerun;
  const before = {...review.comparison, qvalue: review.evidence?.settings?.qvalue};
  const shifts = after.igv_changes, restored = shifts?.removed_now_overlapping, lost = shifts?.overlapping_now_missing;
  const id = escape(run.id);
  const originalBed = `/api/samples/${encodeURIComponent(run.sample_id)}/artifacts/with-igg.peaks.bed`;
  const newArtifact = name => `/api/runs/${encodeURIComponent(run.id)}/artifacts/${name}`;
  const decision = review.reassessment?.decision;
  const canReplay = !resultPage && run.paired_adaptive && run.status === "completed_review" && review.peak_executions === 1;
  const headingId = resultPage ? "rerun-results-metrics" : `rerun-comparison-${id}`;
  return `<section class="rerun-comparison" aria-labelledby="${headingId}">
    <div class="rerun-comparison-heading"><h3 id="${headingId}">${resultPage ? "指标对比" : "重跑前后对比"}</h3>
      ${canReplay ? `<button class="button secondary" data-replay-rerun="${id}" ${state.deciding.has(run.id) ? "disabled" : ""}>本地验证重跑</button>` : ""}</div>
    ${renderRerunMetrics(before, after)}
    ${restored ? `<div class="rerun-intervals"><h4>原峰区间的保留变化</h4><p>找回 <strong>${count(restored.total)}</strong> 个区间，其中 <strong>${count(restored.target_higher)}</strong> 个目标信号偏强、<strong>${count(restored.igg_higher)}</strong> 个 IgG 信号偏强。${lost ? `此前保留的区间有 <strong>${count(lost.total)}</strong> 个在重跑后失去。` : ""}</p></div>` : ""}
    ${decision && !resultPage ? `<p class="rerun-verdict"><span>模型复评</span><strong>${escape(decisionLabel(decision))}</strong></p>` : ""}
    <div class="library-files rerun-downloads"><a href="${originalBed}" download>重跑前 BED</a><a href="${newArtifact("tuned.peaks.bed")}" download>重跑后 BED</a>
      <a href="${newArtifact("commands.json")}" download>工具命令</a><a href="${newArtifact("tool.log")}" download>计算日志</a></div>
  </section>`;
}

function renderIgvViewer(frame, description, desktopSession = "") {
  const url = escape(frame);
  return `<div class="rerun-visuals-heading"><h3>IGV 轨道对照</h3><div class="section-actions">
    ${frame ? `<a class="button secondary" href="${url}" target="_blank" rel="noopener">宽屏查看</a>` : ""}
    ${desktopSession ? `<a class="button secondary" href="${escape(desktopSession)}" download>下载 IGV Desktop 会话</a>` : ""}</div></div>
    ${frame ? `<p class="field-help">${escape(description)}</p>
      <div class="igv-view-area"><iframe class="igv-comparison" src="${url}" title="IGV 基因组轨道对照" loading="lazy"></iframe></div>` : ""}`;
}

function renderIgvTracks(runId, description, showViewer = true) {
  const id = encodeURIComponent(runId);
  return renderIgvViewer(showViewer ? `/igv-view.html?run=${id}` : "", description, `/api/runs/${id}/igv-session`);
}

function renderRerunImages(run, open) {
  const figure = run.rerun_figure;
  const figureUrl = figure ? `/api/runs/${encodeURIComponent(run.id)}/artifacts/${encodeURIComponent(figure.name)}` : "";
  const original = `/api/samples/${encodeURIComponent(run.sample_id)}/artifacts`;
  const originalImages = [["target-tss-heatmap.png", "目标 TSS 热图"], ["igg-tss-heatmap.png", "IgG TSS 热图"]];
  return `<section class="rerun-visuals" aria-label="找峰图像对比">
    ${renderIgvTracks(run.id, "目标和 IgG 共用纵轴，两轮候选峰各占一条轨道。可以切换代表区间，也可以缩放或输入坐标。", !activeRun(run))}
    ${figure ? `<details class="original-qc-images" data-detail="pair-static-figure" ${open.includes("pair-static-figure") ? "open" : ""}>
      <summary>静态对照图</summary>
      <p class="field-help">左边是重跑前，右边是重跑后。每行使用相同坐标与纵轴。</p>
      <a href="${figureUrl}" download>下载 PNG</a>
      <figure class="track-comparison"><div class="track-comparison-image"><img src="${figureUrl}" alt="代表区间的重跑前后对照。每行显示同一对目标和 IgG 覆盖轨道，下方标出各轮候选峰。" loading="lazy"></div></figure></details>` :
      run.track_review?.figure_error ? `<p class="field-help">${escape(run.track_review.figure_error)}</p>` : activeRun(run) ? '<p class="field-help" role="status">正在准备轨道对照图。</p>' : ""}
    <details class="original-qc-images" data-detail="pair-original-images" ${open.includes("pair-original-images") ? "open" : ""}>
      <summary>原始质控图</summary><p class="field-help">两轮使用同一对轨道。这些是原有的 TSS 热图。</p>
      <div class="original-qc-grid">${originalImages.map(([name, label]) => `<figure><figcaption>${label}</figcaption>
        <img class="qc-plot" src="${original}/${name}" alt="${label}" loading="lazy"></figure>`).join("")}</div></details>
  </section>`;
}

const reviewStep = (title, body) => `<section class="review-step"><h3>${title}</h3>${body}</section>`;
const reviewMetrics = rows => `<dl class="library-metrics">${rows.map(([label, value]) =>
  `<div><dt>${label}</dt><dd>${value}</dd></div>`).join("")}</dl>`;

function renderReviewLayout(run, content, {open, progress, sections, baselineButton, extra = ""}) {
  const id = escape(run.id), review = run.track_review;
  content.dataset.runId = run.id;
  content.innerHTML = `<div class="run-topline"><h3>${escape(run.name)}</h3><p>${escape(run.sample_id)} · ${stamp(run.created_at)}</p></div>
    ${progress}
    <p class="run-disclaimer" role="status">${escape(run.message)}</p>
    <div class="review-steps">${sections.join("")}</div>
    ${run.status === "completed_review" && !run.calculation_handoff && finalReviewDecision(review)?.action !== "tune_igg_qvalue" ? renderHumanReview(run) : ""}
    ${review?.evidence ? renderReviewEvidence(review, open) : ""}
    ${review?.error && review.answer ? `<p class="inline-error" role="alert">${escape(review.error)}</p>` : ""}
    ${state.runError || state.pollError ? `<p class="inline-error" role="alert">${escape(state.runError || state.pollError)}</p>` : ""}
    <div class="run-actions">${activeRun(run) ? `<button class="button danger" data-cancel="${id}" ${state.stopping.has(run.id) ? "disabled" : ""}>停止任务</button>` : ""}
      ${baselineButton}
      <a class="button secondary" href="/api/runs/${encodeURIComponent(run.id)}/report" download>下载运行记录</a></div>
    ${reviewEvents(run, open)}${extra}`;
}

function renderPairedTrackReview(run, content, open) {
  const review = run.track_review;
  const sample = state.samples.find(item => item.id === run.sample_id);
  const pair = sample?.pair, decision = review?.answer?.decision;
  const afterReview = review?.reassessment?.decision;
  const before = review?.comparison || review?.evidence?.comparison;
  const beforeQ = review?.evidence?.settings?.qvalue ?? pair?.peak_settings?.qvalue;
  const screen = before?.igv_screen;
  const original = review?.evidence?.baseline;
  const beforeBed = `/api/samples/${encodeURIComponent(run.sample_id)}/artifacts/with-igg.peaks.bed`;
  const evidence = decision?.evidence_used || [];
  let confirmation = reviewActionCard(run);
  if (!confirmation && decision?.action === "tune_igg_qvalue") {
    confirmation = `<p>${run.paired_rerun_accepted === false ? "你选择了保留原结果。" : run.reused_plan_id ? "你接受了沿用原参数重跑。" : run.paired_rerun_accepted || review?.rerun_started ? "已接受建议，按建议参数执行。" : "任务结束，尚未执行重跑。"}</p>`;
  }
  let result = "";
  if (review?.rerun) {
    result = renderRerunComparison(run) + renderRerunImages(run, open);
  } else if (original && before && decision?.action === "compare_igg") {
    const rows = [["无 IgG", original], ["使用 IgG", before]];
    result = `<div class="table-wrap"><table class="library-peaks"><thead><tr><th>方案</th><th>候选峰数</th><th>目标落峰比例</th><th>IgG 落峰比例</th></tr></thead>
      <tbody>${rows.map(([label,row])=>`<tr><th scope="row">${label}</th><td>${count(row.peak_count)}</td><td>${percent(row.target.frip)}</td><td>${percent(row.igg.frip)}</td></tr>`).join("")}</tbody></table></div>`;
  } else if (decision && !run.calculation_handoff && !activeRun(run) && run.status !== "awaiting_rerun" && run.status !== "failed") {
    result = `<p>${decision.action === "request_evidence" ? "本次复核的证据已保存。" : "本次使用已有找峰结果。"}</p>`;
  }
  if (afterReview) {
    result += `<details data-detail="pair-final-judgment" ${open.includes("pair-final-judgment") ? "open" : ""}><summary>查看模型复评理由</summary>
      <p>${escape(modelText(afterReview.reason))}</p></details>`;
  }
  renderReviewLayout(run, content, {
    open,
    progress: renderPairedProgress(run),
    sections: [
      reviewStep("本次分析", `<p>以已有过滤 BAM 和全基因组候选峰为起点，复核带 IgG 的 CUT&Tag 找峰。</p>
        ${reviewMetrics([["目标样本",escape(run.sample_id)], ["IgG 对照",escape(pair?.control_id || "—")]])}`),
      reviewStep("起始结果", reviewMetrics([["找峰阈值 q",escape(beforeQ ?? "—")], ["带 IgG 候选峰",count(before?.peak_count ?? pair?.peak_counts?.["with-igg"])],
        ["目标落峰比例",percent(before?.target?.frip ?? pair?.fragment_overlap?.target?.["with-igg"]?.fraction)],
        ["IgG 落峰比例",percent(before?.igg?.frip ?? pair?.fragment_overlap?.igg?.["with-igg"]?.fraction)]]) + `<a href="${beforeBed}" download>下载起始 BED</a>`),
      reviewStep("模型依据与建议", decision ? `<p class="decision-result"><strong>${escape(decisionLabel(decision))}</strong></p>
        <p>${escape(modelText(decision.reason))}</p>
        ${evidence.length ? `<ul class="decision-evidence">${evidence.map(key=>`<li>${escape(evidenceLabels[key] || key)}</li>`).join("")}</ul>` : ""}
        ${screen ? `<p class="field-help">自动统计覆盖 ${count(screen.removed.total)} 个原先筛掉的区间，其中 ${count(screen.removed.target_higher)} 个目标信号偏强，${count(screen.removed.igg_higher)} 个 IgG 信号偏强。</p>` : ""}
        ${run.reused_plan_id ? `<p><a href="#history/${escape(run.reused_plan_id)}">查看沿用的建议</a></p>` : ""}
        ${run.chat_reference_id ? `<p><a href="#history/${escape(run.chat_reference_id)}">查看对话引用的运行</a></p>` : ""}` :
        `<p>${escape(review?.error || "正在准备证据与模型判断。")}</p>`),
      confirmation ? reviewStep("人工决定", confirmation) : "",
      result ? reviewStep(review?.rerun ? "接受后的结果" : "分析结果", result) : "",
    ],
    baselineButton: `<a class="button secondary" href="#${sampleLibraryRoute(run.sample_id)}">查看原分析结果</a>`,
  });
}

function renderSingleComparison(review) {
  const comparison = review.comparison;
  const table = (labels, rows) => `<div class="table-wrap"><table class="library-peaks">
    <thead><tr><th scope="col">指标</th>${labels.map(label=>`<th scope="col" class="numeric">${escape(label)}</th>`).join("")}</tr></thead>
    <tbody>${rows.map(([label, first, second])=>`<tr><th scope="row">${label}</th><td class="numeric">${first}</td><td class="numeric">${second}</td></tr>`).join("")}</tbody>
  </table></div>`;
  const narrow = review.evidence?.qc?.narrow_peaks, broad = review.evidence?.qc?.broad_peaks;
  if (comparison.action === "compare_peak_sets" && narrow && broad) {
    return table(["窄峰", "宽峰"], [
      ["候选峰数", count(narrow.peaks), count(broad.peaks)],
      ["峰宽中位数（bp）", count(narrow.median_width_bp), count(broad.median_width_bp)],
      ["片段落峰比例", percent(narrow.frip), percent(broad.frip)],
    ]);
  }
  const core = review.evidence?.core || review.summary, before = core?.bw_statistics, after = comparison.statistics;
  if (before && after) {
    const mean = value => Number.isFinite(value) ? value.toFixed(4) : "—";
    return table([`${core.parameters.bin_size} bp 原窗口`, `${comparison.bin_bp ?? comparison.window_bp} bp 聚合窗口`], [
      ["有值窗口", count(before.interval_count), count(after.interval_count)],
      ["非零窗口", count(before.nonzero_intervals), count(after.nonzero_intervals)],
      ["平均信号", mean(before.preview_mean), mean(after.preview_mean)],
    ]);
  }
  return "";
}

function renderSingleTrackReview(run, content, open) {
  const baseline = state.runs.find(item => item.id === run.baseline_id && item.sample_id === run.sample_id);
  const review = run.track_review, decision = review?.answer?.decision;
  const qc = baseline?.result?.qc, evidence = review?.evidence?.qc;
  const bin = baseline?.result?.coverage?.bin_size ?? review?.evidence?.core?.parameters?.bin_size;
  const spikein = completedFor(run.sample_id, "spikein", "completed_spikein")[0];
  const noIgg = evidence?.experiment_context?.matched_igg === "unavailable" || spikein?.matched_igg === false;
  const files = new Set((baseline?.artifacts || []).map(f => f.name));
  const fileLink = name => `/api/runs/${encodeURIComponent(run.baseline_id)}/artifacts/${name}`;
  const downloadLinks = [["coverage.cpm.bw", "CPM BigWig"], ["narrow.peaks.bed", "窄峰 BED"], ["broad.peaks.bed", "宽峰 BED"],
    ["report.md", "分析报告"], ["tss.profile.png", "TSS 曲线"]].filter(([name]) => files.has(name));
  const missing = decision?.missing_information || [];
  const corrected = noIgg && missing.some(item => /igg/i.test(item));
  const proposal = decision ? `<p class="decision-result"><strong>${escape(decisionLabel(decision))}</strong></p>
    ${corrected ? '<p class="field-help">此历史回复曾把 IgG 列作待补证据。该样本已确认无匹配 IgG。</p>' : ""}
    ${decision.assessment && decision.assessment !== decision.reason ? `<p>${escape(modelText(decision.assessment))}</p>` : ""}
    <p>${escape(modelText(decision.reason))}</p>
    ${decision.evidence_used?.length ? `<p class="field-help">引用证据 · ${escape(decision.evidence_used.map(key => evidenceLabels[key] || key).join("、"))}</p>` : ""}
    ${missing.length ? `<p class="field-help">${corrected ? "历史回复所列信息" : "待确认"} · ${escape(missing.map(key => Object.hasOwn(contextLabels, key) ? contextLabels[key] : key).join("、"))}</p>` : ""}` :
    `<p>${escape(review?.error || (activeRun(run) ? "正在准备证据与模型判断。" : run.message))}</p>`;
  const after = review?.reassessment?.decision;
  let result = review?.comparison ? `<p>${escape(comparisonEffect(review.comparison))}</p>${renderSingleComparison(review)}` :
    run.status === "completed_review" ? "<p>已保留原 CPM 轨道和候选峰。</p>" : "";
  if (after) result += `<p class="decision-result"><strong>模型复评 · ${escape(decisionLabel(after))}</strong></p><p>${escape(modelText(after.reason))}</p>`;
  if (baseline && !activeRun(run) && ["coverage.cpm.bw", "narrow.peaks.bed", "broad.peaks.bed"].every(name => files.has(name))) {
    result += renderIgvTracks(run.id, "在同一坐标下查看这份样本的 CPM 信号、候选窄峰和宽峰。");
  }
  renderReviewLayout(run, content, {
    open,
    progress: renderSingleReviewProgress(run),
    sections: [
      reviewStep("本次分析", `<p>复核已有的全基因组 CPM、候选峰与质控证据。</p>
        ${reviewMetrics([["目标样本", escape(run.sample_id)], ["IgG 对照", noIgg ? "无匹配 IgG" : "匹配情况待核对"]])}`),
      reviewStep("起始结果", reviewMetrics([
        ["CPM 窗口", bin ? `${escape(bin)} bp` : "—"],
        ["配对片段数", count(qc?.fragments ?? evidence?.fragment_qc?.fragments)],
        ["候选窄峰", count(qc?.peaks?.narrow?.count ?? evidence?.narrow_peaks?.peaks)],
        ["候选宽峰", count(qc?.peaks?.broad?.count ?? evidence?.broad_peaks?.peaks)],
      ]) + (downloadLinks.length ? `<div class="library-files">${downloadLinks.map(([name, label]) =>
        `<a href="${fileLink(name)}" download>${label}</a>`).join("")}</div>` : "")),
      reviewStep("模型依据与建议", proposal),
      result ? reviewStep("分析结果", result) : "",
    ],
    baselineButton: baseline ? `<button class="button secondary" data-run="${escape(baseline.id)}">查看原分析结果</button>` : "",
    extra: files.has("tool.log") ? logPreview(fileLink("tool.log"), "baseline-tool-log", open, "原分析工具日志") : "",
  });
}

function renderTrackReview(run, content) {
  const sameRun = content.dataset.runId === run.id;
  const open = sameRun ? Array.from(content.querySelectorAll("details[open]")).map(node => node.dataset.detail) : [];
  if (content.id === "run-content" || run.result_package) {
    const key = JSON.stringify([run.id, run.updated_at, run.status, state.runError, state.pollError, state.deciding.has(run.id), state.stopping.has(run.id)]);
    if (sameRun && content.dataset.reviewKey === key) return;
    content.dataset.reviewKey = key;
    return renderCurrentReview(run, content, open);
  }
  const mayShowIgv = run.paired_review ? !!run.track_review?.rerun : !!run.baseline_id;
  const viewKey = !activeRun(run) && mayShowIgv ?
    JSON.stringify([run.updated_at, run.status, run.rerun_figure?.bytes, state.runError, state.pollError, state.deciding.has(run.id), run.human_review]) : "";
  if (sameRun && viewKey && content.dataset.igvViewKey === viewKey) return;
  content.dataset.igvViewKey = viewKey;
  if (run.paired_review) renderPairedTrackReview(run, content, open);
  else renderSingleTrackReview(run, content, open);
}

function renderPreset(run, content) {
  const open = content.dataset.runId === run.id && content.querySelector('details[open]');
  const apiRun = `/api/runs/${encodeURIComponent(run.id)}`;
  const decision = run.answer?.decision;
  const pair = run.status === "completed_comparison", blocked = run.status === "blocked_no_matched_igg";
  const downloads = {"coverage.cpm.bw": "CPM BigWig", "coverage.spikein.bw": "Spike-in BigWig", "tool.log": "计算日志"};
  content.dataset.runId = run.id;
  content.innerHTML = `<div class="run-topline"><h3>${escape(run.name)}</h3><p>${escape(run.sample_id)} · ${stamp(run.created_at)} · ${run.source === "web" ? "网页发起" : "本地终端运行"}</p></div>
    ${activeRun(run) ? `<p class="run-disclaimer" role="status">${escape(run.message)}</p>` : ""}
    ${decision ? `<section class="model-trace"><h3>模型建议</h3><p><strong>${decision.action === "generate_pair" ? "用相同输入生成两份轨道" : "保留原候选峰"}</strong></p><p>${escape(decision.reason)}</p></section>` : ""}
    ${pair || blocked ? `<section class="reused-results"><h3>实际执行</h3>
      <p>${pair ? `复用同一份历史去重 BAM，生成两份 hg38 全基因组 BigWig，窗口均为 ${escape(run.bin_size)} bp。用时约 ${Math.round(run.execution_seconds)} 秒。` : "已确认无匹配 IgG，程序停止找峰并保留原窄峰和宽峰 BED。"}</p>
      <p class="field-help">模型请求 ${count(run.model_requests)} 次 · 轨道计算 ${count(run.coverage_executions)} 次 · 找峰 ${count(run.peak_executions)} 次 · FASTQ 比对 ${count(run.fastq_executions)} 次</p>
      <ul>${pair ? run.artifacts.map(a => `<li><a href="${apiRun}/artifacts/${escape(a.name)}" download>${downloads[a.name]}</a></li>`).join("") :
        run.preserved_peaks.map((a) => `<li><a href="/api/runs/${encodeURIComponent(run.baseline_id)}/artifacts/${escape(a.name)}" download>${a.name === "narrow.peaks.bed" ? "原窄峰 BED" : "原宽峰 BED"}</a></li>`).join("")}</ul></section>` : ""}
    ${run.error ? `<p class="inline-error" role="alert">${escape(run.error)}</p>` : ""}
    ${state.runError ? `<p class="inline-error" role="alert">${escape(state.runError)}</p>` : ""}
    ${run.sent_summary ? `<details class="log-preview" ${open ? "open" : ""}><summary>查看发给模型的摘要</summary><pre>${escape(JSON.stringify(run.sent_summary, null, 2))}</pre></details>` : ""}
    <div class="run-actions">${activeRun(run) ? `<button class="button danger" data-cancel="${escape(run.id)}" ${state.stopping.has(run.id) ? "disabled" : ""}>停止预设</button>` : ""}
      <a class="button secondary" href="${apiRun}/report" download>下载运行记录</a></div>`;
}

function renderRun() {
  const inHistory = !!state.historyRunId;
  const run = inHistory ? state.historyRun : workspaceRun();
  const content = $(inHistory ? "#history-run-content" : "#run-content");
  const label = $(inHistory ? "#history-run-label" : "#current-run-label");
  renderStartButton(inHistory ? workspaceRun() : run);
  if (inHistory) $("#history-run-status").textContent = state.historyError || (run ? "" : "正在读取运行详情…");
  else {
    renderWorkspaceContext(run);
    renderWorkspaceRerunLink(run);
    $("#widen-results").hidden = !run;
  }
  content.hidden = !run;
  label.textContent = run ? (run.mode === "review" && activeRun(run) && !run.remote_rerun ? "复核中" : runLabel(run)) : "";
  label.className = "status " + (run ? runClass(run) : "");
  if (!run) return;
  if (run.remote_comparison) {
    const {plan, job_id: job, stages_complete: done, summary} = run.remote_comparison;
    const open = content.dataset.runId === run.id && content.querySelector('details[data-detail="review-events"]')?.open;
    content.dataset.runId = run.id;
    content.innerHTML = `<div class="run-topline"><h3>${escape(run.name)}</h3>
      <p>${plan.samples.map(row => escape(row.sample_id)).join(" 与 ")}${job ? " · Slurm " + escape(job) : ""}</p></div>
      ${renderPhaseProgress(plan.stage === "differential" ? "Agent 超算差异分析" : "Agent 超算共同峰进度", done, 3, run.message,
        activeRun(run) ? "phase-current" : run.status === "failed" ? "phase-failed" : "")}
      ${summary ? `<p>${summary.matched ? MatchedStudy.headline(summary) : count(summary.consensus_peaks)+" 个统一峰区间"} · ${escape(plan.comparison_label)}</p>` : ""}
      ${summary && plan.stage === "differential" ? `<a class="button primary" href="#${differenceArea(summary)}/${escape(run.id)}">查看差异峰与富集</a>` : ""}
      ${run.result_package ? `<a class="button primary" href="#${resultPackageRoute(run.result_package, run.sample_id)}">${plan.stage === "historical_comparison" ? "查看探索性比较" : "打开共同峰结果包"}</a>` : ""}
      ${reviewEvents(run, open ? ["review-events"] : [])}`;
    return;
  }
  if (run.remote_fastq) {
    const {plan, job_id: job} = run.remote_fastq;
    const open = content.dataset.runId === run.id && content.querySelector('details[data-detail="review-events"]')?.open;
    content.dataset.runId = run.id;
    content.innerHTML = `<div class="run-topline"><h3>${escape(run.name)}</h3>
      <p>${escape(run.sample_id)} · ${plan.control ? "匹配 IgG " + escape(plan.control) : "单样本，不使用 IgG"}${job ? " · Slurm " + escape(job) : ""}</p></div>
      ${plan.duplicate_mode ? `<p class="field-help">${escape(processingLabel(plan))}</p>` : ""}
      ${renderRemoteProgress(run)}
      ${run.result_package ? plan.pairing_id ?
        `<a class="button primary" href="#${workspaceRoute(run.sample_id, run.result_package)}">打开配对结果并复核</a>` :
        `<a class="button primary" href="#${sampleLibraryRoute(run.sample_id, run.result_package)}">打开样本结果</a>` : ""}
      ${reviewEvents(run, open ? ["review-events"] : [])}`;
    return;
  }
  if (run.mode === "review") return renderTrackReview(run, content);
  if (run.mode === "pipeline") return renderPipeline(run, content);
  if (run.mode === "agent") return renderAgent(run, content);
  if (run.mode === "spikein") return renderSpikein(run, content);
  if (run.mode === "preset") return renderPreset(run, content);
  const sameRun = content.dataset.runId === run.id;
  const open = sameRun ? Array.from(content.querySelectorAll("details[open]")).map((node) => node.dataset.detail) : [];
  const focused = content.contains(document.activeElement) ? document.activeElement.closest("details")?.dataset.detail : null;
  const real = run.mode === "coverage";
  const stepLabels = { pending: "未开始", running: "进行中", done: "已完成", simulated: "模拟", cancelled: "已停止", failed: "失败" };
  const steps = run.steps.map((step, index) => `<li class="timeline-step ${escape(step.status)}"><span class="step-number">${index + 1}</span><div><strong>${escape(step.label)}</strong><span class="step-state">${escape(stepLabels[step.status] || step.status)}</span><p>${escape(step.detail)}</p></div></li>`).join("");
  content.dataset.runId = run.id;
  content.innerHTML = `<div class="run-topline"><h3>${escape(run.name)}</h3><p>${escape(run.sample_id)} · ${stamp(run.created_at)}</p></div>
    ${activeRun(run) ? `<progress class="run-progress" max="100" value="${run.progress}" aria-label="任务步骤进度">${run.progress}%</progress>` : ""}
    ${real ? `<dl class="run-summary"><div><dt>真实区域试跑</dt><dd>chr1:1,000,000–2,000,000</dd></div><div><dt>计算参数</dt><dd>窗口 25 bp · 未标准化 · 仅计 R1 读段</dd></div></dl>` : `<dl class="run-summary"><div><dt>历史报告</dt><dd>人源片段 <strong>${count(run.baseline.metrics.human_fragments)}</strong></dd></div><div><dt>演示计划</dt><dd>轨道窗口 <strong>${run.plan.bin_size_before} → ${run.plan.bin_size_after} bp</strong></dd></div></dl>`}
    <p class="run-disclaimer">${escape(run.message)}</p>
    ${run.error ? `<p class="inline-error" role="alert">${escape(run.error)}</p>` : ""}
    ${state.runError ? `<p class="inline-error" role="alert">${escape(state.runError)}</p>` : ""}
    ${state.pollError ? `<p class="inline-error" role="alert">${escape(state.pollError)}</p>` : ""}
    ${renderModelTrace(run, open)}
    ${real && run.status === "completed" && run.result ? coverageChart(run.result) : ""}
    ${run.artifacts?.some(f => f.name === "tool.log") ? logPreview(`/api/runs/${encodeURIComponent(run.id)}/artifacts/tool.log`, "coverage-log", open) : ""}
    <div class="run-actions">${activeRun(run) ? `<button class="button danger" data-cancel="${escape(run.id)}" ${state.stopping.has(run.id) ? "disabled" : ""}>${state.stopping.has(run.id) ? "正在停止…" : real ? "停止计算" : "停止演示"}</button>` : ""}${real && run.status === "completed" ? `<a class="button secondary" href="/api/runs/${encodeURIComponent(run.id)}/artifacts/coverage.bw" download>下载 BW</a>` : ""}<a class="button secondary" href="/api/runs/${encodeURIComponent(run.id)}/report" download>下载运行记录</a>${run.artifacts?.some((file) => file.name === "tool.log") ? `<a class="button secondary" href="/api/runs/${encodeURIComponent(run.id)}/artifacts/tool.log" download>下载日志</a>` : ""}</div>
    <details data-detail="steps" ${open.includes("steps") ? "open" : ""}><summary>运行步骤</summary><ol class="timeline">${steps}</ol></details>
    <details data-detail="events" ${open.includes("events") ? "open" : ""}><summary>事件记录</summary><ul class="event-list">${run.events.map((event) => `<li><time>${stamp(event.at, true)}</time><span>${escape(event.message)}</span></li>`).join("")}</ul></details>`;
  if (focused) content.querySelector(`details[data-detail="${focused}"] summary`)?.focus({ preventScroll: true });
}

function renderHistory() {
  const runs = state.runs.filter(run => state.archivedRunIds.has(run.id) === state.showArchived);
  const filters = `<div class="history-filters" aria-label="切换运行记录视图">
    <button class="button secondary" data-history-view="current" aria-pressed="${!state.showArchived}">纵览</button>
    <button class="button secondary" data-history-view="archived" aria-pressed="${state.showArchived}">已删除</button>
    ${state.showArchived ? '<p class="field-help">已删除的记录可移回纵览，产物仍可查看。</p>' : ""}
  </div>`;
  if (!runs.length) {
    $("#history-content").innerHTML = filters + `<div class="empty-state"><h2>${state.showArchived ? "暂无已删除记录" : "暂无运行记录"}</h2></div>`;
    return;
  }
  const type = run => run.paired_adaptive ? "配对样本 Agent" : run.mode === "pipeline" ? (run.model_review_requested ? "FASTQ 分析与模型复核" : "基础分析 · " + (run.source === "fastq" ? "FASTQ" : "BAM")) :
    ({ review: "模型复核", supercomputer_comparison: "Agent 超算共同峰", spikein: "Spike-in 轨道", preset: "模型预设", agent: "旧区域联通测试", coverage: "区域工具试跑", demo: "流程演示" }[run.mode] || "分析记录");
  $("#history-content").innerHTML = filters + `<div class="table-wrap"><table class="history-table"><thead><tr><th scope="col">任务 / 样本</th><th scope="col">类型</th><th scope="col">创建时间</th><th scope="col">状态</th><th scope="col">操作</th></tr></thead><tbody>${runs.map((run) => `<tr><td><span class="history-name">${escape(run.name)}</span><span class="table-secondary">${escape(run.sample_id)}</span></td><td>${type(run)}</td><td>${stamp(run.created_at)}</td><td><span class="status ${runClass(run)}">${runLabel(run)}</span></td><td><div class="history-row-actions"><button class="table-action" data-run="${escape(run.id)}" aria-label="查看记录：${escape(run.name)}">${run.status === "awaiting_rerun" ? "查看建议" : "查看记录"}</button><button class="table-action${state.showArchived ? "" : " history-delete"}" data-archive-run="${escape(run.id)}" data-archive="${!state.showArchived}" aria-label="${state.showArchived ? "恢复" : "删除"}${escape(run.name)}" ${state.archiving.has(run.id) ? "disabled" : ""}>${state.showArchived ? "恢复" : "删除"}</button></div></td></tr>`).join("")}</tbody></table></div>`;
}

function renderSettings() {
  const setup = state.setup;
  const connection = $("#model-connection-status"), button = $("[data-test-model]"), result = $("#model-test-result");
  connection.textContent = setup.model_connected ? "最近一次合成测试通过" : setup.model_key_configured ? "待连接测试" : "待配置";
  connection.classList.toggle("running", !!setup.model_connected);
  $("#settings-model-name").textContent = setup.model_name === "尚未配置" && setup.team_model_name ? setup.team_model_name : setup.model_name || "尚未配置";
  $("#settings-model-key").textContent = setup.model_key_configured ? "已配置" : "待配置";
  button.disabled = !setup.model_key_configured || !!state.testingModel;
  button.textContent = state.testingModel ? "正在测试…" : "测试模型";
  const form = $("#team-model-form");
  form.hidden = !setup.team_model_setup_available || (!!setup.model_connected && !!setup.delivery_scope_configured);
  form.querySelector("button").disabled = $("#team-model-key").disabled = !!state.testingModel;
  $("#team-model-guide").textContent = !form.hidden ? `团队模型 ${setup.team_model_name}（${setup.team_model_url}）。个人密钥验证通过后保存在本机。` :
    !setup.team_model_name && !setup.delivery_scope_configured ? "使用团队超算交付复核时，将最新版组内配置包解压到项目目录，再点「重新读取本机配置」。" :
    !setup.delivery_scope_configured ? "请核对本机 .env 中的模型地址、名称和摘要开关是否与组内配置一致。" : "";
  const back = $("#model-back-to-review"), target = state.workspacePackage || state.packageTargets[0];
  back.hidden = !(setup.model_connected && setup.delivery_scope_configured);
  back.textContent = target ? "返回模型复核" : "去同步超算交付";
  back.href = target ? "#"+workspaceRoute(target.sampleId,target.packageId) : "#result-packages";
  result.hidden = !state.modelTestMessage;
  result.textContent = state.modelTestMessage || "";
  $("#settings-pipeline").textContent = setup.pipeline_runtime?.ready ? "可生成 BAM、轨道、候选峰和质控报告" : "尚未就绪";
  $("#settings-coverage").textContent = setup.tools_connected ? "可用于区域计算" : "尚未就绪";
  $("#settings-samtools").textContent = setup.coverage_runtime?.samtools_ready ? "已接入基础检查与统计" : "尚未就绪";
}

async function refreshRuns() {
  const data = await api("/api/runs");
  const visible = visibleReviewId();
  const previous = state.runs.find(run => run.id === visible);
  const watched = $("#public-run-status");
  if (location.hash==="#public-study" && watched) {
    const current = data.runs.find(r => r.id === watched.dataset.id);
    if (activeRun(current)) watched.textContent=current.message;
    else loadDifferential(undefined,"public-study");
  }
  state.runs = data.runs;
  state.archivedRunIds = new Set(data.archived_run_ids);
  state.pollError = "";
  state.runs.filter((run) => !activeRun(run)).forEach((run) => state.stopping.delete(run.id));
  if (state.currentRun) {
    const item = state.runs.find((run) => run.id === state.currentRun.id);
    if (item) state.currentRun = { ...state.currentRun, ...item };
  }
  const historyRun = state.runs.find(run => run.id === state.historyRunId);
  if (historyRun) state.historyRun = { ...state.historyRun, ...historyRun };
  const returned = state.runs.find(run => (run.remote_fastq || run.remote_comparison) && run.result_package &&
    !state.packageTargets.some(target => target.packageId === run.result_package) && !state.catalog.pairs.flat().some(v=>v.packageId===run.result_package)) || state.runs.some(run=>run.remote_rerun?.after && !state.catalog.samples.some(s=>s.reruns.some(v=>v.id===run.id)));
  if (returned) {
    await loadPackageTargets().catch(() => {});
    renderSampleSelection();
  }
  if (!$("#comparison-panel").hidden) renderComparisons();
  renderMode();
  renderRun();
  renderHistory();
  renderVisibleRerunAdvice();
  if (!$("#view-samples").hidden) renderSamples();
  openReturnedComparison(previous, data.runs.find(run => run.id === visible));
  schedulePoll();
}

function schedulePoll() {
  clearTimeout(state.poll);
  const active = state.runs.filter(activeRun);
  if (active.length) {
    const delay = active.every(run => run.status === "remote_pending" && !run.remote_rerun?.after) ? 5000 : 900;
    state.poll = setTimeout(() => refreshRuns().catch((error) => { state.pollError = "运行状态暂未更新：" + error.message; renderRun(); schedulePoll(); }), delay);
  }
}

async function load() {
  try {
    const [samples, setup, runs, firstPass] = await Promise.all([
      api("/api/samples"), api("/api/health"), api("/api/runs"),
      api("/api/supercomputer-results/fastq").catch(error => ({inputs: [], error: error.message})),
      loadPackageTargets().catch(() => {}),
    ]);
    $(".app-error")?.remove();
    state.samples = samples.samples;
    state.setup = setup;
    state.runs = runs.runs;
    state.firstPass.inputs = firstPass.inputs || [];
    state.firstPass.configError = firstPass.error || "";
    if (!location.hash && state.catalog.source && !state.packageTargets.length) history.replaceState(null,"","#samples");
    state.libraryData = null;
    state.archivedRunIds = new Set(runs.archived_run_ids);
    if (!state.samples.some((sample) => sample.id === state.selected)) state.selected = state.samples[0]?.id || null;
    state.currentRun = state.runs.find(run => run.id === state.currentRun?.id) || null;
    renderHistory(); renderSettings();
    // A user can open a design while the slower library request is still in flight.
    // Do not replace an already mounted form on completion of the startup request.
    const editing = (location.hash === "#differential/matched" && $("#matched-form")) ||
      (location.hash === "#differential" && $("#difference-form"));
    if (!editing) showView(location.hash.slice(1));
    if (!sshPanelVisible()) loadSupercomputerSync();
    schedulePoll();
  } catch (error) {
    if (!$(".app-error")) $("#main-content").insertAdjacentHTML("afterbegin", `<div class="app-error" role="alert"><strong>本地服务暂时没有响应</strong><p>${escape(error.message)}</p><button class="button secondary" data-retry>重新读取</button></div>`);
    $("#start-demo").disabled = true;
  }
}

function chatSample() {
  if (!$("#view-tracks").hidden || !$("#view-settings").hidden) return null;
  if (!$("#view-samples").hidden) {
    const selection = state.librarySelection;
    return selection && !selection.packageId && !workflowSamples().some(row => row.sampleId === selection.sampleId)
      ? state.samples.find(sample => sample.id === selection.sampleId) : null;
  }
  if (location.hash.startsWith("#result-packages") || location.hash.startsWith("#rerun-results/") || state.historyRun?.result_package ||
      (!$("#view-workspace").hidden && state.workspacePackage)) return null;
  if (!state.historyRunId) return currentSample();
  return state.samples.find(sample => sample.id === state.historyRun?.sample_id);
}

function renderChatLauncher() {
  $("#agent-chat-launcher").hidden = !chatSample();
  $("#agent-chat-launcher").disabled = $("#agent-chat-launcher").hidden;
}

function updateChatSend() {
  const chat = state.openChat;
  $("#agent-chat-send").disabled = !chat || !!chat.pending || !chat.draft.trim() || !modelReady(chat.sample);
}

function renderAgentChat() {
  const chat = state.openChat, log = $("#agent-chat-log");
  const userMessage = question => `<div class="agent-chat-message user"><strong>你</strong><p>${escape(question)}</p></div>`;
  log.innerHTML = chat.turns.map(turn => `${userMessage(turn.question)}<div class="agent-chat-message">
    <strong>Agent</strong><p>${escape(turn.reply)}</p>
    ${turn.comparison ? renderSingleComparison(turn.comparison) : ""}
    ${turn.notice ? `<p class="field-help">${escape(turn.notice)}</p>` : ""}
    ${turn.suggestion ? `<button class="button secondary" type="button" data-chat-suggestion="${escape(turn.suggestion.id)}">查看调参建议 · q = ${escape(turn.suggestion.qvalue)}</button>` : ""}
  </div>`).join("") + (chat.pending ? userMessage(chat.pending) + '<p class="field-help">Agent 正在查看这份样本…</p>' :
    chat.turns.length ? "" : '<p class="field-help">可以问这份样本的结果、请 Agent 做比较，或判断是否需要调整。</p>');
  log.scrollTop = log.scrollHeight;
  $("#agent-chat-question").disabled = !!chat.pending;
  $("#agent-chat-status").textContent = chat.error || (modelReady(chat.sample) ? "" : "当前样本的模型接入待确认。");
  updateChatSend();
}

function openAgentChat() {
  const sample = chatSample();
  if (!sample) return;
  const reference = state.historyRunId ? state.historyRun : null;
  const key = `${sample.id}:${reference?.id || ""}`;
  if (!state.chats.has(key)) state.chats.set(key, {sample, reference, turns: [], draft: "", pending: "", error: ""});
  const chat = state.chats.get(key);
  state.openChat = chat;
  $("#agent-chat-scope").textContent = `针对样本 ${sample.label}`;
  $("#agent-chat-source").textContent = reference ? `参考记录 · ${reference.name}` : "使用该样本已有的质控结果。";
  $("#agent-chat-question").value = chat.draft;
  renderAgentChat();
  $("#agent-chat").showModal();
  $("#agent-chat-question").focus();
  $("#agent-chat-log").scrollTop = $("#agent-chat-log").scrollHeight;
}

$("#agent-chat-launcher").addEventListener("click", openAgentChat);
$("#agent-chat-close").addEventListener("click", () => $("#agent-chat").close());
$("#agent-chat-question").addEventListener("input", event => {
  state.openChat.draft = event.target.value;
  updateChatSend();
});
$("#agent-chat-log").addEventListener("click", event => {
  const suggestion = event.target.closest("[data-chat-suggestion]");
  if (!suggestion) return;
  $("#agent-chat").close();
  go(`history/${suggestion.dataset.chatSuggestion}`);
});
$("#agent-chat-form").addEventListener("submit", async event => {
  event.preventDefault();
  const chat = state.openChat;
  if ($("#agent-chat-send").disabled || !chat || chat.pending) return;
  const question = chat.draft.trim();
  const history = chat.turns.slice(-2).map(turn => ({
    question: turn.question, reply: Array.from(turn.reply).slice(0, 800).join(""),
  }));
  chat.pending = question;
  chat.error = "";
  chat.draft = $("#agent-chat-question").value = "";
  renderAgentChat();
  try {
    const reply = await api("/api/agent-chat", {method: "POST", body: JSON.stringify({
      sample_id: chat.sample.id, run_id: chat.reference?.id ?? null, question, history,
    })});
    if (reply.sample_id !== chat.sample.id) throw new Error("答复的样本与当前对话不一致。");
    const run = reply.suggested_run;
    const turn = {question, reply: reply.reply, comparison: reply.comparison, notice: reply.notice};
    if (run) {
      if (run.sample_id !== chat.sample.id || !/^run-[0-9a-f]{12}$/.test(run.id)) throw new Error("建议的样本与当前对话不一致。");
      turn.suggestion = {id: run.id, qvalue: run.track_review.answer.decision.qvalue};
      state.runs = [run, ...state.runs.filter(item => item.id !== run.id)];
      renderRun();
      renderHistory();
      if (!$("#view-samples").hidden) renderSamples();
    }
    chat.turns.push(turn);
  } catch (error) {
    chat.error = error.message;
    chat.draft = question;
  } finally {
    chat.pending = "";
    if ($("#agent-chat").open && state.openChat === chat) {
      $("#agent-chat-question").value = chat.draft;
      renderAgentChat();
      $("#agent-chat-question").focus({preventScroll: true});
    }
  }
});

$("#sample-select").addEventListener("change", event => go("workspace/" + event.target.value));
$("#run-mode").addEventListener("change", renderMode);
$("#analysis-options").addEventListener("toggle", renderMode);
window.addEventListener("focus", () => {
  if (sshPanelVisible()) loadSupercomputerConnection();
});
document.addEventListener("change", (event) => {
  if (event.target.id === "library-sample-picker") return go(event.target.value);
  if (event.target.id !== "library-baseline") return;
  state.libraryBaselines.set(state.librarySelection.sampleId, event.target.value);
  renderSamples();
  $("#library-baseline")?.focus();
});

$("#task-form").addEventListener("submit", async (event) => {
  event.preventDefault();
  if ($("#start-demo").disabled || state.busy || state.runs.some(activeRun)) return;
  state.busy = true;
  $("#form-error").textContent = "";
  renderStartButton();
  const path = workspacePackagePath(), sampleId = state.workspacePackage?.sampleId ?? currentSample()?.id;
  const stillSelected = () => workspacePackagePath() === path && (state.workspacePackage?.sampleId ?? currentSample()?.id) === sampleId;
  try {
    const mode = $("#run-mode").value;
    const name = $("#task-name");
    let run;
    if (path) {
      const result = state.workspaceData?.result;
      const verification = result?.experiment_verification;
      const local = result?.local_review_supported && verification?.has_supplement;
      const payload = local ? {context_revision: verification.revision, review_supplement: true} : {};
      run = await api(path + "/review", {method: "POST", body: JSON.stringify(payload)});
    }
    else {
      const payload = {sample_id: sampleId, name: name.disabled ? taskNames[mode] : name.value, mode};
      if (mode === "pipeline") Object.assign(payload, {source: "fastq", model_review: true});
      else if (mode === "review") payload.baseline_id = cpmBaseline()?.id;
      else if (mode !== "paired_agent") Object.assign(payload, {mode: "preset", preset: mode, review_id: presetReview(mode)?.id});
      run = await api("/api/runs", {method: "POST", body: JSON.stringify(payload)});
    }
    state.currentRun = run;
    state.runs = [run, ...state.runs.filter((item) => item.id !== run.id)];
    state.runError = "";
    state.pollError = "";
    renderRun();
    renderHistory();
    schedulePoll();
    if (stillSelected() && !$("#view-workspace").hidden) {
      $("#workspace-review-heading").focus({preventScroll: true});
      $("#workspace-review").scrollIntoView({block: "nearest"});
    }
  } catch (error) {
    if (stillSelected()) $("#form-error").textContent = error.message;
    else toast(error.message);
    schedulePoll();
  } finally {
    state.busy = false;
    renderStartButton();
  }
});

const iggPairing = $("#igg-pairing");
const iggForm = $("#igg-pairing-form");
const iggFields = $("#igg-pairing-fields");
let checkedIggPairing = "";

function renderIggPairingControls() {
  const checked = !!checkedIggPairing, busy = iggFields.disabled;
  const registration = iggPairing.dataset.mode === "first-pass";
  const mode = registration ? iggForm.elements.mode.value : "paired";
  const paired = mode === "paired", fields = iggForm.elements;
  $("#first-pass-options").hidden = !registration;
  $("#first-pass-settings").hidden = $("#first-pass-settings").disabled = !registration;
  $("#igg-inputs").hidden = $("#igg-files-help").hidden = !paired;
  fields.control_choice.disabled = fields.control_id.disabled = fields.directory.disabled = !paired;
  $("#manual-control").hidden = !!fields.control_choice.value;
  fields.control_id.required = paired && !fields.control_choice.value;
  fields.directory.required = !registration && paired;
  fields.directory.placeholder = registration ? "留空使用登记目录或与目标相同的目录" : "填写超算实际目录";
  $("#igg-files-help").textContent = registration ? "请按实验记录确认配对。选用 IgG 还会同时保留无对照找峰结果。" :
    "填写存放这份 IgG 的两份 FASTQ 和对应 MD5 文件的目录。";
  const spike = registration && fields.normalization.value === "Spike-in";
  $("#spikein-fields").hidden = fields.spike_target.disabled = !spike;
  $("#igg-spikein-field").hidden = fields.spike_igg.disabled = !spike || !paired;
  const bam = registration && fields.source.value === "bam";
  const needsHistory = bam && iggPairing.dataset.history !== "true";
  $("#first-pass-history").hidden = fields.history.disabled = !needsHistory;
  fields.history.required = needsHistory;
  $("#first-pass-data").hidden = fields.data.disabled = !registration;
  $("#peak-threshold").textContent = "MACS3 BAMPE · " + thresholdLabel(fields.peak_mode.value);
  $("#first-pass-help").hidden = !registration;
  $("#first-pass-help").textContent = (bam ? "核对原 FASTQ、fastp 记录和双端清洗文件。历史 BAM 中已经移除的重复无法恢复。" :
    "核对双端 FASTQ 和 MD5，从原始读段开始。") + (iggPairing.dataset.base ? "将生成独立版本，保留原交付。" : "");
  $("#input-confirmation-label").textContent = !registration ? "我已按实验记录确认，这是该目标样本的配对 IgG。" :
    "我已核对样本、" + (paired ? "IgG 配对" : "无 IgG 方案") + (spike ? "、各文库外标计数" : "") + "和以上处理设置。";
  $("#igg-pairing-submit").textContent = registration ? "确认并提交超算" : "确认配对并提交超算";
  $("#igg-pairing-confirmation").hidden = !checked;
  $("#igg-pairing-connect").hidden = busy || checked || state.ssh.connection === "connected";
  $("#igg-pairing-close").disabled = busy;
  $("#igg-pairing-check").hidden = checked;
  $("#igg-pairing-check").disabled = busy || !mode;
  $("#igg-pairing-submit").hidden = !checked;
  $("#igg-pairing-submit").disabled = busy || !checked || !iggForm.elements.confirmed.checked;
}

function clearIggPairingCheck() {
  checkedIggPairing = "";
  iggForm.elements.confirmed.checked = false;
  $("#first-pass-preview").hidden = true;
  $("#first-pass-preview").replaceChildren();
  $("#igg-pairing-status").textContent = "";
  $("#igg-pairing-status").className = "";
}

$("#igg-pairing-close").onclick = () => iggPairing.close();
$("#igg-pairing-connect").onclick = () => {
  state.firstPass.intent = iggPairing.dataset.sample;
  iggPairing.dataset.route = location.hash.slice(1) || "samples";
  iggPairing.close();
};
iggPairing.addEventListener("cancel", event => {
  if (iggFields.disabled) event.preventDefault();
});
function selectControlPath() {
  const id = iggForm.elements.control_id.value.trim();
  const control = state.catalog.samples.find(row => row.role === "igg" && row.sampleId === id);
  iggForm.elements.directory.value = control?.profile?.data_directory || "";
  iggForm.elements.spike_igg.value = "";
}

iggForm.addEventListener("input", event => {
  if (event.target.name === "control_choice") {
    iggForm.elements.control_id.value = event.target.value;
    selectControlPath();
  }
  if (event.target.name === "control_id") selectControlPath();
  if (event.target.name !== "confirmed") clearIggPairingCheck();
  renderIggPairingControls();
});
iggForm.addEventListener("submit", async event => {
  event.preventDefault();
  if (iggFields.disabled) return;
  const submit = event.submitter?.id === "igg-pairing-submit";
  if (submit && (!checkedIggPairing || !iggForm.elements.confirmed.checked)) return;
  const registration = iggPairing.dataset.mode === "first-pass";
  const mode = iggForm.elements.mode.value;
  if (registration && !mode) return;
  const fields = iggForm.elements;
  const payload = !registration || mode === "paired" ?
    {control_id: fields.control_id.value.trim(), directory: fields.directory.value.trim()} : {};
  if (registration) {
    const spikein_fragments = Object.create(null);
    if (fields.normalization.value === "Spike-in") {
      spikein_fragments[iggPairing.dataset.sample] = fields.spike_target.valueAsNumber;
      if (mode === "paired") spikein_fragments[payload.control_id] = fields.spike_igg.valueAsNumber;
    }
    Object.assign(payload, {mode, data: fields.data.value.trim(),
      options: {source:fields.source.value, peak_mode:fields.peak_mode.value, duplicate_mode:fields.duplicate_mode.value,
        normalization:fields.normalization.value, spikein_fragments}});
    if (fields.source.value === "bam") payload.history = fields.history.disabled ? "" : fields.history.value.trim();
    if (iggPairing.dataset.base) payload.version_of = iggPairing.dataset.base;
  }
  if (submit) Object.assign(payload, {confirmed: true, [registration ? "registration_id" : "pairing_id"]: checkedIggPairing});
  const status = $("#igg-pairing-status");
  status.className = "";
  status.textContent = submit ? "正在登记超算任务…" : "正在核对超算上的输入文件…";
  iggFields.disabled = true;
  renderIggPairingControls();
  try {
    const reply = await api(iggPairing.dataset.path + (submit ? "" : "/check"),
      {method: "POST", body: JSON.stringify(payload)});
    if (submit) {
      state.runs = [reply, ...state.runs.filter(item => item.id !== reply.id)];
      iggPairing.close();
      if (reply.result_package) {
        await loadPackageTargets();
        renderSampleSelection();
      }
      go("history/" + reply.id);
      schedulePoll();
    } else {
      checkedIggPairing = registration ? reply.registration_id : reply.pairing_id;
      if (registration) {
        const preview = $("#first-pass-preview");
        preview.hidden = false;
        const settings = {...reply.options, stage:reply.stage};
        preview.innerHTML = `<p><strong>${escape(reply.target)}</strong> · ${escape(reply.batch)}
            ${reply.control ? " · 匹配 IgG " + escape(reply.control) + " · " + escape(settings.control_batch) : " · 不使用 IgG"}</p>
          <p>${escape(processingLabel(settings))}</p>
          ${Object.entries(settings.spikein_fragments).map(([id,n]) => `<p>${escape(id)} · 有效外标 ${count(n)} 对 · 缩放 × ${Number((10000/n).toPrecision(7))}</p>`).join("")}
          ${settings.version_of ? `<p>保留原版本 ${escape(settings.version_of.slice(-12))}，独立计算。</p>` : ""}
          <details><summary>查看已核对的超算位置</summary><p>目标 FASTQ · ${escape(reply.data)}</p>
            ${reply.bam ? `<p>目标 BAM · ${escape(reply.bam)}</p>` : ""}
            ${reply.control ? `<p>IgG FASTQ · ${escape(reply.control_data)}</p>` : ""}</details>`;
      }
      status.textContent = registration ? "输入文件已核对。确认以上信息后即可提交。" : "已核对文件清单。按实验记录确认配对后，可以提交超算。";
    }
  } catch (error) {
    clearIggPairingCheck();
    status.textContent = error.message;
    status.className = "inline-error";
    if (registration && error.message.includes("填入")) $("#first-pass-data").open = true;
  } finally {
    iggFields.disabled = false;
    renderIggPairingControls();
    if (iggPairing.open && checkedIggPairing) iggForm.elements.confirmed.focus();
  }
});

document.addEventListener("submit", async (event) => {
  const form = event.target.closest("form[data-peak-comparison]");
  if (!form) return;
  event.preventDefault();
  const button = form.querySelector('button[type="submit"]');
  const error = form.querySelector("[role=alert]");
  if (button.disabled) return;
  button.disabled = true;
  error.hidden = true;
  try {
    const run = await api(form.dataset.peakComparison + "/peak-comparison", {
      method: "POST", body: JSON.stringify({other_package: new FormData(form).get("other_package")}),
    });
    state.runs = [run, ...state.runs.filter(item => item.id !== run.id)];
    go("history/" + run.id);
    schedulePoll();
  } catch (failure) {
    error.textContent = failure.message;
    error.hidden = false;
  } finally {
    button.disabled = false;
  }
});

document.addEventListener("click", async (event) => {
  const registration = event.target.closest("[data-register-first-pass]");
  const igg = event.target.closest("[data-igg-pairing]");
  if (igg || registration) {
    if (iggPairing.open) return;
    const sample = registration?.dataset.registerFirstPass || igg.dataset.sample;
    const row = state.catalog.samples.find(item => item.sampleId === sample);
    const path = registration ? "/api/library/" + encodeURIComponent(sample) + "/first-pass" : igg.dataset.iggPairing + "/igg-pairing";
    const base = registration?.dataset.basePackage || "";
    const input = state.firstPass.inputs.find(r => r.sample_id === sample);
    const fields = iggForm.elements;
    iggForm.reset();
    $("#first-pass-data").open = false;
    Object.assign(iggPairing.dataset, {path, sample, base, mode:registration ? "first-pass" : "add-igg",
      history:String(!!row?.history_registered)});
    const controls = new Map(state.catalog.samples.filter(item => item.role === "igg")
      .map(item => [item.sampleId, item.profile?.batch || ""]));
    for (const choice of [registration?.dataset.control, input?.control_id, row?.profile?.suggested_control]) {
      if (choice && !controls.has(choice)) controls.set(choice, "");
    }
    $("#available-igg").replaceChildren(new Option("输入其他 IgG 测序名", ""),
      ...Array.from(controls, ([id,batch]) => new Option([id,batch].filter(Boolean).join(" · "), id)));
    if (registration) {
      const prior = registration.dataset;
      const control = base ? prior.control : row?.profile?.suggested_control || input?.control_id;
      fields.control_choice.value = fields.control_id.value = control || "";
      fields.data.value = row?.profile?.data_directory || "";
      if (control || base) fields.mode.value = control ? "paired" : "single";
      fields.source.value = ["bam","paired_bam"].includes(prior.stage) ||
        (!prior.stage && !input && !control && row?.history_registered) ? "bam" : "fastq";
      fields.peak_mode.value = prior.peakMode || (input?.peak_setting ? input.peak_setting.mode : "narrow");
      fields.duplicate_mode.value = prior.duplicate || "mark";
      fields.normalization.value = prior.normalization || "CPM";
      selectControlPath();
    }
    $("#igg-pairing-title").textContent = base ? "按新设置另算一版" : registration ? "核对并提交首算" : "补充配对 IgG";
    $("#igg-pairing-target").textContent = [sample, registration && row?.profile?.batch, base && "原版本 " + base.slice(-12)].filter(Boolean).join(" · ");
    clearIggPairingCheck();
    renderIggPairingControls();
    iggPairing.showModal();
    (registration ? iggForm.querySelector('input[name="mode"]:checked') || iggForm.querySelector('input[name="mode"]') :
      fields.control_choice).focus();
    await loadSupercomputerConnection();
    if (iggPairing.open && iggPairing.dataset.path === path) renderIggPairingControls();
    return;
  }
  const region = event.target.closest("[data-explore-region]");
  if (region) {
    const section = $("#exploration-tracks");
    const frame = section.querySelector('iframe');
    const index = Number(region.dataset.exploreRegion);
    const button = frame.contentDocument?.querySelectorAll('#igv-loci button')[index];
    if (button) button.click();
    else {
      const url = new URL(frame.src);
      url.searchParams.set('region',index);
      frame.src = url.href;
    }
    section.scrollIntoView({block:'start'});
    return;
  }
  const contrast = event.target.closest("[data-history-contrast]");
  if (contrast) {
    contrast.disabled = true;
    try {
      const run = await api("/api/supercomputer-results/history-comparison",{
        method:"POST",body:JSON.stringify({contrast:contrast.dataset.historyContrast})});
      state.runs=[run,...state.runs.filter(r=>r.id!==run.id)];
      go("history/"+run.id);
      schedulePoll();
    } catch(error) { toast(error.message); }
    finally { contrast.disabled=false; }
    return;
  }
  const navigation = event.target.closest("[data-view], [data-go]");
  if (navigation) return go(navigation.dataset.view || navigation.dataset.go);
  const context = event.target.closest("[data-sample-context]");
  if (context) return openSampleContext(context.dataset.sampleContext, context.hasAttribute("data-focus-peak"));
  if (event.target.closest("#refresh-result-packages")) {
    state.workspaceData = null;
    state.libraryData = null;
    return showView(location.hash.slice(1));
  }
  if (event.target.closest("#sync-supercomputer-results")) return loadSupercomputerSync(true);
  const downstream = event.target.closest("[data-package-downstream], [data-rerun-downstream]");
  if (downstream) {
    const content = document.getElementById(downstream.getAttribute("aria-controls"));
    downstream.disabled = true;
    content.textContent = "正在检查下游产物…";
    try {
      const path = downstream.dataset.rerunDownstream ? `/api/rerun-downstream/${downstream.dataset.rerunDownstream}` :
        `${downstream.dataset.packageDownstream}/downstream`;
      const {results} = await api(path);
      content.innerHTML = renderDownstreamResults(results);
      showMotifResults(content.querySelector("[data-motif-results]"), results.find(item => item.kind === "motif_enrichment")?.motif);
      downstream.textContent = "刷新下游结果";
    } catch (error) {
      content.textContent = error.message;
    } finally {
      downstream.disabled = false;
    }
    return;
  }
  const recordReturn = event.target.closest("[data-record-return]");
  if (recordReturn) {
    const returnView = location.hash;
    recordReturn.disabled = true;
    try {
      const run = await api(`${recordReturn.dataset.recordReturn}/record-return`, {method:"POST", body:"{}"});
      state.runs = [run, ...state.runs.filter(item => item.id !== run.id)];
      if (state.currentRun?.id === run.id) state.currentRun = run;
      if (state.workspaceData?.path === recordReturn.dataset.recordReturn) state.workspaceData = null;
      if (recordReturn.isConnected && location.hash === returnView) go(runRerunRoute(run));
    } catch (error) {
      toast(error.message);
    } finally {
      recordReturn.disabled = false;
    }
    return;
  }
  if (event.target.closest("#history-back")) {
    if (history.state?.cuttagRunParent) history.back();
    else go("history");
    return;
  }
  const tab = event.target.closest("[data-sample-tab]");
  if (tab) return setSampleTab(tab.dataset.sampleTab);
  const historyFilter = event.target.closest("[data-history-view]");
  if (historyFilter) {
    state.showArchived = historyFilter.dataset.historyView === "archived";
    renderHistory();
    $("#history-content [aria-pressed='true']")?.focus();
    return;
  }
  const archiveButton = event.target.closest("[data-archive-run]");
  if (archiveButton) {
    const id = archiveButton.dataset.archiveRun;
    const archived = archiveButton.dataset.archive === "true";
    if (state.archiving.has(id)) return;
    state.archiving.add(id);
    archiveButton.disabled = true;
    try {
      const result = await api(`/api/runs/${encodeURIComponent(id)}/archive`, {
        method: "POST", body: JSON.stringify({archived})
      });
      if (result.archived_run_ids.includes(id)) state.archivedRunIds.add(id);
      else state.archivedRunIds.delete(id);
      if (archived && state.currentRun?.id === id && !activeRun(state.currentRun)) {
        state.currentRun = null;
      }
      renderRun();
      if (!$("#view-samples").hidden) renderSamples();
      toast(archived ? "已从纵览删除，可在「已删除」恢复。" : "已恢复到纵览。");
    } catch (error) {
      toast(error.message);
    } finally {
      state.archiving.delete(id);
      renderHistory();
      if (location.hash === "#history") $("#history-content [aria-pressed='true']")?.focus({preventScroll:true});
    }
    return;
  }
  const tuning = event.target.closest("[data-open-pair-agent]");
  if (tuning) return go(workspaceRoute(tuning.dataset.openPairAgent));
  const choice = event.target.closest("[data-decide-rerun], [data-replay-rerun], [data-confirm-handoff], [data-review-decision], [data-remote-decision], [data-retry-reassessment]");
  if (choice) {
    const replay = !!choice.dataset.replayRerun;
    const handoff = !!choice.dataset.confirmHandoff;
    const disposition = !!choice.dataset.reviewDecision;
    const retry = choice.dataset.retryReassessment;
    const id = retry || choice.dataset.replayRerun || choice.dataset.confirmHandoff || choice.dataset.decideRerun || choice.dataset.reviewDecision || choice.dataset.remoteDecision;
    if (state.deciding.has(id)) return;
    state.deciding.add(id);
    state.runError = "";
    let showProgress = false;
    renderRun();
    if (retry) {
      choice.disabled = true;
      renderVisibleRerunAdvice();
    }
    try {
      const action = retry ? "retry-remote-reassessment" : choice.dataset.remoteDecision ? "decide-remote-rerun" :
        replay ? "replay-paired-rerun" : handoff ? "calculation-handoff" : disposition ? "review-decision" : "decide-paired-rerun";
      const updated = await api(`/api/runs/${encodeURIComponent(id)}/${action}`,
        {method:"POST", body:JSON.stringify(replay || handoff || retry ? {} : {accept:choice.dataset.accept === "true"})});
      if (replay) {
        state.runs = [updated, ...state.runs.filter(run => run.id !== updated.id)];
        state.currentRun = updated;
        go(`history/${updated.id}`);
      } else {
        const previous = state.runs.find(run => run.id === id);
        showProgress = updated.paired_rerun_accepted && activeRun(updated);
        state.runs = state.runs.map(run => run.id === id ? updated : run);
        if (state.currentRun?.id === id || (retry && !$("#view-workspace").hidden)) state.currentRun = updated;
        if (state.historyRunId === id) state.historyRun = updated;
        if (action === "decide-remote-rerun") openReturnedComparison(previous, updated);
      }
      renderHistory();
      if (!$("#view-samples").hidden) renderSamples();
      schedulePoll();
    } catch (error) {
      state.runError = error.message;
      toast(error.message);
    } finally {
      state.deciding.delete(id);
      renderRun();
      if (retry) {
        choice.disabled = false;
        renderVisibleRerunAdvice();
      }
      if (showProgress) {
        const panel = state.historyRunId === id ? $("#history-run-content") :
          !$("#view-workspace").hidden && $("#run-content").dataset.runId === id ? $("#run-content") : null;
        panel?.querySelector(".phase-progress")?.scrollIntoView({block:"nearest"});
      }
    }
    return;
  }
  const runButton = event.target.closest("[data-run]");
  if (runButton) {
    const id = runButton.dataset.run;
    if (runButton.closest("#view-history")) {
      history.pushState({cuttagRunParent: true}, "", "#history/" + id);
      showView(location.hash.slice(1));
      return;
    }
    state.currentRun = state.runs.find((run) => run.id === id);
    state.runError = "";
    if (!state.currentRun) return;
    go(workspaceRoute(state.currentRun.sample_id, state.currentRun.result_package));
    // Hash navigation reveals the target before scrolling on narrow screens.
    requestAnimationFrame(scrollToRun);
    if (state.currentRun?.mode === "pipeline") {
      try {
        const detail = await api(`/api/runs/${encodeURIComponent(id)}`);
        if (state.currentRun?.id === id) { state.currentRun = detail; renderRun(); }
      } catch (error) {
        if (state.currentRun?.id === id) { state.pollError = error.message; renderRun(); }
      }
    }
    return;
  }
  const cancel = event.target.closest("[data-cancel]");
  if (cancel) {
    const id = cancel.dataset.cancel;
    state.stopping.add(id);
    state.runError = "";
    renderRun();
    try {
      const updated = await api(`/api/runs/${encodeURIComponent(id)}/cancel`, { method: "POST", body: "{}" });
      state.runs = state.runs.map((run) => run.id === id ? updated : run);
      if (state.currentRun?.id === id) state.currentRun = updated;
      if (state.historyRunId === id) state.historyRun = updated;
      if (!activeRun(updated)) state.stopping.delete(id);
      toast("已请求停止任务"); schedulePoll();
    }
    catch (error) { state.runError = error.message; state.stopping.delete(id); }
    finally { renderRun(); renderHistory(); }
  }
  if (event.target.closest("[data-retry]")) load();
  if (event.target.closest("[data-test-model]")) testModel();
});

async function refreshModelSetup() {
  const [setup, samples] = await Promise.all([api("/api/health"), api("/api/samples")]);
  state.setup = setup;
  state.samples = samples.samples;
  const path = workspacePackagePath();
  if (path) await loadWorkspacePackage(path);
  renderMode(); renderSettings();
}

async function loadLocalVision(download = false) {
  const request = ++localVisionRequest;
  clearTimeout(localVisionTimer);
  const status = $("#local-vision-status"), message = $("#local-vision-message");
  const submit = $("#local-vision-download"), refresh = $("#local-vision-refresh");
  submit.disabled = refresh.disabled = true;
  try {
    const info = await api(download ? "/api/local-vision/download" : "/api/local-vision",
      download ? {method: "POST", body: "{}"} : undefined);
    if (request !== localVisionRequest) return;
    const downloading = info.phase === "downloading", ready = info.connection === "ready";
    status.textContent = ready ? "可图文复核" : downloading ? "正在下载" : info.connection === "missing" ?
      "等待下载" : "请打开 Ollama";
    submit.hidden = ready;
    submit.disabled = downloading || info.connection !== "missing";
    message.textContent = ready ? "返回样本，补充资料后点「保存并图文复核」。" : downloading ?
      "首次下载需要几分钟，保持 Ollama 和网络连接。" : info.error || "";
    if (downloading && !ready && !$("#view-settings").hidden) localVisionTimer = setTimeout(loadLocalVision, 2000);
  } catch (error) {
    if (request === localVisionRequest) message.textContent = error.message;
  } finally {
    if (request === localVisionRequest) refresh.disabled = false;
  }
}

$("#local-vision-refresh").onclick = () => loadLocalVision();
$("#local-vision-download").onclick = () => loadLocalVision(true);

async function testModel(key) {
  if (state.testingModel) return;
  state.testingModel = true;
  state.modelTestMessage = "正在用合成内容测试模型连接…";
  renderSettings();
  try {
    const response = await api(key ? "/api/model/configure" : "/api/model/test", {
      method:"POST", body:JSON.stringify(key ? {key} : {})
    });
    state.modelTestMessage = response.ok ? "合成测试通过，建议格式有效。" : response.error || "测试未通过，请核对密钥后重试。";
    await refreshModelSetup();
  } catch (error) { state.modelTestMessage = error.message; }
  finally { state.testingModel = false; renderSettings(); }
}

$("#team-model-form").onsubmit = event => {
  event.preventDefault();
  const input = $("#team-model-key"), key = input.value;
  input.value = "";
  if (key) testModel(key);
};
$("#refresh-model-config").onclick = () => refreshModelSetup().catch(error => {
  state.modelTestMessage=error.message; renderSettings();
});

$("#result-package-content").addEventListener("change", event => {
  const {id, value, dataset} = event.target;
  if (id === "result-package-select") go(`result-packages/${encodeURIComponent(value)}`);
  if (id === "result-package-target") go(`result-packages/${encodeURIComponent(dataset.package)}/${encodeURIComponent(value)}`);
});

document.addEventListener("keydown", (event) => {
  if (!event.target.matches("[data-sample-tab]") || !["ArrowLeft", "ArrowRight", "Home", "End"].includes(event.key)) return;
  event.preventDefault();
  const index = sampleTabs.indexOf(event.target.dataset.sampleTab);
  const tab = event.key === "Home" ? sampleTabs[0] : event.key === "End" ? sampleTabs.at(-1) :
    sampleTabs[(index + (event.key === "ArrowLeft" ? -1 : 1) + sampleTabs.length) % sampleTabs.length];
  setSampleTab(tab, true);
});

const viewableResults = ".table-wrap:not(.workspace-quick-table), .fragment-chart, .track-comparison-image, img.library-plot, img.result-plot, img.qc-plot";
const resultViewer = $("#result-viewer");
const viewerBody = $("#result-viewer-body");
const viewerDownload = $("#result-viewer-download");
const viewerTools = Array.from(resultViewer.querySelectorAll(".result-viewer-tools button"));
let inspection = null;
let viewerDrag = null;

function addResultInspectors(root) {
  if (!(root instanceof Element)) return;
  const panels = Array.from(root.querySelectorAll(viewableResults));
  if (root.matches(viewableResults)) panels.unshift(root);
  for (const panel of panels) {
    if (panel.closest(".inspectable")) continue;
    const content = panel.matches("img") ? panel : panel.querySelector("table, img, svg");
    if (!content) continue;
    const isTable = content.matches("table");
    const title = content.caption?.textContent || panel.closest("figure")?.querySelector("figcaption")?.textContent ||
      panel.closest("details")?.querySelector(":scope > summary")?.textContent ||
      panel.closest("section")?.querySelector("h2, h3")?.textContent || (isTable ? "数据表" : "结果图");
    const wrapper = document.createElement("div");
    wrapper.className = "inspectable";
    const toolbar = document.createElement("div");
    toolbar.className = "inspect-tools";
    const trigger = document.createElement("button");
    trigger.type = "button";
    trigger.className = "text-button";
    trigger.textContent = isTable ? "放大表格" : "放大查看";
    trigger.setAttribute("aria-label", `${trigger.textContent} · ${title}`);
    trigger.setAttribute("aria-haspopup", "dialog");
    trigger.addEventListener("click", () => openResultViewer(content, title, trigger));
    toolbar.append(trigger);
    panel.before(wrapper);
    wrapper.append(toolbar, panel);
    if (!isTable) content.addEventListener("click", () => openResultViewer(content, title, trigger));
  }
}

function viewerFit() {
  const { width, height } = inspection;
  return Math.min(4, Math.max(.01, Math.min((viewerBody.clientWidth - 26) / width, (viewerBody.clientHeight - 26) / height)));
}

function updateResultScale(value, fit = false) {
  const view = inspection;
  if (!view || (view.isFigure && !view.width)) return;
  const oldWidth = viewerBody.scrollWidth, oldHeight = viewerBody.scrollHeight;
  const centerX = (viewerBody.scrollLeft + viewerBody.clientWidth / 2) / oldWidth;
  const centerY = (viewerBody.scrollTop + viewerBody.clientHeight / 2) / oldHeight;
  view.fitting = fit;
  const minimum = view.isFigure ? Math.min(.1, viewerFit()) : .75;
  const maximum = view.isFigure ? 4 : 2;
  view.scale = fit && view.isFigure ? viewerFit() : Math.max(minimum, Math.min(maximum, value));
  if (view.isFigure) {
    view.content.style.width = `${view.width * view.scale}px`;
    view.content.style.height = `${view.height * view.scale}px`;
    viewerBody.classList.toggle("has-pan", viewerBody.scrollWidth > viewerBody.clientWidth || viewerBody.scrollHeight > viewerBody.clientHeight);
  } else {
    view.content.style.setProperty("--viewer-scale", view.scale);
  }
  viewerBody.scrollLeft = fit ? 0 : centerX * viewerBody.scrollWidth - viewerBody.clientWidth / 2;
  viewerBody.scrollTop = fit ? 0 : centerY * viewerBody.scrollHeight - viewerBody.clientHeight / 2;
  $("#result-viewer-scale").textContent = `${Math.round(view.scale * 100)}%`;
  resultViewer.querySelector('[data-viewer-action="out"]').disabled = view.scale <= minimum;
  resultViewer.querySelector('[data-viewer-action="in"]').disabled = view.scale >= maximum;
}

function openResultViewer(original, title, trigger) {
  if (resultViewer.open) return;
  const isImage = original.matches("img"), isFigure = !original.matches("table");
  const content = isImage ? new Image() : original.cloneNode(true);
  content.removeAttribute("id");
  const view = { trigger, isFigure, content, scale: 1, fitting: isFigure };
  inspection = view;
  viewerDrag = null;
  resultViewer.classList.toggle("is-table", !isFigure);
  viewerBody.className = "result-viewer-body";
  $("#result-viewer-title").textContent = title;
  $("#result-viewer-scale").textContent = isImage ? "—" : "100%";
  viewerTools.forEach(button => { button.disabled = isImage; });
  const fit = resultViewer.querySelector('[data-viewer-action="fit"]');
  fit.textContent = isFigure ? "适应窗口" : "重置大小";
  resultViewer.querySelector('[data-viewer-action="original"]').hidden = !isFigure;
  viewerDownload.hidden = !isImage;
  const container = document.createElement("div");
  container.className = isFigure ? "result-viewer-figure" : "result-viewer-table";
  container.append(content);
  viewerBody.replaceChildren(container);
  if (isImage) {
    content.alt = original.alt;
    content.draggable = false;
    const src = original.currentSrc || original.src;
    viewerDownload.href = src;
    const loaded = () => {
      if (inspection !== view || view.width || !content.naturalWidth) return;
      view.width = content.naturalWidth;
      view.height = content.naturalHeight;
      viewerTools.forEach(button => { button.disabled = false; });
      updateResultScale(1, true);
    };
    const failed = () => {
      if (inspection !== view) return;
      viewerBody.innerHTML = '<p class="field-help" role="status">图片暂时无法读取。</p>';
    };
    content.addEventListener("load", loaded, { once: true });
    content.addEventListener("error", failed, { once: true });
    resultViewer.showModal();
    content.src = src;
    if (content.complete && content.naturalWidth) loaded();
    return;
  }
  viewerDownload.removeAttribute("href");
  if (isFigure) {
    ({ width: view.width, height: view.height } = original.viewBox.baseVal);
  } else {
    const actions = Array.from(original.querySelectorAll("button"));
    content.querySelectorAll("button").forEach((button, index) => {
      button.addEventListener("click", event => {
        event.stopPropagation();
        resultViewer.close();
        if (actions[index].isConnected) actions[index].click();
        else toast("表格已有更新，请重新打开后再操作。");
      });
    });
  }
  resultViewer.showModal();
  updateResultScale(1, true);
}

function resultZoom(action) {
  if (!inspection) return;
  if (action === "close") return resultViewer.close();
  if (action === "fit" || action === "original") return updateResultScale(1, action === "fit");
  updateResultScale(inspection.scale * (action === "in" ? 1.25 : .8));
}

resultViewer.addEventListener("click", event => {
  const button = event.target.closest("button[data-viewer-action]");
  if (button) resultZoom(button.dataset.viewerAction);
});
resultViewer.addEventListener("keydown", event => {
  const action = { "+": "in", "=": "in", "-": "out", "0": "fit" }[event.key];
  if (!action || event.metaKey || event.ctrlKey || event.altKey) return;
  event.preventDefault();
  resultZoom(action);
});
resultViewer.addEventListener("close", () => {
  if (resultViewer.open) return;
  const trigger = inspection?.trigger;
  inspection = null;
  viewerDrag = null;
  viewerBody.replaceChildren();
  if (trigger?.isConnected && !trigger.closest("[hidden]")) trigger.focus({ preventScroll: true });
});
new ResizeObserver(() => {
  if (resultViewer.open && inspection?.isFigure) updateResultScale(inspection.scale, inspection.fitting);
}).observe(viewerBody);

viewerBody.addEventListener("pointerdown", event => {
  if (event.button !== 0 || event.pointerType === "touch" || !event.target.closest(".result-viewer-figure") ||
      !viewerBody.classList.contains("has-pan")) return;
  viewerDrag = { id: event.pointerId, x: event.clientX + viewerBody.scrollLeft, y: event.clientY + viewerBody.scrollTop };
  viewerBody.setPointerCapture(event.pointerId);
  viewerBody.classList.add("is-panning");
  event.preventDefault();
});
viewerBody.addEventListener("pointermove", event => {
  if (viewerDrag?.id !== event.pointerId) return;
  viewerBody.scrollLeft = viewerDrag.x - event.clientX;
  viewerBody.scrollTop = viewerDrag.y - event.clientY;
});
viewerBody.addEventListener("lostpointercapture", () => {
  viewerDrag = null;
  viewerBody.classList.remove("is-panning");
});

const workspaceDivider = $("#workspace-divider");
const workspaceLayout = workspaceDivider.parentElement;
const taskPanel = workspaceLayout.querySelector(".task-section");
const widenResults = $("#widen-results");
let dividerDrag = null;

function resizeWorkspace(width) {
  const minimum = 236, maximum = Math.max(minimum, Math.min(450, Math.floor(workspaceLayout.clientWidth * .42)));
  const size = Math.round(Math.max(minimum, Math.min(maximum, width)));
  workspaceLayout.style.setProperty("--task-width", `${size}px`);
  workspaceDivider.setAttribute("aria-valuemax", maximum);
  workspaceDivider.setAttribute("aria-valuenow", size);
  workspaceDivider.setAttribute("aria-valuetext", `任务栏 ${size} 像素`);
}

workspaceDivider.addEventListener("pointerdown", event => {
  if (event.button !== 0) return;
  dividerDrag = { id: event.pointerId, offset: event.clientX - taskPanel.offsetWidth };
  workspaceDivider.setPointerCapture(event.pointerId);
  workspaceDivider.classList.add("is-dragging");
  workspaceDivider.focus();
  event.preventDefault();
});
workspaceDivider.addEventListener("pointermove", event => {
  if (dividerDrag?.id === event.pointerId) resizeWorkspace(event.clientX - dividerDrag.offset);
});
workspaceDivider.addEventListener("lostpointercapture", () => {
  dividerDrag = null;
  workspaceDivider.classList.remove("is-dragging");
});
workspaceDivider.addEventListener("keydown", event => {
  const width = { ArrowLeft: taskPanel.offsetWidth - 16, ArrowRight: taskPanel.offsetWidth + 16, Home: 236, End: 450 }[event.key];
  if (width == null) return;
  event.preventDefault();
  resizeWorkspace(width);
});
widenResults.addEventListener("click", () => {
  const wide = workspaceLayout.classList.toggle("is-wide");
  widenResults.setAttribute("aria-pressed", String(wide));
  widenResults.textContent = wide ? "恢复布局" : "加宽结果";
});

const viewHost = $("#main-content");
new MutationObserver(records => {
  for (const record of records) {
    for (const node of record.addedNodes) if (viewHost.contains(node)) addResultInspectors(node);
  }
}).observe(viewHost, { childList: true, subtree: true });
addResultInspectors(viewHost);

window.addEventListener("hashchange", () => {
  if (resultViewer.open) resultViewer.close();
  showView(location.hash.slice(1));
});
document.querySelectorAll("[data-icon]").forEach((node) => { node.innerHTML = icon(node.dataset.icon); });
load();

function differenceArea(summary) {
  if (summary.public_study) return "public-study";
  return summary.synthetic ? "validation" : "differential";
}

const differenceLabels = {"public-study":"公开验收", validation:"模拟验收", differential:"分组与记录"};

function publicSources(study, summary) {
  const accession = id => `<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=${encodeURIComponent(id)}" target="_blank" rel="noopener">${escape(id)}</a>`;
  return `<p>${accession(study.series)} · ${escape(study.antibody)} · 作者登记每组两个生物学重复。${escape(study.batch_note)}</p>
    <details class="library-versions"><summary>核对样本与原始数据</summary>
    <ul>${study.samples.map(s=>`<li>${escape(s.side)} 组 · ${escape(s.title)} · ${accession(s.sample_id)} · <a href="https://www.ebi.ac.uk/ena/browser/view/${encodeURIComponent(s.run)}" target="_blank" rel="noopener">${escape(s.run)}</a> · ${count(s.pairs)} 个读对</li>`).join("")}</ul>
    <p>使用全部双端读对，核验 ENA 文件校验值与数量。各样本按统一口径独立找峰，合并区间后计数。</p>
    ${summary ? `<div class="table-wrap"><table aria-label="四个公开重复的片段数"><thead><tr><th>样本</th><th>有效片段</th><th>计入统一峰</th></tr></thead><tbody>
    ${study.samples.map((s,i)=>`<tr><th scope="row">${escape(s.sample_id)}</th><td>${count(summary.effective_fragments[i])}</td><td>${count(summary.counted_fragments[i])}</td></tr>`).join("")}</tbody></table></div>` : ""}</details>`;
}

function differenceTitle(summary) {
  if (summary.matched) return `${summary.target} · 配对 IgG · ${summary.groups[1]} 相对 ${summary.groups[0]}`;
  return summary.synthetic ? "合成数据 · 流程验收" :
    `${summary.target} · ${summary.groups[1]} 相对 ${summary.groups[0]}`;
}

function replicateSupport(s) {
  const qc=s.replicate_qc;
  if (!qc) return "";
  const within=qc.pairs.filter(p=>p.groups[0]===p.groups[1]);
  const between=qc.pairs.filter(p=>p.groups[0]!==p.groups[1]).map(p=>p.spearman).filter(Number.isFinite);
  const rho=x=>x==null?"无法估计":x.toFixed(3);
  return `<section class="library-section"><h3>同组重复一致性</h3>
    <div class="table-wrap"><table aria-label="独立重复一致性"><thead><tr><th>组别与重复</th><th>相关性</th><th>共同支持</th></tr></thead>
    <tbody>${within.map(p=>`<tr><th scope="row">${escape(p.groups[0])}<small class="table-secondary">${escape(p.samples.join(" · "))}</small></th><td>${rho(p.spearman)}</td><td>${p.either ? count(p.both)+" / "+count(p.either):"待补单样本峰"}</td></tr>`).join("")}</tbody></table></div>
    <p class="field-help">相关性按全部统一峰内的片段计数计算（Spearman）。${between.length ? `组间样本相关性为 ${rho(Math.min(...between))} 至 ${rho(Math.max(...between))}。` : ""}共同支持区间的分母是两份中至少一份找到峰的区间数，分子是两份都找到峰的区间数。</p>
    </section>`;
}

function differentialResult(record) {
  const s = record.summary;
  if (s.matched) return MatchedStudy.result(record);
  const url = name => `/api/differential/${encodeURIComponent(record.run_id)}/${encodeURIComponent(name)}`;
  const fdr = n => Number(n) === 0 ? "低于输出精度" : Number(n).toExponential(2);
  const link = (name, title) => `<a href="${url(name)}" download>${title}</a>`;
  const cards = s.groups.map((name, i) => {
    const side = i ? "B" : "A";
    const rows = s.preview[side];
    const table = rows.length ? `<div class="table-wrap"><table aria-label="${escape(name)} 的差异峰示例">
      <thead><tr><th>位置</th><th>邻近基因</th><th>log₂FC</th><th>FDR</th></tr></thead>
      <tbody>${rows.map(r => `<tr><td>${escape(r.chrom)}:${r.start+1}–${r.end}</td><td>${escape(r.gene)}</td><td>${r.log2FC.toFixed(2)}</td><td>${fdr(r.fdr)}</td></tr>`).join("")}</tbody></table></div>` : "";
    const analyses = [["motif","已知 Motif"],["go","GO 生物过程"]].map(([kind,title]) => {
      const stats = s.enrichment[kind+"_"+side];
      const explanation = stats.tested ? `检验 ${count(stats.tested)} 项，${count(stats.significant)} 项通过 FDR < 0.05。` : escape(stats.status);
      return `<h4>${title}</h4><p>${explanation} ${link(kind+"_"+side+".tsv","完整表")}</p>
        ${stats.top.length ? `<ul>${stats.top.map(x=>`<li>${escape(x.label)} · FDR ${fdr(x.fdr)}</li>`).join("")}</ul>` : ""}`;
    }).join("");
    return `<section class="difference-card"><h3>${escape(name)} 信号较高</h3><p><strong>${count(s.sides[side])}</strong> 个显著峰</p>${table}${analyses}</section>`;
  }).join("");
  return `<a class="text-button" href="#${differenceArea(s)}">← 返回${differenceLabels[differenceArea(s)]}</a>
    <h2>${escape(differenceTitle(s))}</h2>
    ${s.public_study ? publicSources(s.public_study,s) : ""}
    <p class="difference-note">${s.public_study ? "公开真实数据 · 两种细胞系的 H3K27ac 相对信号。院内分组与重复待核对。" : s.synthetic ? "这份记录使用 4 个模拟样本，供检查流程。正式样本等确认分组后提交。" : "设计已确认，结果待生信同学判读。"} Slurm ${escape(s.job_id)}。</p>
    <p>${record.samples.length} 份样本，共 ${count(s.consensus_peaks)} 个统一峰区间。其中 ${count(s.consensus_peaks - s.sides.untested)} 个可按 FDR 判定，<strong>${count(s.sides.A + s.sides.B)} 个达到显著差异</strong>（FDR &lt; 0.05）。其余 ${count(s.sides.untested)} 个无可用 FDR。log₂FC 按 ${escape(s.groups[1])} 相对 ${escape(s.groups[0])} 计算。</p>
    ${s.synthetic ? `<p>预设两侧各 60 个变化区域，分别找回 ${s.recovered.A} 和 ${s.recovered.B} 个。</p>` : ""}
    ${replicateSupport(s)}
    <div class="difference-cards">${cards}</div>
    <div class="library-files">${link("design.tsv","分组与独立编号")}${link("counts.tsv","原始计数矩阵")}${record.files.includes("normalized_counts.tsv") ? link("normalized_counts.tsv","归一化计数矩阵") : ""}${link("diff_peaks.tsv","差异峰全表")}${s.schema >= 2 ? link("significant_peaks.tsv","显著差异峰") : ""}${link("peak_genes.tsv","峰位置与邻近基因")}</div>
    <details class="log-preview"><summary>分析口径和全部文件</summary>
    <p>DESeq2 设计 ${escape(s.formula)}。HOMER 使用峰中心 200 bp，背景为有 FDR 且未达显著的区域。GO 采用有 FDR 区域的邻近基因作为候选背景，与词库取交集。</p>
    ${s.publication ? `<p>已归档 delivery/${escape(s.publication.archive)}<br>SHA-256 ${escape(s.publication.sha256)}</p>` : ""}
    <ul>${record.files.map(n=>`<li>${link(n,escape(n))}</li>`).join("")}</ul></details>`;
}

function differentialForm(data) {
  const targets = [...new Set(data.samples.map(s => s.target))].sort();
  const choices = targets.map(t => `<option value="${escape(t)}" ${t==="H3K4me1" ? "selected" : ""}>${escape(t)}</option>`).join("");
  const recordLink = rec => `<li><a href="#differential/${rec.run_id}">${escape(differenceTitle(rec.summary))} · Slurm ${escape(rec.summary.job_id)}</a></li>`;
  const records = data.results.filter(r => differenceArea(r.summary)==="differential").map(recordLink).join("");
  const runs = state.runs.filter(r => r.remote_comparison?.plan.stage === "differential" && differenceArea(r.remote_comparison.plan)==="differential" && activeRun(r));
  return `${records || runs.length ? `<section class="library-section"><h2>分析记录</h2>
    <ul>${runs.map(r=>`<li><a href="#history/${r.id}">${escape(r.name)} · 查看进度</a></li>`).join("")}${records}</ul></section>` : ""}
    <section class="library-section"><div class="library-section-heading"><h2>常规差异分析</h2>
    <a class="button primary" href="#differential/matched">配对 IgG 全流程</a></div>
    <p class="difference-note">下方常规分析使用无 IgG 的统一窄峰。需要按靶点生成配对峰、黑名单过滤和两种轨道时，请选「配对 IgG 全流程」。</p>
    <p>每组至少两份独立培养或取样的样本。请按实验记录填写原始编号。同一份文库的补测合并后计一份。使用登记的历史 BAM 或原交付。另算版本不会自动替换分组输入。</p>
    ${targets.length ? `<form id="difference-form">
      <div class="field"><label for="difference-target">靶点</label><select id="difference-target">${choices}</select></div>
      <div id="difference-rows"></div>
      <p id="difference-tally" role="status"></p>
      <button class="button secondary" id="difference-check" type="button">只检查分组</button>
      <p id="difference-check-result" role="status"></p>
      <label class="difference-confirm"><input type="checkbox" name="confirm" required>我已核对所选样本的组别、独立来源、实验条件和批次，并确认使用统一窄峰口径。</label>
      <button class="button primary" type="submit" disabled>确认并提交超算</button>
    </form>` : '<p>先同步样本交付包或在团队配置中登记历史 BAM。</p>'}</section>
    <p class="difference-error inline-error" role="alert"></p>`;
}

function publicForm(data) {
  const records=data.results.filter(r=>r.summary.public_study);
  const current=state.runs.find(r=>r.remote_comparison?.plan.public_study && activeRun(r));
  const result=r=>`<p><a href="#public-study/${escape(r.run_id)}">查看差异峰与富集 · Slurm ${escape(r.summary.job_id)}</a></p>`;
  const dataset=data.public_study || records[0]?.summary.public_study;
  if (!dataset) return '<p>请重启工作台加载公开数据来源。</p>';
  const groups=[...new Set(dataset.samples.map(x=>x.group))];
  return `<section class="library-section"><h2>公开验收 · ${escape(dataset.target)}</h2><h3>${escape(groups[1])} 相对 ${escape(groups[0])}</h3>
    ${publicSources(dataset)}
    ${records.length ? result(records[0])+historical(records,result) : ""}
    ${current ? `<p role="status" id="public-run-status" data-id="${escape(current.id)}">${escape(current.message)}</p><a href="#history/${escape(current.id)}">查看作业进度</a>` :
      data.configured && !records.length ? '<button class="button primary" id="difference-public">让 Agent 在超算验收</button>' : ""}
    ${data.configured ? "" : '<p>请按指南配置超算和 GO 词库，再连接并刷新同步。</p>'}
    </section><p role="alert" class="difference-error inline-error"></p>`;
}

function validationForm(data) {
  const demos = data.results.filter(r=>r.summary.synthetic);
  const recordLink = r=>`<li><a href="#validation/${r.run_id}">查看模拟结果 · Slurm ${escape(r.summary.job_id)}</a></li>`;
  return `<section class="library-section"><h2>模拟验收</h2><p>Agent 在超算生成 4 个模拟样本，检验计数、差异分析与富集。</p>
    ${demos.length ? `<ul>${recordLink(demos[0])}</ul>` : ""}
    ${demos.length > 1 ? `<details><summary>历史验收记录（${demos.length - 1}）</summary><ul>${demos.slice(1).map(recordLink).join("")}</ul></details>` : ""}
    <button class="button secondary" id="difference-demo">运行合成验收</button></section>
    <p role="alert" class="difference-error inline-error"></p>`;
}

function bindDifferential(catalog,node) {
  const form = node.querySelector("#difference-form");
  const labels = {group:"实验分组", biological_replicate:"独立来源编号", condition:"处理条件", batch:"批次", antibody:"抗体", protocol:"实验方案"};
  const selected = () => [...form.querySelectorAll("fieldset")].filter(node => node.querySelector("select").value);
  let checkVersion = 0;
  const update = event => {
    if (event?.target !== form.elements.confirm) {
      form.elements.confirm.checked=false;
      checkVersion++;
      $("#difference-check-result").textContent="";
    }
    const nodes=selected();
    const sources={A:new Set(), B:new Set()};
    for (const row of nodes) {
      const id = row.querySelector('[data-key="biological_replicate"]').value.trim().toLowerCase();
      if (id) sources[row.querySelector("select").value].add(id);
    }
    const duplicate = [...sources.A].some(id=>sources.B.has(id));
    const enough = sources.A.size>=2 && sources.B.size>=2 && !duplicate &&
      sources.A.size+sources.B.size===nodes.length;
    for (const node of form.querySelectorAll("fieldset")) {
      const included = nodes.includes(node);
      node.querySelector(".design-fields").hidden = !included;
      node.querySelectorAll("input").forEach(input => input.disabled = !included);
    }
    $("#difference-tally").textContent=["A","B"].map(side=>{
      const n=sources[side].size;
      return `${side} 组已填 ${n} 个不同来源` + (n<2 ? `，至少还差 ${2-n} 个` : "");
    }).join(" · ") + (duplicate ? " · 两组使用了相同来源" : "");
    form.querySelector('button[type="submit"]').disabled=!enough || !form.elements.confirm.checked;
  };
  const draw = () => {
    $("#difference-rows").innerHTML=catalog.filter(s => s.target === $("#difference-target").value).map(s => `
      <fieldset data-sid="${escape(s.sample_id)}"><legend>${escape(s.sample_id)}</legend>
       <div class="library-section-heading"><p>${escape(s.group)} · ${escape(s.condition)} · ${escape(s.protocol)}${s.duplicate_mode === "remove" ? " · 移除宿主重复" : s.duplicate_mode === "mark" ? " · 标记并保留重复" : ""}</p>
        <select aria-label="${escape(s.sample_id)} 的比较组"><option value="">不纳入</option><option value="A">A 组</option><option value="B">B 组</option></select></div>
       <div class="design-fields" hidden>${Object.entries(labels).map(([k,title]) => `<label>${title}<input required data-key="${k}" maxlength="160" value="${escape(s[k])}"></label>`).join("")}</div>
      </fieldset>`).join("");
    update();
  };
  const submit = async (payload,button) => {
    const message=node.querySelector(".difference-error");
    button.disabled=true;
    message.textContent="";
    try {
      const run=await api("/api/differential",{method:"POST",body:JSON.stringify(payload)});
      state.runs=[run,...state.runs.filter(item=>item.id!==run.id)];
      go("history/"+run.id);
      schedulePoll();
    } catch(error) {
      message.textContent=error.message;
      message.scrollIntoView({block:"nearest"});
      if (form) update();
    } finally { if(!form) button.disabled=false; }
  };
  const publicButton=node.querySelector("#difference-public");
  if(publicButton) publicButton.onclick=e=>submit({mode:"public"},e.currentTarget);
  if(node.querySelector("#difference-demo")) node.querySelector("#difference-demo").onclick=e=>submit({mode:"synthetic"},e.currentTarget);
  if(!form) return;
  draw();
  $("#difference-target").onchange=draw;
  form.oninput=update;
  const entries=()=>selected().map(node=>{
      const {sample_id, revision}=catalog.find(s=>s.sample_id===node.dataset.sid);
      const fields=Array.from(node.querySelectorAll("input"),el=>[el.dataset.key,el.value.trim()]);
      return {sample_id,revision,side:node.querySelector("select").value,...Object.fromEntries(fields)};
    });
  $("#difference-check").onclick=async()=>{
    const result=node.querySelector("#difference-check-result"), version=++checkVersion;
    result.textContent="正在检查…";
    try {
      await api("/api/differential/check",{method:"POST",body:JSON.stringify({samples:entries()})});
      if (version===checkVersion) result.textContent="✓ 分组检查通过。核对实验记录后，可确认并提交超算。";
    } catch(error) { if (version===checkVersion) result.textContent=error.message; }
  };
  form.onsubmit=e=>{
    e.preventDefault();
    if(!form.elements.confirm.checked) return;
    submit({mode:"confirmed",confirmed:true,samples:entries()},form.querySelector('button[type="submit"]'));
  };
}

async function loadDifferential(runId,area="differential") {
  const node=$(area==="differential"?"#difference-content":"#validation-panel");
  const request=Symbol();
  state.differentialLoad=request;
  node.textContent="正在读取分组与结果…";
  try {
    const data=await api("/api/differential");
    if(request!==state.differentialLoad) return;
    if(area==="differential" && runId==="matched") {
      if (!data.matched) { node.textContent="尚未配置超算差异分析。请使用完整团队包或检查接入设置。"; return; }
      MatchedStudy.mount(node,data.matched);
    } else if(runId){
      const record=data.results.find(r=>r.run_id===runId);
      if(!record) throw new Error("当前连接下尚未登记此结果，请刷新同步。");
      if (differenceArea(record.summary)!==area) return location.replace("#"+differenceArea(record.summary)+"/"+runId);
      node.innerHTML=differentialResult(record);
    } else if(data.configured || area==="public-study") {
      node.innerHTML=area==="public-study" ? publicForm(data) : area==="validation" ? validationForm(data) : differentialForm(data);
      bindDifferential(data.samples,node);
    } else node.textContent="请按部署指南登记超算 R 环境和 GO 词库。";
  } catch(error){ if(request===state.differentialLoad) node.textContent=error.message; }
}

// IGV lives in a same-origin frame so its own toolbars can use inline styling.
const trackFrame = $("#track-comparison");
window.addEventListener("message", event => {
  if (event.origin !== location.origin || event.source !== trackFrame.contentWindow) return;
  const height = event.data?.trackHeight;
  if (Number.isFinite(height)) trackFrame.height = Math.min(16000, Math.max(480, Math.ceil(height) + 8));
});
$("#track-fullscreen").onclick = async () => {
  const view = $("#view-tracks");
  if (document.fullscreenElement) return document.exitFullscreen();
  try { await view.requestFullscreen(); }
  catch { view.classList.toggle("track-expanded"); updateTrackFullscreen(); }
};
function updateTrackFullscreen() {
  $("#track-fullscreen").textContent = document.fullscreenElement || $("#view-tracks").classList.contains("track-expanded") ? "退出宽屏" : "宽屏查看";
  trackFrame.contentWindow.postMessage("track-visible", location.origin);
}
document.addEventListener("fullscreenchange", updateTrackFullscreen);
