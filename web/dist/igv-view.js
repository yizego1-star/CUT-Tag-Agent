import igv from "/vendor/igv-3.8.9.esm.min.js";

const status = document.querySelector("#igv-status");
const query = new URLSearchParams(location.search);
const runId = query.get("run"), packageId = query.get("package"), sampleId = query.get("sample");

// IGV owns a shadow tree. Style its controls here without changing the vendored library.
// The default resize keeps bp/pixel constant, which loses part of the requested locus.
function fitBrowser(browser, initial, changed = () => {}) {
  const host = document.querySelector("#igv-browser");
  const style = document.createElement("style");
  style.textContent = `
    .igv-roi-region { outline: 1.5px solid #d33041; outline-offset: -1px; }
    :host(.compact-igv) .igv-navbar { height:auto; flex-wrap:wrap; justify-content:center; gap:0 10px; padding-inline:3px; }
    :host(.compact-igv) .igv-navbar .igv-navbar-left-container { flex:1; min-width:min(300px,100%); }
    :host(.compact-igv) .igv-navbar .igv-navbar-genomic-location { flex:1; min-width:0; }
    :host(.compact-igv) .igv-navbar .igv-navbar-genomic-location .igv-chromosome-select-widget-container { width:72px; }
    :host(.compact-igv) .igv-navbar .igv-navbar-genomic-location .igv-chromosome-select-widget-container select { width:100%; }
    :host(.compact-igv) .igv-navbar .igv-navbar-genomic-location .igv-locus-size-group { flex:1; min-width:0; margin-left:2px; }
    :host(.compact-igv) .igv-navbar .igv-locus-size-group .igv-search-container { flex:1; min-width:0; width:auto; }
    :host(.compact-igv) .igv-navbar .igv-locus-size-group .igv-search-container input.igv-search-input { flex:1; min-width:0; width:100%; }
    :host(.compact-igv) .igv-navbar .igv-navbar-right-container { max-width:100%; height:auto; flex-wrap:wrap; }
    :host(.phone-igv) .igv-navbar .igv-logo, :host(.phone-igv) .igv-navbar .igv-current-genome,
    :host(.phone-igv) .igv-navbar .igv-windowsize-panel-container { display:none; }
    :host(.phone-igv) .igv-navbar .igv-navbar-toggle-button-container { display:none; }
  `;
  host.shadowRoot?.append(style);
  let width = host.clientWidth, locus = initial, resizing = false, timer = 0, disposed = false;
  const layout = size => {
    host.classList.toggle("compact-igv", size < 1070);
    host.classList.toggle("phone-igv", size < 550);
  };
  layout(width);
  browser.on("locuschange", frames => {
    if (disposed || resizing || !host.clientWidth || host.clientWidth !== width) return;
    locus = frames.length === 1 ? frames[0].getLocusString() : null;
    changed(frames);
  });
  const observer = new ResizeObserver(() => {
    const next = host.clientWidth;
    if (disposed || next === width) return;
    width = next;
    resizing = true;
    clearTimeout(timer);
    if (!next) return;
    layout(next);
    timer = setTimeout(async () => {
      try {
        if (locus && !disposed && width === host.clientWidth) await browser.search(locus);
      } catch {
        if (!disposed) {
          status.hidden = false;
          status.textContent = "窗口已调整，请重新定位当前区域。";
        }
      } finally {
        if (!disposed && next === width) resizing = false;
      }
    }, 120);
  });
  observer.observe(host);
  return () => {
    disposed = true;
    clearTimeout(timer);
    observer.disconnect();
  };
}

function rerunTracks(tracks) {
  const before = tracks.find(track => track.url.endsWith("/files/with-igg.bed"));
  const after = tracks.find(track => track.url.endsWith("/files/rerun.bed"));
  if (!before || !after) throw new Error("两轮候选峰暂不可用");
  return [...tracks.filter(track => track.format === "bigwig"),
    {...before, name: "重跑前候选峰", color: "#738095"},
    {...after, name: "重跑后候选峰", color: "#c97526"}];
}

function showRules(tracks) {
  const box = document.querySelector("#peak-rules");
  const list = document.querySelector("#peak-rule-list");
  list.replaceChildren();
  for (const track of tracks.filter(t => t.rule)) {
    const row = document.createElement("li");
    const rule = track.rule;
    const broad = rule.peak_mode === "broad";
    const mode = broad ? "宽峰" : rule.peak_mode === "narrow" ? "窄峰" : "峰型未登记";
    const parts = [track.name, rule.caller, rule.tool_version?.replace(/^macs3\s+/i, ""), rule.input, mode,
      rule.qvalue ? (broad ? "强信号 " : "") + "q ≤ " + Number(rule.qvalue) : "q 阈值未登记",
      broad && (rule.broad_cutoff ? "弱信号 q ≤ " + Number(rule.broad_cutoff) : "弱信号阈值未登记"),
      rule.control ? "对照 " + rule.control : "未使用 IgG 对照",
      rule.blacklist_applied === true ? "已过滤 hg38 黑名单" : rule.blacklist_applied === false ? "未过滤 hg38 黑名单" : ""];
    row.textContent = parts.filter(Boolean).join(" · ");
    list.append(row);
  }
  if (!list.childElementCount) {
    const row = document.createElement("li");
    row.textContent = "当前仅展示信号或缺少峰表参数。不能从轨道高度推断找峰阈值。";
    list.append(row);
  }
  box.hidden = false;
}

async function loadBrowser() {
  if (query.get("compare") === "1") {
    const {startComparison} = await import("/igv-compare.js");
    return startComparison(igv, query, showRules, fitBrowser);
  }
  const packageRerun = packageId && sampleId && query.get("comparison") === "rerun";
  const path = packageId && sampleId ? `/api/result-packages/${encodeURIComponent(packageId)}/${encodeURIComponent(sampleId)}/igv-view${packageRerun ? "?comparison=rerun" : ""}` :
    `/api/runs/${encodeURIComponent(runId)}/igv-view`;
  const response = await fetch(path);
  if (!response.ok) throw new Error((await response.json()).error || "IGV 轨道数据暂不可用");
  const {loci, tracks, reference, comparison, groups, peak_examples: examples = []} = await response.json();
  const region = Number(new URLSearchParams(location.search).get('region'));
  const visibleTracks = packageRerun ? rerunTracks(tracks) : tracks;
  showRules(visibleTracks);
  const guide = document.querySelector("#igv-guide");
  if (groups?.length === 2) {
    document.querySelector("#igv-browser").classList.add("paired-tracks");
    guide.textContent = `蓝色为 ${groups[0]}，绿色为 ${groups[1]}。两条信号使用相同纵轴，各自下方是候选峰。`;
    guide.hidden = false;
  } else if (comparison) {
    const signals = visibleTracks.filter(track => track.format === "bigwig");
    const signalGuide = signals.length === 2 ? "上面蓝色是目标信号，绿色是 IgG 背景。" : "";
    guide.textContent = signalGuide + (comparison === "rerun"
      ? "看下方两行的中央位置。灰条是重跑前的峰，橙条是重跑后的峰。"
      : "灰条是无 IgG 对照时找到的峰，橙条是加入 IgG 对照后找到的峰。");
    guide.hidden = false;
  }
  const signal = {type:"wig", height:55, autoscaleGroup:"coverage", min:0};
  const peaks = {type:"annotation", height:34, displayMode:"COLLAPSED", indexed:false};
  const initial = loci[region] || loci[0] || "chr1:1000000-1010000";
  const browser = await igv.createBrowser(document.querySelector("#igv-browser"), {
    loadDefaultGenomes:false, search:false, showSequence:false,
    reference:reference || {id:"hg38", name:"Human GRCh38/hg38", format:"chromsizes", url:"/api/igv/hg38.chrom.sizes"},
    locus:initial,
    showIdeogram:false,
    showSVGButton:true,
    tracks:visibleTracks.map(track => ({...(track.format === "bigwig" ? signal : peaks), ...track})),
  });
  fitBrowser(browser, initial);
  const regions = document.querySelector("#igv-loci");
  const labels = comparison === "rerun"
    ? {added:"看新增峰", lost:"看重跑后消失的峰", same:"看两轮相同的峰", changed:"看边界变化"}
    : {added:"看仅带 IgG 时找到的峰", lost:"看仅无 IgG 时找到的峰", same:"看两种方法相同的峰", changed:"看边界变化"};
  for (const {kind, locus} of examples.length ? examples : loci.map(locus => ({locus}))) {
    const button = document.createElement("button");
    button.type = "button";
    button.textContent = labels[kind] || locus;
    button.title = locus;
    button.addEventListener("click", () => browser.search(locus));
    regions.append(button);
  }
  regions.hidden = !loci.length;
  status.hidden = true;
}

loadBrowser().catch(error => {
  status.textContent = packageId ? `结果包轨道加载失败。${error.message}` : `轨道加载失败。可使用 IGV Desktop 会话查看。 ${error.message}`;
  const retry = document.createElement("button");
  retry.type = "button";
  retry.textContent = "重新加载轨道";
  retry.addEventListener("click", () => location.reload());
  status.append(" ", retry);
});
