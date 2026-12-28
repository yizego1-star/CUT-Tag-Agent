const $ = selector => document.querySelector(selector);
const colors = ["#265acf", "#d53d47", "#13864f", "#7a4db6", "#e67b19", "#0083a3", "#b0397e", "#5d6777"];

function element(tag, text, attrs = {}) {
  const node = document.createElement(tag);
  if (text) node.textContent = text;
  for (const [key, val] of Object.entries(attrs)) node.setAttribute(key, val);
  return node;
}
function action(label, onClick, title = label) {
  const button = element("button", label, {type: "button", title, "aria-label": title});
  button.onclick = onClick;
  return button;
}

async function fetchTracks(body) {
  const response = await fetch("/api/library/tracks", body ? {
    method: "POST", headers: {"Content-Type": "application/json"}, body: JSON.stringify(body)
  } : {});
  const result = await response.json();
  if (!response.ok) throw new Error(result.error || "轨道列表暂不可用。");
  return result;
}

function highlightRegions(text, locus) {
  if (!text.trim()) return [];
  const [, chrom, left, right] = /^(.+):(\d+)-(\d+)$/.exec(locus);
  const lines = text.trim().split(/\n+/);
  if (lines.length > 12) throw new Error("每次最多标注 12 个关注区间。");
  const features = lines.map((line, i) => {
    const match = /^([A-Za-z0-9_.-]+):(\d+|\d{1,3}(?:,\d{3})+)-(\d+|\d{1,3}(?:,\d{3})+)$/.exec(line.trim());
    const start = Number(match?.[2].replaceAll(",", "")), end = Number(match?.[3].replaceAll(",", ""));
    if (!match || ![chrom,chrom.replace(/^chr/, "")].includes(match[1]) || start < +left || end > +right || start > end) {
      throw new Error("第 " + (i+1) + " 个关注区间需要完整落在当前位点 " + locus + " 内。");
    }
    return {chr: chrom, start: start-1, end, name: "关注区间 " + (i+1)};
  });
  return [{name: "关注区间", features, color: "rgba(210,38,51,0.12)"}];
}

function trackDetails(row) {
  return [row.role === "igg" ? "IgG" : row.target, row.batch, row.normalization, row.matched_branch,
    {broad:"宽峰",narrow:"窄峰"}[row.matched_mode],
    row.bin_bp && row.bin_bp + " bp", {mark:"标记重复", remove:"移除宿主重复"}[row.duplicate_mode],
    row.reference, row.synthetic && "合成演示"].filter(Boolean).join(" · ");
}

export async function startComparison(igv, params, showRules, fitBrowser) {
  const form = $("#compare-form"), picker = $("#track-picker"), locus = $("#track-locus");
  const selected = [], choices = $("#track-choices"), selection = $("#selected-tracks"), error = $("#track-error");
  const presets = $("#track-presets"), status = $("#igv-status"), submit = $("#track-draw");
  let catalog, browser, dispose, busy = false, dirty = false, pendingTrack, loading = false;
  const versions = new Map();
  const frameSize = () => {
    if (window.parent !== window) parent.postMessage({trackHeight: document.body.getBoundingClientRect().height}, location.origin);
  };
  new ResizeObserver(frameSize).observe(document.body);
  window.addEventListener("message", event => {
    if (event.source !== window.parent || event.origin !== location.origin) return;
    if (event.data === "track-visible") frameSize();
    const add = event.data?.addTrack;
    if (typeof add?.package === "string" && (typeof add.sample === "string" || typeof add.mode === "string")) {
      if (busy || loading) pendingTrack = add;
      else refresh(add);
    }
  });
  document.body.classList.add("multi-igv");
  document.title = "多样本 IGV 比较";
  form.hidden = false;

  function markDirty() {
    error.textContent = "";
    if (browser) {
      dirty = true;
      $("#track-exports").hidden = true;
      $("#track-title").textContent = "";
      error.textContent = "选择已变化。点击「更新轨道」刷新下方图像。";
    }
  }
  function updateSelection() {
    markDirty();
    render();
  }
  function add(row) {
    const used = selected.map(item => item.color);
    const name = row.matched_branch ? row.label + " · " + row.matched_branch : row.sample;
    selected.push({row, name, color: colors.find(c => !used.includes(c)) || colors[selected.length % colors.length]});
  }
  function list() {
    const search = $("#track-search").value.trim().toLowerCase();
    const groups = new Map();
    for (const row of catalog.tracks) {
      const key = row.sample;
      if (!groups.has(key)) groups.set(key, []);
      groups.get(key).push(row);
    }
    choices.replaceChildren();
    for (const [sample, rows] of groups) {
      if (search && !rows.some(r => [r.sample, r.owner, r.label, r.package, trackDetails(r)].join(" ").toLowerCase().includes(search))) continue;
      const index = selected.findIndex(item => item.row.sample === sample);
      const current = selected[index]?.row || rows.find(r => r.id === versions.get(sample)) ||
        rows.find(r => !selected.length || selected[0].row.fingerprint === r.fingerprint) || rows[0];
      const container = element("div", "", {class:"track-option"});
      const label = element("label");
      const input = element("input", "", {type:"checkbox", "aria-label":sample});
      input.checked = index >= 0;
      const desc = element("span");
      desc.append(element("strong",sample), element("small", trackDetails(current)));
      label.append(input, desc);
      container.append(label);
      const version = element("select", "", {"aria-label": sample + " 的交付版本"});
      for (const row of rows) {
        const source = row.role === "igg" ? "配对 " + row.owner : row.matched_mode ?
          "配对 IgG · " + (row.matched_mode === "broad" ? "宽峰" : "窄峰") : row.comparison ? "双样本比较" : "原始交付";
        const versionLabel = row.job ? "Slurm " + row.job : row.package.slice(-12);
        const option = new Option(source + " · " + versionLabel + " · " + row.normalization, row.id);
        option.disabled = selected.some(item => item.row.sample !== sample && item.row.fingerprint !== row.fingerprint);
        option.selected = row.id === current.id;
        version.add(option);
      }
      if (rows.length > 1) container.append(version);
      const check = () => {
        const choice = rows.find(r => r.id === version.value);
        const conflict = selected.some(item => item.row.sample !== sample && item.row.fingerprint !== choice.fingerprint);
        input.disabled = busy || index < 0 && (selected.length >= catalog.limit || conflict);
        label.title = conflict ? "参考基因组或染色体长度不同" : "";
        desc.lastChild.textContent = trackDetails(choice) + (conflict ? " · 参考不符" : "");
        return choice;
      };
      check();
      input.onchange = () => {
        if (input.checked) add(check());
        else selected.splice(index, 1);
        updateSelection();
      };
      version.onchange = () => {
        const row = check();
        versions.set(sample, row.id);
        if (index >= 0) {
          selected[index].row = row;
          updateSelection();
        }
      };
      choices.append(container);
    }
    if (!choices.childElementCount) choices.append(element("p", catalog.tracks.length ? "没有匹配的轨道。" :
      "还没有可用的 BigWig。请在「导入计算结果」同步交付。", {class:"muted"}));
  }
  function render() {
    list();
    selection.replaceChildren();
    selected.forEach((item, index) => {
      const line = element("div", "", {class:"selected-row"});
      const color = element("input", "", {type:"color", value:item.color, "aria-label":item.row.sample+" 颜色"});
      const name = element("input", "", {type:"text", maxlength:"50", "aria-label":item.row.sample+" 显示名", title:item.row.sample});
      name.value = item.name;
      color.oninput = () => { item.color=color.value; markDirty(); };
      name.oninput = () => { item.name=name.value; markDirty(); };
      const move = delta => {
        selected.splice(index+delta, 0, ...selected.splice(index, 1));
        updateSelection();
        selection.children[index+delta].querySelector('input[type="text"]').focus();
      };
      const up = action("↑", () => move(-1), "上移 " + item.row.sample);
      const down = action("↓", () => move(1), "下移 " + item.row.sample);
      up.disabled = !index;
      down.disabled = index === selected.length-1;
      line.append(color, name, up, down, action("×", () => { selected.splice(index,1); updateSelection(); }, "移除 " + item.row.sample));
      selection.append(line);
    });
    if (!selected.length) selection.append(element("p","请勾选至少两条信号轨道。可同时选择不同靶点。",{class:"empty-prompt"}));
    $("#track-count").textContent = "已选 " + selected.length + " 条";
    $("#track-clear").disabled = !selected.length;
    submit.disabled = busy || selected.length < 2;
    const first = selected[0]?.row || catalog.tracks[0];
    const hg = first?.hg38;
    if (first && (!locus.value || locus.dataset.reference !== first.fingerprint)) {
      locus.value = hg ? catalog.presets.RARB : first.locus;
      locus.dataset.reference = first.fingerprint;
    }
    presets.replaceChildren();
    for (const [name, location] of Object.entries(hg ? catalog.presets : first ? {"示例位点":first.locus} : {})) {
      const button = action(name, () => { locus.value = location; markDirty(); locus.focus(); }, name + " 观察窗口");
      button.title = location;
      presets.append(button);
    }
    $("#track-genes-label").hidden = !hg;
    const position = $("#track-gene-position"), prior = position.value;
    position.replaceChildren(new Option("放在底部", "last"), new Option("放在顶部", "0"));
    for (let i=1; i<selected.length; i++) position.add(new Option("第 " + i + " 条信号后", i));
    if ([...position.options].some(option => option.value === prior)) position.value = prior;
    if (hg) presets.prepend(element("span","观察窗口"));
    $("#track-options").hidden = !first;
  }
  function nextTrack() {
    if (pendingTrack && !busy && !loading) {
      const item = pendingTrack;
      pendingTrack = null;
      refresh(item);
    }
  }
  async function refresh(requested = null) {
    const refreshButton = $("#track-refresh");
    loading = true;
    refreshButton.disabled = true;
    submit.disabled = true;
    status.hidden = false;
    status.textContent = "正在核对本机索引…";
    try {
      catalog = await fetchTracks();
      const kept = [];
      for (const item of selected) {
        const row = catalog.tracks.find(r => r.id === item.row.id);
        if (row) kept.push({...item, row});
      }
      if (selected.length !== kept.length) catalog.errors.push("部分已选轨道不可用，已从选择中移除。");
      selected.splice(0, selected.length, ...kept);
      if (requested?.mode) {
        const rows = catalog.tracks.filter(r => r.package === requested.package &&
          r.matched_mode === requested.mode && r.study_branch === "filtered" &&
          r.role === "target" && r.normalization === requested.scale);
        if (rows.length < 2 || rows.length > catalog.limit) {
          catalog.errors.push("本次配对交付的目标轨道不齐，请重新同步并核对任务。");
        } else {
          picker.open = true;
          $("#track-search").value = requested.package;
          $("#track-peaks").value = "controlled";
          $("#track-scale").value = "target";
          $("#track-ranges").value = "";
          selected.splice(0);
          for (const row of rows.sort((x,y)=>x.study_order.localeCompare(y.study_order))) {
            add(row);
            const group = row.study_group.replace(/[<>]/g,"");
            const title = group + " · " + row.label;
            selected[selected.length-1].name = title.length <= 50 ? title : row.label;
          }
        }
      } else if (requested) {
        picker.open = true;
        $("#track-search").value = "";
        const row = catalog.tracks.find(r => r.package === requested.package && r.sample === requested.sample);
        const existing = selected.find(item => item.row.sample === requested.sample);
        if (!row) catalog.errors.push("这份交付没有可用的信号轨道。");
        else if (selected.some(item => item !== existing && item.row.fingerprint !== row.fingerprint)) {
          catalog.errors.push("所选样本与已有轨道的参考不同，未加入。");
        } else if (existing) existing.row = row;
        else if (selected.length >= catalog.limit) catalog.errors.push("已达本次比较的轨道上限。");
        else add(row);
      }
      $("#track-notes").textContent = catalog.errors.join(" ");
      updateSelection();
    } catch (e) { error.textContent = e.message; }
    finally {
      refreshButton.disabled = loading = false;
      submit.disabled = selected.length < 2;
      status.hidden = true;
      nextTrack();
    }
  }

  $("#track-refresh").onclick = () => refresh();
  $("#track-clear").onclick = () => { selected.splice(0); updateSelection(); };
  $("#track-search").oninput = () => { if (catalog) list(); };
  $("#track-options").addEventListener("input", markDirty);
  $("#track-genes").onchange = event => {
    $("#track-gene-position").disabled = $("#track-gene-set").disabled = !event.target.checked;
  };
  for (const format of ["png","svg"]) {
    $("#track-" + format).onclick = async () => {
      if (!browser || dirty) return;
      try { await downloadComparison(browser,format); }
      catch (e) { error.textContent = e.message; }
    };
  }
  form.onsubmit = async event => {
    event.preventDefault();
    if (busy || loading || selected.length < 2) return;
    error.textContent = "";
    if (selected.some(item => !item.name.trim() || /[<>]/.test(item.name))) {
      picker.open = true;
      error.textContent = "请填写显示名，避开尖括号。";
      return;
    }
    const chosen = selected.map(item => ({...item, name:item.name.trim()}));
    busy = true;
    picker.inert = true;
    $("#track-options").disabled = true;
    status.hidden = false;
    status.textContent = "正在对齐参考和位点…";
    try {
      const view = await fetchTracks({ids:chosen.map(item => item.row.id), locus:locus.value.trim(),
        scale:$("#track-scale").value, peaks:$("#track-peaks").value, genes:$("#track-genes").checked,
        annotation:$("#track-gene-set").value});
      const roi = highlightRegions($("#track-ranges").value, view.loci[0]);
      const tracks = view.tracks.map((track, i) => {
        const item = chosen[track.index];
        const signal = track.format === "bigwig";
        const mode = {broad:"宽",narrow:"窄"}[item.row.matched_mode] || "";
        const name = signal ? item.name + " · " + (track.normalization || "单位待核") :
          item.name + " · " + track.name + mode + "峰";
        return {...track, order:i+1, name, color:item.color, ...(signal ? {
          type:"wig", height:66, min:0, autoscale:true
        } : {type:"annotation", height:28, displayMode:"COLLAPSED", indexed:false})};
      });
      if (view.genes) {
        const all = $("#track-gene-set").value === "all";
        const url = "/api/library/hg38-refseq-" + (all ? "all" : "select") + ".bed.gz";
        const slot = $("#track-gene-position").value;
        const insert = tracks.findIndex(track => track.index === Number(slot));
        tracks.splice(insert < 0 ? tracks.length : insert, 0, {
          name:"RefSeq " + (all ? "All" : "Select") + " · hg38", format:"bed", type:"annotation", url,
          ...(all ? {indexed:true, indexURL:url+".tbi"} : {indexed:false}), height:90,
          searchable:true, color:"#354b78", displayMode:all ? "COLLAPSED" : "EXPANDED", visibilityWindow:5000000
        });
        tracks.forEach((track, i) => { track.order = i + 1; });
      }
      const root = $("#igv-browser");
      dispose?.();
      if (browser) igv.removeBrowser(browser);
      browser = null;
      root.replaceChildren();
      $("#track-exports").hidden = $("#peak-rules").hidden = true;
      $("#track-key").replaceChildren();
      $("#track-warnings").textContent = "";
      status.textContent = "正在读取所选区间的信号…";
      picker.open = false;
      browser = await igv.createBrowser(root, {reference:view.reference, locus:view.loci[0], tracks, roi,
        loadDefaultGenomes:false, search:false, showIdeogram:false, showSVGButton:false, showSequence:false,
        showTrackLabels:true, showCursorGuide:true, showAllChromosomes:false});
      const loaded = browser.trackViews.filter(v => v.track.type === "wig");
      if (loaded.length !== chosen.length) throw new Error("部分信号加载失败，请检查 SSH 连接和交付版本。");
      showRules(tracks.some(track => track.rule) ? tracks : chosen.flatMap(item =>
        Object.values(item.row.peaks).map(rule => ({name:item.name + "（未叠加）",rule}))));
      const prefix = (view.synthetic ? "合成演示 · " : "") + view.reference.name + " · ";
      $("#track-title").textContent = prefix + view.loci[0];
      dispose = fitBrowser(browser, view.loci[0], frames => {
        const frame = frames[0];
        if (!frame) return;
        const location = frame.getLocusString();
        $("#track-title").textContent = prefix + location;
        if (!dirty && frames.length === 1 && location.includes(":")) locus.value = location.replaceAll(",", "");
      });
      for (const track of view.tracks.filter(t => t.format === "bigwig")) {
        const item = chosen[track.index], tag = element("span");
        tag.style.borderColor = item.color;
        tag.textContent = track.autoscaleGroup + " · " + item.name + " · " + (track.normalization || "单位待核") +
          (track.bin_bp ? " " + track.bin_bp + " bp" : "");
        tag.title = item.row.sample + " · " + item.row.package;
        $("#track-key").append(tag);
      }
      $("#track-warnings").textContent = view.warnings.join(" ");
      $("#track-exports").hidden = false;
      dirty = false;
      submit.textContent = "更新轨道";
    } catch (e) {
      error.textContent = e.message || "加载失败，请核对轨道。";
      if (browser && $("#track-exports").hidden) { dispose?.(); igv.removeBrowser(browser); browser = null; }
    } finally {
      busy = false;
      status.hidden = true;
      picker.inert = false;
      $("#track-options").disabled = false;
      frameSize();
      nextTrack();
    }
  };
  await refresh(params.has("package") ? {package:params.get("package"), sample:params.get("sample"),
    mode:params.get("mode"), scale:params.get("scale")} : null);
}

// IGV 3.8.9 exports track canvases, but omits the HTML region overlays. Capture the
// current geometry, move labels off the data, and include the actual displayed locus.
async function downloadComparison(browser, format) {
  const xml = new DOMParser().parseFromString(browser.toSVG(), "image/svg+xml");
  const svg = xml.documentElement, group = svg.querySelector("#root-group");
  if (!group) throw new Error("图像暂时无法导出，请等轨道载入完成再试。");
  const nodes = Array.from(group.children);
  const width = Number(svg.getAttribute("width")), height = Number(svg.getAttribute("height"));
  const labels = nodes.filter(node => node.getAttribute("clip-path")?.includes("_track_label_guid_"));
  const measure = document.createElement("canvas").getContext("2d");
  measure.font = "bold 14px sans-serif";
  const margin = Math.ceil(Math.max(100, ...labels.map(node => measure.measureText(node.textContent).width)) + 16);
  function draw(parent, tag, attrs, text) {
    const child = xml.createElementNS(svg.namespaceURI, tag);
    for (const [key,val] of Object.entries(attrs)) child.setAttribute(key, val);
    if (text) child.textContent = text;
    parent.append(child);
  }
  const totalWidth = width + margin + 10, totalHeight = height + 56;
  svg.setAttribute("height", totalHeight);
  svg.setAttribute("width", totalWidth);
  svg.setAttribute("viewBox", [0,0,totalWidth,totalHeight].join(" "));
  const paper = xml.createElementNS(svg.namespaceURI, "rect");
  paper.setAttribute("width", totalWidth);
  paper.setAttribute("height", totalHeight);
  paper.setAttribute("fill", "#ffffff");
  svg.insertBefore(paper, group);
  group.setAttribute("transform", "translate(" + margin + ",40)");
  draw(svg, "text", {x:18, y:30, fill:"#19364a", "font-family":"sans-serif", "font-size":16, "font-weight":600},
    $("#track-title").textContent);
  for (const label of labels) {
    const previous = label.previousElementSibling;
    const match = /translate\(([^,]+),([^)]+)\)/.exec(previous.getAttribute("transform") || "");
    const clip = previous.getAttribute("clip-path")?.slice(5,-1);
    const h = Number(xml.getElementById(clip)?.firstElementChild?.getAttribute("height"));
    if (!match || !h) continue;
    const y = Number(match[2]) + h/2;
    draw(group, "text", {x:-4, y:y+4, "text-anchor":"end", fill:"#1d3446", "font-family":"sans-serif",
      "font-size":h < 40 ? 12 : 14, "font-weight":h < 40 ? 400 : 600}, label.textContent);
    label.remove();
  }
  const bounds = browser.columnContainer.getBoundingClientRect();
  for (const region of browser.columnContainer.querySelectorAll(".igv-roi-region")) {
    const rect = region.getBoundingClientRect();
    if (!rect.width || !rect.height) continue;
    const x = Math.max(0, rect.left-bounds.left), y = Math.max(0,rect.top-bounds.top);
    const right = Math.min(rect.right-bounds.left, width), bottom = Math.min(rect.bottom-bounds.top, height);
    if (right <= x || bottom <= y) continue;
    draw(group, "rect", {x, y, width:Math.max(1,right-x),
      height:bottom-y, fill:"none", stroke:"#db2e36","stroke-width":1.8});
  }
  const source = new Blob([new XMLSerializer().serializeToString(svg)], {type:"image/svg+xml;charset=utf-8"});
  let url = URL.createObjectURL(source);
  try {
    if (format === "png") {
      const image = new Image();
      image.src = url;
      await image.decode();
      const canvas = document.createElement("canvas");
      const scale = Math.min(2, 16000/totalWidth, 16000/totalHeight, Math.sqrt(45000000/totalWidth/totalHeight));
      canvas.width = Math.ceil(scale*totalWidth);
      canvas.height = Math.ceil(scale*totalHeight);
      canvas.getContext("2d").drawImage(image, 0, 0, canvas.width, canvas.height);
      const blob = await new Promise(resolve => canvas.toBlob(resolve, "image/png"));
      if (!blob) throw new Error("图片过大，请减少轨道或下载 SVG。");
      URL.revokeObjectURL(url);
      url = URL.createObjectURL(blob);
    }
    const link = element("a","",{href:url,download:"CUTTag-IGV."+format});
    link.click();
  } finally { setTimeout(() => URL.revokeObjectURL(url), 2000); }
}
