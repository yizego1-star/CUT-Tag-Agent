import igv from "/vendor/igv-3.8.9.esm.min.js";

const status = document.querySelector("#igv-status");
const query = new URLSearchParams(location.search);
const runId = query.get("run"), packageId = query.get("package"), sampleId = query.get("sample");

function rerunTracks(tracks) {
  const before = tracks.find(track => track.url.endsWith("/files/with-igg.bed"));
  const after = tracks.find(track => track.url.endsWith("/files/rerun.bed"));
  if (!before || !after) throw new Error("两轮候选峰暂不可用");
  return [...tracks.filter(track => track.format === "bigwig"),
    {...before, name: "重跑前候选峰", color: "#738095"},
    {...after, name: "重跑后候选峰", color: "#c97526"}];
}

async function loadBrowser() {
  const packageRerun = packageId && sampleId && query.get("comparison") === "rerun";
  const path = packageId && sampleId ? `/api/result-packages/${encodeURIComponent(packageId)}/${encodeURIComponent(sampleId)}/igv-view${packageRerun ? "?comparison=rerun" : ""}` :
    `/api/runs/${encodeURIComponent(runId)}/igv-view`;
  const response = await fetch(path);
  if (!response.ok) throw new Error("IGV 轨道数据暂不可用");
  const {loci, tracks, reference, comparison, groups, peak_examples: examples = []} = await response.json();
  const region = Number(new URLSearchParams(location.search).get('region'));
  const visibleTracks = packageRerun ? rerunTracks(tracks) : tracks;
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
  const signal = {type:"wig", height:55, autoscaleGroup:"CPM", min:0};
  const peaks = {type:"annotation", height:34, displayMode:"COLLAPSED", indexed:false};
  const browser = await igv.createBrowser(document.querySelector("#igv-browser"), {
    loadDefaultGenomes:false,
    reference:reference || {id:"hg38", name:"Human GRCh38/hg38", format:"chromsizes", url:"/api/igv/hg38.chrom.sizes"},
    locus:loci[region] || loci[0] || "chr1:1000000-1010000",
    showIdeogram:false,
    showSVGButton:false,
    tracks:visibleTracks.map(track => ({...(track.format === "bigwig" ? signal : peaks), ...track})),
  });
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
