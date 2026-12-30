"use strict";

// This module renders only the explicitly chosen paired workflow. Legacy records retain their own view.
const MatchedStudy = (() => {
  const modeName = mode => mode === "broad" ? "宽峰" : "窄峰";
  const branchName = key => key === "filtered" ? "过滤后" : "未过滤";
  const policy = {original: "沿用原交付", mark: "标记并保留重复", remove: "移除宿主重复"};
  const labels = {group:"实验分组", biological_replicate:"独立来源编号", condition:"处理条件",
    batch:"测序批次", antibody:"抗体", protocol:"实验方案", target_spike:"目标有效外标片段数", igg_spike:"IgG 有效外标片段数"};
  const version = row => [row.control + " 对照", policy[row.duplicate_mode],
    row.job_id ? "Slurm " + row.job_id : row.package_id.slice(-12)].join(" · ");

  function entry(info) {
    const marks = Object.keys(info.marks);
    const selected = marks.find(t => info.samples.some(row => row.target === t)) || marks[0];
    return `<section class="library-section matched" aria-labelledby="matched-heading">
      <div class="library-section-heading"><h2 id="matched-heading">配对 IgG 全流程</h2>
      <a href="#differential">常规差异分析与历史记录</a></div>
      <p>每个靶点单独提交。主分析按完整片段过滤 hg38 黑名单，另存未过滤的轨道和峰。两组各需至少两份独立生物学重复。</p>
      <div class="matched-strip">
       <span><b>01　过滤</b>hg38 blacklist v2</span><span><b>02　双轨道</b>CPM 和 Spike-in</span>
       <span><b>03　配对找峰</b><span id="matched-modes"></span></span>
       <span><b>04　注释和富集</b>两组互为背景</span><span><b>05　差异峰</b>DESeq2 · B 相对 A</span>
      </div>
      <details class="matched-help"><summary>查看计算口径和所需材料</summary>
       <p>先在样本库选择实际配对的 IgG 完成首算，或同步已有的配对交付。此处从目标和 IgG 的双端 BAM 开始。未过滤指未执行本次黑名单过滤，保留上游重复处理设置。</p>
       <p>任意重叠黑名单的片段会成对移除。目标和 IgG 各自按 25 bp 生成 CPM 和 Spike-in 轨道。外标系数为 10,000 除以该文库的有效外标片段数，请按实验记录核对外标加入阶段、剂量和片段数。</p>
       <p>两套 BAM 都以各自的 IgG 作对照。MACS3 双端模式，强信号 q ≤ 0.05，宽峰扩展 q ≤ 0.10。ChIPseeker 标注峰位置和最近基因，独立标注 ENCODE3 候选增强子。</p>
       <p>每组和每个样本都用另一组同靶点同峰型的过滤后峰并集作 HOMER 背景。差异分析仅用过滤后带 IgG 的峰，每个峰型独立建峰集，按目标 BAM 的原始片段计数。正 log₂FC 表示 B 组较高。</p>
      </details>
      <form id="matched-form">
        <div class="matched-top"><label>靶点<select id="matched-target">${marks.map(t =>
          `<option ${t === selected ? "selected" : ""}>${escape(t)}</option>`).join("")}</select></label>
          <div><strong id="matched-tally" aria-live="polite"></strong>
          <p class="field-help">A 组作参照，B 组相对 A 组。按实验记录选择，样本名不自动决定分组。</p></div>
        </div>
        <div id="matched-rows"></div>
        <div id="matched-actions">
          <button class="button secondary" type="button" id="matched-check">核对分组和设置</button>
          <div id="matched-preview" class="difference-note" role="status" hidden></div>
          <label class="difference-confirm"><input name="confirm" type="checkbox" disabled required>
            已核实配对 IgG、外标、批次和独立生物学重复，并确认差异方向。</label>
          <button class="button primary" type="submit" disabled>确认并提交配对分析</button>
        </div>
        <p class="inline-error" role="alert" id="matched-error"></p>
      </form>
      ${info.errors?.length ? `<details><summary>未能读取的交付（${info.errors.length}）</summary>
         <ul>${info.errors.map(x=>`<li>${escape(x)}</li>`).join("")}</ul></details>` : ""}
    </section>`;
  }

  function mount(node, info) {
    node.innerHTML = entry(info);
    const form = node.querySelector("#matched-form"), rows = node.querySelector("#matched-rows");
    const select = node.querySelector("#matched-target"), check = node.querySelector("#matched-check");
    const preview = node.querySelector("#matched-preview"), error = node.querySelector("#matched-error");
    const confirm = form.elements.confirm, submit = form.querySelector('[type="submit"]');
    const byId = new Map(info.samples.map(r => [r.package_id,r]));
    let revision = "", seq = 0, sending = false;
    const selection = () => [...rows.querySelectorAll("fieldset")].filter(row => row.querySelector(".matched-side").value);
    const fields = row => {
      const selected = byId.get(row.querySelector(".matched-version").value);
      row.querySelector(".design-fields").innerHTML = Object.entries(labels).map(([k, label]) => {
        const numeric = k.endsWith("_spike");
        const readonly = !!selected[k] && (numeric || k === "batch");
        return `<label>${label}<input data-field="${k}" required value="${escape(selected[k])}"
         ${numeric ? 'type="number" min="1" max="10000000000" step="1"' : 'maxlength="160"'}
         ${readonly ? "readonly" : ""}></label>`;
      }).join("");
      row.querySelector(".matched-meta").textContent = `IgG　${selected.control} · ${selected.control_batch || "批次未登记"} · ${policy[selected.duplicate_mode]}`;
    };
    function reset() {
      seq++;
      error.textContent = "";
      preview.hidden = true;
      preview.replaceChildren();
      revision = "";
      confirm.checked = false;
      confirm.disabled = submit.disabled = true;
      check.disabled = false;
      let a = 0, b = 0;
      for (const row of rows.querySelectorAll("fieldset")) {
        const side = row.querySelector(".matched-side").value;
        if (side === "A") a++;
        if (side === "B") b++;
        row.classList.toggle("is-selected", !!side);
        row.querySelector(".design-fields").hidden = !side;
        row.querySelectorAll("input").forEach(input => input.disabled = !side);
      }
      node.querySelector("#matched-tally").textContent = `参照 A 组　${a} 份　 /　 比较 B 组　${b} 份`;
    }
    function draw() {
      const grouped = new Map();
      for(const row of info.samples.filter(x => x.target === select.value)) {
        if (!grouped.has(row.sample_id)) grouped.set(row.sample_id, []);
        grouped.get(row.sample_id).push(row);
      }
      node.querySelector("#matched-modes").textContent = info.marks[select.value].map(modeName).join(" 和 ");
      node.querySelector("#matched-actions").hidden = !grouped.size;
      rows.innerHTML = [...grouped.entries()].map(([sid, versions]) => {
        versions.sort((a,b) => Number(b.job_id || 0) - Number(a.job_id || 0));
        return `<fieldset><legend>${escape(sid)}</legend><div class="matched-options">
          <label>配对交付<select class="matched-version" aria-label="${escape(sid)} 的配对交付">
            ${versions.map(r=>`<option value="${escape(r.package_id)}">${escape(version(r))}</option>`).join("")}</select></label>
          <label>比较组<select class="matched-side" aria-label="${escape(sid)} 的比较组">
           <option value="">不纳入</option><option value="A">A 组 · 参照</option><option value="B">B 组 · 比较</option></select></label>
          </div><p class="matched-meta field-help"></p><div class="design-fields" hidden></div></fieldset>`;
      }).join("") || `<div class="difference-note"><strong>还没有可选的 ${escape(select.value)} 配对交付</strong>
        <p>在样本库核对靶点，选用匹配 IgG 完成首算。已有结果的同学请连接超算并同步。</p>
        <div class="library-files"><a href="#samples">打开样本库</a><a href="#result-packages">同步交付结果</a></div></div>`;
      rows.querySelectorAll("fieldset").forEach(fields);
      reset();
    }
    const entries = () => selection().map(row => {
      const {package_id, revision} = byId.get(row.querySelector(".matched-version").value);
      const fields = [...row.querySelectorAll("input")].map(input => [input.dataset.field,
        input.type === "number" ? Number(input.value) : input.value.trim()]);
      return {package_id, revision, side:row.querySelector(".matched-side").value, ...Object.fromEntries(fields)};
    });
    form.oninput = event => {
      if (event.target === confirm) { submit.disabled = sending || !revision || !confirm.checked; return; }
      reset();
    };
    form.onchange = event => {
      if (event.target === select) return draw();
      if (event.target === confirm) return;
      if (event.target.matches(".matched-version")) fields(event.target.closest("fieldset"));
      reset();
    };
    check.onclick = async () => {
      reset();
      if (!form.reportValidity()) return;
      const request = ++seq;
      check.disabled = true;
      try {
        const result = await api("/api/differential/check", {method:"POST",body:JSON.stringify({mode:"matched",samples:entries()})});
        if (request !== seq) return;
        revision = result.revision;
        const [a,b] = result.groups.map(escape);
        preview.innerHTML = `<b>核对通过　${b} 相对 ${a}</b><p>${escape(result.target)} · ${result.samples} 份目标样本 · ${result.modes.map(modeName).join("、")} · ${result.tracks} 条轨道（含 IgG） · ${result.peak_calls} 套配对峰</p>
          <p>HOMER 背景　${b} 用 ${a}，${a} 用 ${b}。DESeq2 设计为 ${escape(result.formula)}。尚未提交计算。</p>`;
        preview.hidden = false;
        confirm.disabled = false;
      } catch (e) { if (request === seq) error.textContent = e.message; }
      finally { if (request === seq) check.disabled = false; }
    };
    form.onsubmit = async event => {
      event.preventDefault();
      if (!confirm.checked || !revision || sending) return;
      const payload = {mode:"matched",samples:entries(),revision,confirmed:true};
      sending = true;
      form.inert = true;
      submit.disabled = true;
      try {
        const run = await api("/api/differential", {method:"POST",body:JSON.stringify(payload)});
        state.runs = [run, ...state.runs.filter(r=>r.id!==run.id)];
        go("history/"+run.id);
        schedulePoll();
      } catch (e) {
        reset();
        error.textContent = e.message;
      } finally { sending = false; form.inert = false; }
    };
    draw();
  }

  function headline(s) {
    return s.matched.peak_modes.map(m=>`${modeName(m)} ${count(s.modes[m].consensus_peaks)} 个统一峰`).join(" · ");
  }

  function result(record) {
    const s = record.summary, [a,b] = s.groups.map(escape), modes = s.matched.peak_modes;
    const link = (name, title) => `<a href="/api/differential/${encodeURIComponent(record.run_id)}/${encodeURIComponent(name)}" download>${escape(title)}</a>`;
    const study = s.libraries.map((r,i) => {
      const sample = record.samples[i], key = r.library;
      const branch = branch => {
        const files = ["target","igg"].map(role => {
          const base = `${branch}.${key}.${role}`;
          return `<div class="library-files"><b>${role==="target"?"目标":"IgG"}</b>
            ${link(base+".CPM.bw","CPM.bw")}${link(base+".Spike-in.bw","Spike-in.bw")}
            ${branch==="filtered" ? [".bam",".bam.bai",".fragments.bed.gz"].map(ext=>link(base+ext,ext.slice(1))).join("") : ""}</div>`;
        }).join("");
        const peaks = modes.map(mode => {
          const base = `${branch}.${key}.${mode}`;
          const n = s.annotations[base + ".bed"];
          return `<div class="library-files"><b>${modeName(mode)}</b>${link(base+".bed",count(n.peaks)+" 个峰")}
            ${link(base+".annotation.tsv","注释表 · "+count(n.enhancer)+" 个候选增强子重叠峰")}
            ${link(base+".xls","MACS3 原表")}</div>`;
        }).join("");
        return `<h4>${branchName(branch)}</h4>${files}${peaks}`;
      };
      return `<details class="matched-file"><summary>${escape(key)}　${escape(sample.sample_id)} · ${escape(sample.group)}　
           <span>IgG　${escape(sample.control)}</span></summary>
          <p>交付版本　${escape(sample.package_id)}。目标去除 ${count(r.target.excluded)} 对，保留 ${count(r.target.retained)} 对。
          IgG 去除 ${count(r.igg.excluded)} 对，保留 ${count(r.igg.retained)} 对。</p>
          ${s.matched.branches.map(branch).join("")}
          <h4>此样本的 Motif 富集</h4>
          <div class="library-files">${modes.map(mode=>link(`${mode}.motif_${key}.tsv`, modeName(mode)+" · 背景为 "+s.groups[sample.side==="A"?1:0])).join("")}</div>
        </details>`;
    }).join("");
    const tables = modes.map(mode => {
      const m = s.modes[mode], anno = s.annotations[mode+".consensus_peaks.bed"];
      const get = (name,title) => link(mode+"."+name,title);
      return `<section class="library-section matched">
       <div class="library-section-heading"><h2>${modeName(mode)} · 过滤后配对峰</h2><span>FDR &lt; 0.05</span></div>
       <div class="matched-strip counts">
         <span><b>${count(m.consensus_peaks)}</b>统一峰区间</span><span><b>${count(m.sides.B)}</b>${b} 较高</span>
         <span><b>${count(m.sides.A)}</b>${a} 较高</span><span><b>${count(anno.enhancer)}</b>重叠候选增强子</span>
       </div>
       <p>无可用 FDR 的区间单列，共 ${count(m.sides.untested)} 个。</p>
       <div class="library-files">${get("consensus_peaks.bed","统一峰集") }${get("counts.tsv","原始片段计数")}
        ${get("normalized_counts.tsv","归一化计数") }${get("size_factors.tsv","缩放因子")}
        ${get("diff_peaks.tsv","差异全表 · log₂FC / FDR") }${get("significant_peaks.tsv","显著峰")}
        ${get("union_annotation.tsv","峰注释和候选增强子")}</div>
       <div class="library-files"><b>按分组载入 IGV</b>
        ${["CPM","Spike-in"].map(unit=>`<a href="#tracks/${record.run_id}/${mode}/${unit}">比较${modeName(mode)} · ${unit}</a>`).join("")}
       </div><p class="field-help">选好单位后，轨道比较会换成本次任务过滤后的全部目标样本，按 A、B 分组排列。可另加 IgG 或未过滤轨道，再输入基因名或坐标。</p>
       ${replicateSupport(m)}
       ${m.preview.length ? `<h3>显著峰预览</h3><div class="table-wrap"><table><thead><tr><th>峰编号</th><th>最近基因</th><th>log₂FC</th><th>FDR</th></tr></thead>
         <tbody>${m.preview.map(r=>`<tr><td>${escape(r.peak_id)}</td><td>${escape(r.gene)}</td><td>${Number(r.log2FC).toFixed(3)}</td><td>${Number(r.fdr).toExponential(2)}</td></tr>`).join("")}</tbody></table></div>` : ""}
       <h3>HOMER · 两组互为背景</h3>
       ${["B","A"].map((key,i)=>{
          const comp = m.motifs.comparisons[key];
          return `<div class="library-files"><b>${i?a:b} 对 ${i?b:a}</b>
            ${get("motif_"+key+".tsv",count(comp.significant)+" / "+count(comp.tested)+" 个显著 Motif")}
            ${get("homer_"+key+".tsv","HOMER 原表") }${get("group_"+key+".bed","前景峰并集")}</div>`;
       }).join("")}
       <p class="field-help">使用峰中心 200 bp。${get("motif_windows.tsv","查看前景与背景窗口清单")}</p>
      </section>`;
    }).join("");
    return `<div class="library-section matched"><div class="library-section-heading"><h2>${escape(s.target)} · ${b} 相对 ${a}</h2>
      <a href="#differential/matched">新建配对分析</a></div>
      <p>${record.samples.length} 份目标样本 · Slurm ${escape(s.job_id)} · DESeq2 ${escape(s.formula)}。正 log₂FC 表示 ${b} 较高。</p>
      <p>主分析仅使用过滤后、带 IgG 的峰。每个峰型独立计数和检验。候选增强子按 ENCODE3 pELS / dELS 重叠标注，仍需功能验证。</p>
      <div class="library-files">${link("design.tsv","分组和配对") }${link("libraries.tsv","过滤统计和外标系数")}
      ${link("peak_calls.tsv","各样本找峰参数") }${link("README.md","分析方法") }<a href="#tracks">打开多样本轨道比较</a></div>
      </div>${tables}<section class="library-section matched"><h2>按样本查看轨道、峰和注释</h2>${study}
      <details class="log-preview"><summary>全部文件与核验记录</summary>
       ${s.publication ? `<p>${escape(s.publication.archive)}<br>SHA-256　${escape(s.publication.sha256)}</p>` : ""}
       <ul>${record.files.map(n=>`<li>${link(n,n)}</li>`).join("")}</ul>
      </details></section>`;
  }
  return {mount, result, headline};
})();
