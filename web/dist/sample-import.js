"use strict";

// The server applies the exact previewed changes under the workbench lock.
(() => {
  const dialog = $("#sample-import"), form = $("#import-form"), single = $("#import-entry");
  const fields = $("#import-fields"), sheet = $("#import-sheet"), preview = $("#import-preview");
  const message = $("#import-status"), button = $("#import-apply"), close = $("#import-close");
  const file = $("#import-file"), text = $("#import-text");
  let checked;

  function reset() {
    checked = null;
    preview.hidden = true;
    preview.replaceChildren();
    button.textContent = "预览变更";
    button.disabled = false;
    message.className = "field-help";
    message.textContent = "";
    const bulk = form.elements.method.value === "sheet";
    sheet.disabled = sheet.hidden = !bulk;
    single.disabled = single.hidden = bulk;
    const control = form.elements.role.value === "igg";
    form.elements.target.disabled = form.elements.control_id.disabled = control;
  }
  form.addEventListener("input", event => {
    if (event.target === file) text.value = "";
    if (event.target === text) file.value = "";
    reset();
  });
  close.onclick = () => dialog.close();
  dialog.addEventListener("cancel", event => { if (fields.disabled) event.preventDefault(); });
  document.addEventListener("click", event => {
    const trigger = event.target.closest("[data-import-samples]");
    if (!trigger || dialog.open) return;
    form.reset();
    const sid = trigger.dataset.importSamples;
    const row = sid && workflowSamples().find(r => r.sampleId === sid);
    form.elements.sample_id.readOnly = Boolean(row);
    if (row) {
      const values = {...row.profile, sample_id:sid, role:row.role || "target", control_id:row.profile?.suggested_control || ""};
      for (const input of single.querySelectorAll("[name]")) input.value = values[input.name] || "";
    }
    reset();
    dialog.showModal();
    (row ? form.elements.batch : form.elements.sample_id).focus();
  });

  async function source() {
    if (!single.disabled) {
      const sample = Object.fromEntries(new FormData(form));
      delete sample.method;
      return {sample};
    }
    const uploaded = file.files[0];
    if (!uploaded) return {text:text.value};
    if (uploaded.size > 1024 * 1024) throw new Error("样本表最大 1 MB。请只选择样本表。");
    const bytes = new Uint8Array(await uploaded.arrayBuffer());
    let binary = "";
    for (let pos=0; pos<bytes.length; pos+=8192) binary += String.fromCharCode(...bytes.subarray(pos,pos+8192));
    return {file:btoa(binary)};
  }

  const show = (value, label) => escape(label === "角色" && value === "target" ? "目标" :
    label === "角色" && value === "igg" ? "IgG" : value || "—");
  function renderPreview(data) {
    const names = {add:"新增",update:"更新",unchanged:"无变化"};
    const counts = Object.keys(names).map(k => data.changes.filter(row => row.action === k).length);
    const updates = counts[0] + counts[1];
    message.textContent = "新增 " + counts[0] + " 份，更新 " + counts[1] + " 份，无变化 " + counts[2] + " 份。";
    preview.innerHTML = '<h3>将写入本机样本库</h3><div class="table-wrap"><table><thead><tr><th>测序样本名</th><th>操作</th><th>变化</th></tr></thead><tbody>' +
      data.changes.map(row => '<tr><th>' + escape(row.sample_id) + '</th><td>' + names[row.action] + '</td><td>' +
        (row.fields.map(f => escape(f.name) + '　' + (f.before ? show(f.before, f.name) + ' → ' : '') + show(f.after, f.name)).join('<br>') || "—") +
        '</td></tr>').join('') + '</tbody></table></div><p class="field-help">拟配对、分组和独立来源仍需人工核对。导入不会启动计算。</p>';
    preview.hidden = false;
    preview.scrollIntoView({block:"nearest"});
    button.textContent = updates ? "确认导入 " + updates + " 份" : "没有需要更新的记录";
    button.disabled = !updates;
  }

  form.onsubmit = async event => {
    event.preventDefault();
    if (fields.disabled || button.disabled) return;
    const apply = !!checked;
    const pending = apply ? checked.source : source();
    fields.disabled = close.disabled = button.disabled = true;
    message.textContent = apply ? "正在保存…" : "正在核对样本名与批次…";
    message.className = "field-help";
    try {
      const input = await pending;
      const result = await api("/api/library/import" + (apply ? "" : "/preview"), {method:"POST",
        body:JSON.stringify(apply ? {...checked,confirmed:true} : {source:input})});
      button.disabled = false;
      if (!apply) {
        checked = {source:input, revision:result.revision};
        renderPreview(result);
        return;
      }
      const changed = result.changes.filter(r => r.action !== "unchanged");
      checked = null;
      dialog.close();
      state.libraryData = state.workspaceData = null;
      await loadPackageTargets();
      renderSampleSelection();
      go(sampleLibraryRoute(changed[0]?.sample_id || result.changes[0].sample_id));
      toast("已更新 " + changed.length + " 份样本。");
    } catch (e) {
      reset();
      if (dialog.open) { message.textContent = e.message; message.className = "inline-error"; }
      else toast("记录已保存，重新读取失败。请刷新样本库。");
    } finally { fields.disabled = close.disabled = false; }
  };
})();
