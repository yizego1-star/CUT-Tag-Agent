// Run only through feedback_ui.py. Its fixture stubs all remote actions including submission.
const {chromium} = require('playwright');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const {FEEDBACK_PORT, FIXTURE_IGG, WEB_QA_DIR, CHROME_PATH} = process.env;
assert(/^\d+$/.test(FEEDBACK_PORT) && Number(FEEDBACK_PORT) > 1024 && FIXTURE_IGG);
const origin = 'http://127.0.0.1:' + FEEDBACK_PORT;
const shots = WEB_QA_DIR || '';
if (shots) fs.mkdirSync(shots, {recursive:true});

async function samples(p, save) {
  await p.goto(origin + '/#samples');
  const dialog = p.locator('#sample-import'), form = p.locator('#igg-pairing-form');
  const input = name => form.locator('[name="' + name + '"]');
  const preview = p.locator('#first-pass-preview');
  await p.locator('[href="#samples/configured-no-control"][data-library-entry]').click();
  await p.locator('[data-import-samples="configured-no-control"]').click();
  assert.equal(await dialog.locator('[name=sample_id]').inputValue(),'configured-no-control');
  assert.equal(await dialog.locator('[name=batch]').inputValue(),'E105');
  await dialog.locator('#import-close').click();
  await p.locator('[data-register-first-pass="configured-no-control"]').click();
  await form.locator('[value=single]').check();
  assert.ok(await p.locator('#igg-pairing-check').isEnabled());
  await p.locator('#igg-pairing-close').click();
  await p.getByRole('button', {name:'导入或更新样本'}).click();
  await dialog.locator('[value="sheet"]').check();
  const csv = '测序样本名,测序批次,角色,靶点,实验分组,拟配对IgG,FASTQ目录\n' +
    'new-synthetic,E100,目标,TEST,Group-A,test-igg,\n' +
    'test-igg,E101,IgG,,,,' + FIXTURE_IGG;
  await p.locator('#import-text').fill(csv);
  await p.locator('#import-apply').click();
  await p.locator('#import-preview').waitFor();
  assert.match(await p.locator('#import-status').textContent(), /新增 1 份，更新 1 份/);
  await save('sheet-preview');
  await p.locator('#import-apply').click();
  await p.waitForURL('**/#samples/new-synthetic');
  await p.locator('[data-import-samples="new-synthetic"]').click();
  assert.equal(await dialog.locator('[name=group]').inputValue(), 'Group-A');
  await dialog.locator('[name=alias]').fill('合成演示');
  await p.locator('#import-apply').click();
  await p.locator('#import-preview').waitFor();
  await p.locator('#import-apply').click();
  await dialog.waitFor({state:'hidden'});
  await p.locator('.library-sample-heading').getByText('合成演示', {exact:true}).waitFor();
  await p.locator('[data-register-first-pass="new-synthetic"]').click();
  assert.equal(await input('control_choice').inputValue(),'test-igg');
  await input('control_choice').selectOption('');
  assert.ok(await input('control_id').isVisible());
  assert.equal(await input('directory').inputValue(),'');
  await input('control_choice').selectOption('test-igg');
  assert.ok(await input('control_id').isHidden());
  assert.equal(await input('control_id').inputValue(),'test-igg');
  assert.equal(await input('directory').inputValue(),FIXTURE_IGG);
  await input('source').selectOption('bam');
  assert.equal(await input('history').isVisible(),true);
  await input('source').selectOption('fastq');
  assert.equal(await input('history').isVisible(),false);
  await p.locator('#igg-pairing-close').click();
  await p.locator('[href="#samples/test-target"][data-library-entry]').click();
  await p.locator('[data-register-first-pass="test-target"]').click();
  assert.equal(await input('source').inputValue(),'fastq');
  await form.locator('[value=single]').check();
  await p.locator('#igg-pairing-check').click();
  await preview.waitFor();
  assert.match(await preview.innerText(), /不使用 IgG/);
  assert.match(await preview.innerText(), /窄峰/);
  assert.match(await preview.innerText(), /CPM/);
  await input('confirmed').check();
  await form.locator('[value=paired]').check();
  assert.ok(await preview.isHidden() && !await input('confirmed').isChecked());
  await input('source').selectOption('bam');
  assert.ok(await input('history').isHidden());
  await input('peak_mode').selectOption('broad');
  await input('normalization').selectOption('Spike-in');
  await input('duplicate_mode').selectOption('remove');
  await input('spike_target').fill('20000');
  await input('spike_igg').fill('0');
  await p.locator('#igg-pairing-check').click();
  assert.ok(await preview.isHidden());
  await input('spike_igg').fill('5000');
  await save('options');
  await p.locator('#igg-pairing-check').click();
  await preview.waitFor();
  const text = await preview.innerText();
  for (const label of ['宽峰','移除宿主重复','0.10','缩放 × 0.5','缩放 × 2','历史 BAM','test-igg']) assert.ok(text.includes(label),text);
  assert.ok(await p.locator('#igg-pairing-submit').isDisabled());
  await input('confirmed').check();
  await save('confirmed');
  await p.setViewportSize({width:390, height:844});
  await save('confirmed-mobile');
  await p.setViewportSize({width:1440, height:1050});
  await p.locator('#igg-pairing-submit').click();
  await p.waitForURL(/#history\/run-/);
  await p.locator('#history-run-content').getByText(/移除宿主重复/).first().waitFor();
}

async function readyForExport(frame, stage) {
  const start = Date.now();
  await frame.locator('#track-exports').waitFor({timeout:30000});
  console.log(stage, "ready in", Date.now()-start, "ms");
}

async function signals(p, save) {
  await p.goto(origin + '/#tracks/synthetic-Healthy/Healthy');
  const f = p.frameLocator('#track-comparison');
  await f.getByText('已选 1 条').waitFor();
  await p.goto(origin + '/#tracks/synthetic-Patient/Patient');
  await f.getByText('已选 2 条').waitFor();
  for (const k of ['Rescue','H3K4me1','H3K27ac','TEST_TARGET','TEST_TF']) {
    await f.getByRole('checkbox',{name:k, exact:true}).check();
    if(k!=='Rescue') {
      await f.getByLabel(k+' 显示名').fill('CutTag-'+k);
      await f.getByLabel(k+' 颜色').evaluate(node=>{
        node.value = '#182b91';
        node.dispatchEvent(new Event('input', {bubbles:true}));
      });
    }
  }
  await f.locator('#track-gene-set').selectOption('all');
  await f.locator('#track-gene-position').selectOption('3');
  await f.locator('#track-scale').selectOption('target');
  await save('selection');
  await f.locator('#track-highlight summary').click();
  for (const value of ['chr3:bad-range', 'chr3:1-100', 'chr8:25439000-25463000']) {
    await f.locator('#track-ranges').fill(value);
    await f.locator('#track-draw').click();
    await f.getByText(/第 1 个关注区间需要完整落在当前位点/).waitFor();
    assert.ok(await f.locator('#track-exports').isHidden());
  }
  await f.locator('#track-ranges').fill(['chr3:25138000-25162000','chr3:25439000-25463000','chr3:25693000-25717000'].join('\n'));
  await f.locator('#track-highlight summary').click();
  await f.locator('#track-draw').click();
  await readyForExport(f, 'Seven signals and RefSeq All');
  await save('multi');
  for (const ext of ['svg','png']) {
    const received = p.waitForEvent('download');
    await f.locator('#track-'+ext).click();
    const dl = await received;
    const data = fs.readFileSync(await dl.path());
    if (ext === 'svg') {
      const svg = data.toString();
      assert.ok(svg.includes('fill="#ffffff"'));
      assert.equal((svg.match(/stroke="#db2e36"/g)||[]).length,3);
      for (const name of ['合成演示','Healthy','Patient','Rescue','CutTag-TEST_TARGET','RefSeq All','RARB']) assert.ok(svg.includes(name),name);
      assert.ok(svg.indexOf('>Rescue · CPM<') < svg.indexOf('>RefSeq All · hg38<'));
      assert.ok(svg.indexOf('>RefSeq All · hg38<') < svg.indexOf('>CutTag-H3K4me1 · CPM<'));
    } else {
      assert.equal(data.readUInt32BE(0), 0x89504e47);
      assert.ok(data.length>30000);
    }
    if (shots) await dl.saveAs(path.join(shots, 'synthetic.' + ext));
  }
  const search = f.locator('#igv-browser .igv-search-input');
  await search.fill('chr3:25300001-25500000');
  await search.press('Enter');
  await f.locator('#track-title').filter({hasText:/25,300,001-25,500,000/}).waitFor();
  assert.equal(await f.locator('#track-locus').inputValue(), 'chr3:25300001-25500000');
  const visible = p.waitForEvent('download');
  await f.locator('#track-svg').click();
  const zoomed = fs.readFileSync(await (await visible).path(),'utf8');
  assert.equal((zoomed.match(/stroke="#db2e36"/g)||[]).length,1);
  assert.match(zoomed, /25,300,001-25,500,000/);
  await f.locator('#track-locus').fill('RARB');
  await f.locator('#track-gene-set').selectOption('select');
  assert.ok(await f.locator('#track-exports').isHidden());
  await f.locator('#track-highlight summary').click();
  await f.locator('#track-ranges').fill('chr3:25442000-25455000');
  await f.locator('#track-highlight summary').click();
  await f.locator('#track-peaks').selectOption('auto');
  await f.locator('#track-draw').click();
  await readyForExport(f, 'Rebuild with peaks after zooming');
  await f.locator('#peak-rules summary').click();
  assert.match(await f.locator('#peak-rule-list').innerText(), /窄峰 · q ≤ 0.01/);
  await save('multi-gene');
  const visibleLocation = () => f.locator('#igv-browser').evaluate(node =>
    node.shadowRoot.querySelector('.igv-search-input').value.replaceAll(',',''));
  const originalLocus = await visibleLocation();
  await p.goto(origin + '/#samples');
  await p.locator('#track-comparison').waitFor({state:'hidden'});
  await p.goto(origin + '/#tracks');
  await f.getByText('已选 7 条').waitFor();
  await p.locator('#track-fullscreen').click();
  await p.getByText('退出宽屏').waitFor();
  await p.locator('#track-fullscreen').click();
  await p.getByText('宽屏查看').waitFor();
  await p.setViewportSize({width:390,height:844});
  await f.locator('#igv-browser').scrollIntoViewIfNeeded();
  await f.locator('#igv-browser').evaluate(el=>new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(()=>resolve()))));
  await f.locator('#igv-browser').evaluate(node=>new Promise((resolve,reject)=>{
    let frames=0;
    const check=()=>{
      if(++frames>90) return reject(new Error('The narrow IGV viewport did not settle'));
      if(node.classList.contains('phone-igv') && frames>20) return resolve();
      requestAnimationFrame(check);
    };
    check();
  }));
  const dimensions = await f.locator('#igv-browser').evaluate(node=>({
    body:document.body.scrollWidth, width:document.body.clientWidth,
    top:node.shadowRoot.querySelector('.igv-navbar').scrollWidth,
    location:node.shadowRoot.querySelector('.igv-search-input').value.replaceAll(',','')
  }));
  if(shots) console.log('mobile',dimensions,'initial',originalLocus);
  assert.equal(dimensions.location,originalLocus);
  assert.ok(dimensions.body <= dimensions.width+1 && dimensions.top <= dimensions.width+1);
  await save('multi-mobile');
  await p.setViewportSize({width:1440,height:1050});
  await f.locator('#igv-browser').evaluate((node, expected)=>new Promise((resolve,reject)=>{
    let frames=0;
    const check=()=>{
      if(++frames>120) return reject(new Error('IGV desktop width did not recover its original locus'));
      if(!node.classList.contains('compact-igv') && frames>20 &&
         node.shadowRoot.querySelector('.igv-search-input').value.replaceAll(',','') === expected) return resolve();
      requestAnimationFrame(check);
    };
    check();
  }), originalLocus);
  await p.setViewportSize({width:390,height:844});
  await p.goto(origin + '/igv-view.html?package=synthetic-Healthy&sample=Healthy');
  await p.locator('#igv-status').waitFor({state:'hidden'});
  await p.locator('#peak-rules summary').click();
  assert.match(await p.locator('#peak-rule-list').innerText(),/窄峰 · q ≤ 0.01/);
  await save('single-mobile');
}

(async () => {
  const browser = await chromium.launch({headless:true,executablePath:CHROME_PATH ||
    '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome',args:['--disable-background-networking']});
  const p = await browser.newPage({viewport:{width:1440,height:1050}, deviceScaleFactor:1,acceptDownloads:true});
  const errors = [];
  p.setDefaultTimeout(15000);
  const pending = new Set(), warnings = [];
  p.on('request',r=>pending.add(r));
  p.on('requestfinished',r=>pending.delete(r));
  p.on('requestfailed',r=>{
    pending.delete(r);
    warnings.push([new URL(r.url()).pathname,r.failure()?.errorText]);
  });
  p.on('console',m=>{if (m.type()==='error') warnings.push(m.text().slice(0,140));});
  p.on('pageerror',e=>errors.push(e.stack));
  p.on('response',r=>{ if(r.status()>=400) errors.push(r.status()+' '+r.url()); });
  await p.route('**/*',r=>{
    if(new URL(r.request().url()).origin===origin) return r.continue();
    errors.push('unexpected request '+r.request().url());
    return r.abort();
  });
  const save = async name => { if(shots) await p.screenshot({path:path.join(shots,name+'.png'), fullPage:true}); };
  try {
    await samples(p,save);
    await signals(p,save);
    assert.deepEqual(errors,[]);
  } catch (e) {
    console.error(e,errors,warnings.slice(-10));
    console.error("Pending requests",[...pending].map(req=>[req.method(),new URL(req.url()).pathname]));
    const track = p.frameLocator('#track-comparison');
    console.error("IGV state",await track.locator('body').evaluate(body=>{
      const get = selector=>body.querySelector(selector);
      return {message:get('#track-error')?.textContent,status:get('#igv-status')?.textContent,loading:!get('#igv-status')?.hidden,
        busy:get('#track-options')?.disabled,locus:get('#track-locus')?.value,
        invalid:Array.from(body.querySelectorAll('input:invalid'),x=>x.id),
        browser:get('#igv-browser')?.shadowRoot?.querySelectorAll('.igv-track-div')?.length,
        alert:get('#igv-browser')?.shadowRoot?.querySelector('.igv-alert-dialog')?.textContent?.slice(0,200)};
    },null,{timeout:600}).catch(()=>'no IGV frame'));
    for(const id of ['import-status','igg-pairing-status']) console.error(id,await p.locator('#'+id).textContent({timeout:200}).catch(()=>''));
    await save('failed');
    process.exitCode = 1;
  } finally {
    await browser.close();
  }
})();
