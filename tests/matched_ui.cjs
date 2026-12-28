const {chromium} = require("playwright");
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const {MATCHED_PORT, WEB_QA_DIR, CHROME_PATH} = process.env;
assert(/^[0-9]+$/.test(MATCHED_PORT));
const origin = "http://127.0.0.1:" + MATCHED_PORT;
const run = "run-abcdef000123";

(async () => {
  const browser = await chromium.launch({headless:true,executablePath:CHROME_PATH ||
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",args:["--disable-background-networking"]});
  const p = await browser.newPage({viewport:{width:1440,height:1000},acceptDownloads:true});
  const errors = [];
  p.setDefaultTimeout(14000);
  p.on("pageerror",e=>errors.push(e.stack));
  p.on("response",r=>{if(r.status()>=400) errors.push(r.status()+" "+r.url());});
  await p.route("**/*",r=>{
    if(new URL(r.request().url()).origin===origin) return r.continue();
    errors.push("unexpected request "+r.request().url());
    return r.abort();
  });
  const save = async name => {
    if(WEB_QA_DIR) {
      fs.mkdirSync(WEB_QA_DIR,{recursive:true});
      await p.screenshot({path:path.join(WEB_QA_DIR,name+".png"),fullPage:true});
    }
  };
  const noOverflow = async () => assert.ok(await p.evaluate(()=>
    document.documentElement.scrollWidth <= innerWidth + 1));
  try {
    await p.goto(origin+"/#workspace");
    await p.getByRole("button",{name:"配对 IgG 全流程"}).click();
    await p.locator("#matched-rows fieldset").first().waitFor();
    await p.selectOption("#matched-target","H3K4me1");
    assert.match(await p.locator("#matched-rows").innerText(), /还没有可选的/);
    await p.selectOption("#matched-target","H3K27ac");
    assert.equal(await p.locator("#matched-rows fieldset").count(),4);
    assert.match(await p.locator("#matched-modes").innerText(),/宽峰 和 窄峰/);
    for(let i=0;i<4;i++){
      const row = p.locator("#matched-rows fieldset").nth(i);
      await row.locator(".matched-side").selectOption(i<2?"A":"B");
      await row.locator('[data-field="target_spike"]').fill(String(20000+500*i));
      await row.locator('[data-field="igg_spike"]').fill(String(10000+120*i));
    }
    const button = p.locator("#matched-form [type=submit]");
    const check = p.locator("#matched-check"), confirm = p.locator("#matched-form [name=confirm]");
    assert.ok(await button.isDisabled());
    await check.click();
    await p.locator("#matched-preview").waitFor();
    assert.match(await p.locator("#matched-preview").innerText(),/groupB 相对 groupA/);
    await confirm.check();
    assert.ok(await button.isEnabled());
    await p.locator('[data-field=igg_spike]').first().fill("10500");
    assert.ok(await button.isDisabled() && await confirm.isDisabled() && !await confirm.isChecked());
    await p.locator('[data-field=igg_spike]').first().fill("10000");
    await check.click();
    await p.locator("#matched-preview").waitFor();
    await confirm.check();
    await save("paired-form");
    await p.setViewportSize({width:390,height:844});
    await noOverflow();
    await save("paired-form-mobile");
    await p.setViewportSize({width:1440,height:1000});
    await button.click();
    await p.waitForURL(/#history\/run-/);
    await p.goto(origin+"/#differential");
    await p.locator('a[href="#differential/'+run+'"]').first().click();
    await p.locator(".matched-file").first().waitFor();
    assert.equal(await p.getByText("归一化计数",{exact:true}).count(),2);
    assert.equal(await p.locator(".matched-file").count(),4);
    await p.locator(".matched-file summary").first().click();
    await save("paired-result");
    await p.setViewportSize({width:390,height:844});
    await noOverflow();
    await save("paired-result-mobile");
    await p.setViewportSize({width:1440,height:1000});
    assert.equal(await p.locator('table[aria-label="独立重复一致性"]').count(),2);
    {
      const download = p.waitForEvent("download");
      await p.getByText("归一化计数",{exact:true}).first().click();
      const text = fs.readFileSync(await (await download).path(),"utf8");
      assert.match(text,/^peak_id\tlib0\tlib1\tlib2\tlib3\npeak_/);
      await p.getByRole("link",{name:"比较窄峰 · Spike-in",exact:true}).click();
      const frame = p.frameLocator("#track-comparison");
      await frame.getByText("已选 4 条",{exact:true}).waitFor();
      assert.equal(await frame.locator("#track-peaks").inputValue(),"controlled");
      assert.equal(await frame.locator("#track-scale").inputValue(),"target");
      assert.equal(await frame.getByLabel("lib0 · 已过滤 Spike-in 显示名").inputValue(),"groupA · lib0");
      assert.equal(await frame.getByLabel("lib3 · 已过滤 Spike-in 显示名").inputValue(),"groupB · lib3");
      assert.match(await frame.getByLabel("lib2 · 已过滤 Spike-in 的交付版本").inputValue(),/narrow$/);
      await frame.locator("#track-clear").click();
      for (const item of ["lib0 · 已过滤 CPM","lib0 · 未过滤 CPM"]) {
        await frame.getByRole("checkbox",{name:item,exact:true}).check();
      }
      await frame.locator("#track-locus").fill("chr1:900000-1050000");
      await frame.locator("#track-peaks").selectOption("auto");
      await frame.locator("#track-draw").click();
      await frame.locator("#track-exports").waitFor();
      await frame.locator("#peak-rules summary").click();
      const legend=await frame.locator("#peak-rule-list").innerText();
      assert.match(legend,/已过滤 hg38 黑名单/);
      assert.match(legend,/未过滤 hg38 黑名单/);
      assert.match(legend,/control0/);
      await save("paired-igv");
      await frame.locator("#track-picker > summary").click();
      await frame.getByLabel("lib0 · 已过滤 Spike-in 的交付版本",{exact:true}).selectOption(
        {label:"配对 IgG · 窄峰 · Slurm 1234 · Spike-in"});
      for(const item of ["lib0 · 已过滤 Spike-in","control0 · 已过滤 Spike-in"]) {
        await frame.getByRole("checkbox",{name:item,exact:true}).check();
      }
      await frame.locator("#track-draw").click();
      await frame.locator("#track-exports").waitFor();
      const revised = await frame.locator("#peak-rule-list").innerText();
      assert.match(revised,/窄峰/);
      assert.match(revised,/宽峰/);
      const svg = p.waitForEvent("download");
      await frame.locator("#track-svg").click();
      const comparison = fs.readFileSync(await (await svg).path(),"utf8");
      assert.ok(comparison.includes("control0") && comparison.includes("Spike-in"));
      console.log("Passed normalized download, CPM/Spike-in, IgG, branch and peak-mode comparison in IGV.");
    }
    assert.deepEqual(errors,[]);
  } catch(e){
    console.error(e,errors);
    for(const id of ["matched-error","track-error","difference-content"])
      console.error(id,(await p.locator("#"+id).innerText({timeout:200}).catch(()=>"")).slice(0,350));
    await save("failed");
    process.exitCode=1;
  } finally { await browser.close(); }
})();
