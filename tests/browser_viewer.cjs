// Read an existing completed comparison and exercise viewing controls without analysis requests.
const { chromium } = require("../.local/web-qa/node_modules/playwright");
const assert = require("node:assert/strict");
const path = require("node:path");

const origin = process.env.CUTTAG_TEST_URL || "http://127.0.0.1:8766";
const runId = process.env.CUTTAG_VIEWER_RUN;
if (!/^run-[0-9a-f]{12}$/.test(runId || "")) {
  throw new Error("Set CUTTAG_VIEWER_RUN to an existing local comparison run.");
}
const detailUrl = `${origin}/#history/${runId}`;

async function main() {
  const browser = await chromium.launch({
    executablePath: "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    headless: true,
    args: ["--disable-background-networking"],
  });
  const errors = [], unexpected = [];
  try {
    const context = await browser.newContext({ viewport: { width: 1440, height: 1000 }, reducedMotion: "reduce" });
    await context.route("**/*", route => {
      const request = route.request();
      if (new URL(request.url()).origin === origin && ["GET", "HEAD"].includes(request.method())) return route.continue();
      unexpected.push(`${request.method()} ${request.url()}`);
      return route.abort();
    });
    context.on("page", page => page.on("pageerror", error => errors.push(error.message)));
    const page = await context.newPage();
    const dialog = page.locator("#result-viewer"), body = page.locator("#result-viewer-body");
    const result = page.locator("#history-run-content");
    const snapshot = name => process.env.CUTTAG_VIEWER_QA_DIR &&
      page.screenshot({ path: path.join(process.env.CUTTAG_VIEWER_QA_DIR, name) });

    await page.goto(detailUrl);
    const table = result.locator(".rerun-metrics");
    await table.waitFor();
    const openTable = result.locator(".rerun-comparison").getByRole("button", { name: /^放大表格/ });
    await openTable.click();
    assert.equal(await dialog.locator("table").innerText(), await table.innerText());
    const textSize = await dialog.locator("td").first().evaluate(node => parseFloat(getComputedStyle(node).fontSize));
    await dialog.getByRole("button", { name: "放大", exact: true }).click();
    assert.ok(await dialog.locator("td").first().evaluate(node => parseFloat(getComputedStyle(node).fontSize)) > textSize);
    await snapshot("large-table.png");
    await page.keyboard.press("Escape");
    await dialog.waitFor({ state: "hidden" });
    assert.ok(await openTable.evaluate(node => document.activeElement === node));

    const staticFigure = result.locator('details[data-detail="pair-static-figure"]');
    await staticFigure.locator("summary").click();
    const source = staticFigure.locator("img");
    await source.evaluate(node => node.decode());
    await source.click();
    const image = body.locator("img");
    await page.waitForFunction(() => !!document.querySelector("#result-viewer-body img")?.style.width);
    assert.equal(await image.getAttribute("src"), await source.evaluate(node => node.currentSrc));
    await dialog.getByRole("button", { name: "原始大小" }).click();
    assert.ok(await image.evaluate(node => node.clientWidth === node.naturalWidth));
    const start = await body.evaluate(node => node.scrollLeft);
    const area = await body.boundingBox();
    await page.mouse.move(area.x + area.width / 2, area.y + area.height / 2);
    await page.mouse.down();
    await page.mouse.move(area.x + area.width / 2 - 120, area.y + area.height / 2, { steps: 6 });
    await page.mouse.up();
    assert.ok(await body.evaluate(node => node.scrollLeft) > start);
    await dialog.getByRole("button", { name: "适应窗口" }).click();
    await snapshot("large-image.png");
    await page.keyboard.press("Escape");
    await dialog.waitFor({ state: "hidden" });

    const qc = result.locator('details[data-detail="pair-original-images"]');
    await qc.locator("summary").click();
    await qc.getByRole("button", { name: "放大查看 · 目标 TSS 热图" }).click();
    await page.waitForFunction(() => !!document.querySelector("#result-viewer-body img")?.style.width);
    await dialog.getByRole("button", { name: "原始大小" }).click();
    assert.ok(await body.locator("img").evaluate(node => node.clientWidth === node.naturalWidth));
    await dialog.getByRole("button", { name: "关闭" }).click();

    const igvArea = result.locator(".igv-view-area");
    await igvArea.scrollIntoViewIfNeeded();
    const igv = await igvArea.boundingBox();
    await page.mouse.move(igv.x + igv.width - 4, igv.y + igv.height - 4);
    await page.mouse.down();
    await page.mouse.move(igv.x + igv.width - 4, igv.y + igv.height + 56, { steps: 6 });
    await page.mouse.up();
    assert.ok((await igvArea.boundingBox()).height > igv.height, "IGV 面板可向下拉高");

    const popupEvent = page.waitForEvent("popup");
    await result.getByRole("link", { name: "宽屏查看" }).click();
    const popup = await popupEvent;
    await popup.waitForURL(`${origin}/igv-view.html?run=${runId}`);
    await popup.getByRole("navigation", { name: "快捷区间" }).waitFor();
    await popup.close();

    await page.getByRole("button", { name: "分析工作台", exact: true }).click();
    await page.locator("#widen-results").waitFor();
    await page.evaluate(() => window.scrollTo(0, 0));
    const left = page.locator("#workspace-task-panel"), right = page.locator("#current-run-panel");
    const divider = page.locator("#workspace-divider");
    const leftBefore = (await left.boundingBox()).width, rightBefore = (await right.boundingBox()).width;
    const grip = await divider.boundingBox();
    await page.mouse.move(grip.x + grip.width / 2, grip.y + 33);
    await page.mouse.down();
    await page.mouse.move(grip.x + grip.width / 2 - 54, grip.y + 33, { steps: 6 });
    await page.mouse.up();
    assert.ok((await left.boundingBox()).width < leftBefore);
    assert.ok((await right.boundingBox()).width > rightBefore);
    const draggedWidth = (await left.boundingBox()).width;
    await divider.press("ArrowRight");
    assert.ok((await left.boundingBox()).width > draggedWidth);
    await page.getByRole("button", { name: "加宽结果" }).click();
    assert.equal(await left.isVisible(), false);
    await snapshot("wide-workspace.png");
    await page.getByRole("button", { name: "恢复布局" }).click();
    assert.equal(await left.isVisible(), true);

    await page.getByRole("button", { name: "运行记录", exact: true }).click();
    await page.locator("#history-content").getByRole("button", { name: /^放大表格/ }).click();
    await dialog.locator(`[data-run="${runId}"]`).click();
    await page.waitForURL(detailUrl);
    await dialog.waitFor({ state: "hidden" });

    for (const width of [390, 320]) {
      await page.setViewportSize({ width, height: 844 });
      await openTable.click();
      assert.equal(await page.evaluate(() => document.documentElement.scrollWidth > innerWidth), false);
      assert.ok(await body.evaluate(node => node.scrollWidth > node.clientWidth));
      if (width === 390) await snapshot("mobile-table.png");
      await dialog.getByRole("button", { name: "关闭" }).click();
    }
    assert.deepEqual(errors, []);
    assert.deepEqual(unexpected, []);
    console.log("通过图片缩放、拖看、表格放大、IGV 宽屏、分栏加宽和窄屏检查。仅发出本机读取请求。");
  } finally {
    await browser.close();
  }
}

main().catch(error => { console.error(error); process.exitCode = 1; });
