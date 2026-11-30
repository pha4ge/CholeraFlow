/* Focused branding and overview regression against the actual offline report.
 * Development only; no browser code is included in the generated report.
 *
 * NODE_PATH=/tmp/cf-browser/node_modules node tests/browser/report_brand_checks.cjs \
 *   /tmp/choleraflow-continuation/current.html /tmp/choleraflow-continuation/brand-browser
 *
 * If REPORT is absent, the real render_demo_report.py generates it first. The
 * checked-in example is never overwritten by this test.
 */
const assert = require('node:assert/strict');
const fs = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const {spawnSync} = require('node:child_process');
const {pathToFileURL} = require('node:url');
const {chromium} = require('playwright-core');

const repo = path.resolve(__dirname, '../..');
const report = path.resolve(process.argv[2] || path.join(os.tmpdir(), 'choleraflow-continuation/current.html'));
const out = path.resolve(process.argv[3] || path.join(os.tmpdir(), 'choleraflow-continuation/brand-browser'));
const slots = ['cf-brand-logo', 'cf-brand-emblem', 'cf-hero-eyebrow-mark', 'cf-print-logo', 'cf-hero-emblem'];

function ensureReport() {
  if (fs.existsSync(report)) return;
  fs.mkdirSync(path.dirname(report), {recursive: true});
  const prepared = path.join(os.tmpdir(), 'choleraflow-report-venv/bin/python');
  const python = process.env.CF_REPORT_PYTHON || (fs.existsSync(prepared) ? prepared : 'python3');
  const run = spawnSync(python, ['scripts/render_demo_report.py', '--output', report], {cwd: repo, encoding: 'utf8'});
  assert.equal(run.status, 0, 'real report generation: ' + (run.stderr || run.stdout));
  assert.ok(fs.statSync(report).size > 0, 'the generator produced a report');
}

(async () => {
  ensureReport();
  fs.mkdirSync(out, {recursive: true});
  let browser;
  try {
    try { browser = await chromium.launch({channel: 'chrome', headless: true, timeout: 25000}); }
    catch (error) { browser = await chromium.launch({headless: true, timeout: 25000}); }
    const context = await browser.newContext({offline: true, reducedMotion: 'reduce',
      viewport: {width: 1440, height: 1000}, acceptDownloads: true});
    const page = await context.newPage();
    const requests = [], errors = [];
    page.on('request', request => {
      if (!/^(file|data|blob|about):/.test(request.url())) requests.push(request.url());
    });
    page.on('pageerror', error => errors.push(error.message));
    page.on('console', message => { if (message.type() === 'error') errors.push(message.text()); });
    await page.goto(pathToFileURL(report).href, {waitUntil: 'load'});
    await page.waitForFunction(() => window.CF && window.CF.ready);
    await page.evaluate(() => window.CF.setTheme('light'));
    assert.equal(await page.locator('html').getAttribute('data-theme'), 'light');

    const images = await page.evaluate(async classes => {
      const result = [];
      for (const cls of classes) {
        const nodes = Array.from(document.querySelectorAll('img.' + cls));
        if (nodes.length !== 1) throw new Error('Expected one image in branding slot ' + cls);
        const img = nodes[0];
        await img.decode();
        result.push({slot: cls, embedded: /^data:image\/png;base64,/.test(img.src),
          complete: img.complete, width: img.naturalWidth, height: img.naturalHeight});
      }
      return result;
    }, slots);
    assert.equal(images.length, 5);
    images.forEach(img => assert.ok(img.embedded && img.complete && img.width > 0 && img.height > 0,
      img.slot + ': valid embedded PNG'));
    assert.equal(await page.locator('.cf-brand-logo').isVisible(), true, 'expanded sidebar uses the supplied wordmark');
    await page.screenshot({path: path.join(out, 'overview-light.png'), fullPage: true});

    // Collapsing uses the emblem and retains a reachable home link.
    await page.locator('[data-cf-action="collapse-sidebar"]').click();
    await page.waitForFunction(() => document.documentElement.classList.contains('cf-rail'));
    assert.equal(await page.locator('.cf-brand-logo').isVisible(), false);
    assert.equal(await page.locator('.cf-brand-emblem').isVisible(), true);
    const collapsed = await page.evaluate(() => {
      const image = document.querySelector('.cf-brand-emblem').getBoundingClientRect();
      const sidebar = document.querySelector('#cf-sidebar').getBoundingClientRect();
      return {width: image.width, height: image.height,
        contained: image.left >= sidebar.left && image.right <= sidebar.right};
    });
    assert.ok(collapsed.contained && collapsed.width >= 32 && collapsed.height >= 24,
      'collapsed emblem remains legible and contained');
    await page.evaluate(() => window.CF.go('samples'));
    await page.waitForFunction(() => window.CF.state.page === 'samples');
    const home = page.locator('.cf-brand-home');
    await home.focus();
    assert.match(await home.getAttribute('title'), /CholeraFlow/);
    await home.press('Enter');
    await page.waitForFunction(() => window.CF.state.page === 'overview');
    await page.screenshot({path: path.join(out, 'overview-collapsed.png')});
    await page.locator('[data-cf-action="collapse-sidebar"]').click();
    await page.waitForFunction(() => !document.documentElement.classList.contains('cf-rail'));

    // A keyboard-selected evidence row opens its unchanged sample record.
    const row = page.locator('#overview-evidence .cf-ev-hit').first();
    assert.equal(await row.getAttribute('role'), 'button');
    assert.equal(await row.getAttribute('tabindex'), '0');
    const id = await row.getAttribute('data-cf-sample');
    await row.focus();
    assert.match(await row.getAttribute('aria-label'), /Press Enter to open/);
    await row.press('Enter');
    assert.equal(await page.locator('#cf-drawer').isVisible(), true);
    assert.equal((await page.locator('#cf-drawer-title').innerText()).trim(), id);
    const tabCount = await page.locator('#cf-drawer [role="tab"]').count();
    assert.ok(tabCount >= 6, 'drawer offers structured source record categories');
    await page.locator('#cf-drawer [role="tab"]').last().click();
    assert.match(await page.locator('#cf-drawer').innerText(), /SHA-256|checksum|Provenance|Source/i);
    await page.screenshot({path: path.join(out, 'overview-row-details.png')});
    await page.keyboard.press('Escape');
    assert.equal(await page.locator('#cf-drawer').isVisible(), false);

    // Test the actual SVG action/download, not only an export container.
    const svgButton = page.locator('#overview-evidence button[aria-label^="Download SVG"]');
    assert.equal(await svgButton.count(), 1);
    const [download] = await Promise.all([page.waitForEvent('download'), svgButton.click()]);
    const svgPath = path.join(out, download.suggestedFilename());
    await download.saveAs(svgPath);
    const svgText = fs.readFileSync(svgPath, 'utf8');
    const exportState = await page.evaluate(text => {
      const xml = new DOMParser().parseFromString(text, 'image/svg+xml');
      return {error: xml.querySelector('parsererror')?.textContent || null,
        title: xml.querySelector('title')?.textContent,
        unsafe: Boolean(xml.querySelector('script, foreignObject')),
        samples: Array.from(xml.querySelectorAll('[data-cf-sample]')).map(node => node.getAttribute('data-cf-sample'))};
    }, svgText);
    assert.equal(exportState.error, null, 'evidence SVG is valid standalone XML');
    assert.equal(exportState.unsafe, false);
    assert.match(exportState.title, /Cohort evidence matrix/);
    assert.ok(exportState.samples.includes(id), 'SVG preserves the selected row identifier');
    const csvState = await page.evaluate(() => {
      const rows = window.CF.figureCsv(document.getElementById('overview-evidence'));
      return {header: rows[0], ids: rows.slice(1).map(row => row[0]), expected: window.CF.sampleIds};
    });
    assert.equal(csvState.header[0], 'sample_id');
    assert.deepEqual(csvState.ids.slice().sort(), csvState.expected.slice().sort(), 'full evidence export preserves all rows');

    await page.evaluate(() => window.scrollTo(0, 0));
    await page.evaluate(() => window.CF.setTheme('dark'));
    assert.equal(await page.locator('html').getAttribute('data-theme'), 'dark');
    await page.screenshot({path: path.join(out, 'overview-dark.png'), fullPage: true});
    await page.emulateMedia({media: 'print'});
    const print = await page.evaluate(() => {
      const rgb = value => (value.match(/[\d.]+/g) || []).slice(0, 3).map(Number);
      const lum = value => {
        const parts = rgb(value).map(x => { const s = x / 255; return s <= 0.04045 ? s / 12.92 : Math.pow((s + 0.055) / 1.055, 2.4); });
        return parts[0] * 0.2126 + parts[1] * 0.7152 + parts[2] * 0.0722;
      };
      return {theme: document.documentElement.dataset.theme,
        panels: Array.from(document.querySelectorAll('.cf-hero-facts > div')).map(panel => {
          const background = getComputedStyle(panel).backgroundColor;
          const text = Array.from(panel.querySelectorAll('dt, dd')).map(node => {
            const colour = getComputedStyle(node).color; const l1 = lum(colour), l2 = lum(background);
            return {colour, contrast: (Math.max(l1, l2) + 0.05) / (Math.min(l1, l2) + 0.05)};
          });
          return {background, text};
        }),
        logoDisplay: getComputedStyle(document.querySelector('.cf-print-logo')).display,
        logoWidth: document.querySelector('.cf-print-logo').getBoundingClientRect().width};
    });
    assert.equal(print.theme, 'dark', 'printing does not silently change the selected screen theme');
    assert.equal(print.panels.length, 6);
    print.panels.forEach(panel => {
      assert.equal(panel.background, 'rgb(255, 255, 255)', 'dark-theme print identity panel is white');
      panel.text.forEach(text => assert.ok(text.contrast >= 4.5, 'print fact text has AA contrast: ' + text.contrast));
    });
    assert.notEqual(print.logoDisplay, 'none');
    assert.ok(print.logoWidth > 150, 'primary logo is visible at a useful print size');
    assert.equal(await page.locator('.cf-print-logo').isVisible(), true);
    await page.screenshot({path: path.join(out, 'overview-dark-print.png')});

    await page.emulateMedia({media: 'screen'});
    await page.evaluate(() => window.CF.setTheme('light'));
    await page.setViewportSize({width: 390, height: 844});
    await page.evaluate(() => window.scrollTo(0, 0));
    assert.equal(await page.evaluate(() => document.documentElement.scrollWidth > innerWidth + 1), false,
      'mobile overview fits while scientific matrices retain their own scroll region');
    await page.screenshot({path: path.join(out, 'overview-mobile.png'), fullPage: true});
    await page.locator('[data-cf-action="toggle-sidebar"]').click();
    assert.equal(await page.locator('.cf-brand-logo').isVisible(), true, 'mobile navigation retains the wordmark');
    await page.screenshot({path: path.join(out, 'overview-mobile-navigation.png')});

    assert.deepEqual(requests, [], 'no external requests while offline');
    assert.deepEqual(errors, [], 'no script or console errors');
    const result = {report, browser: 'chromium', pngSlots: images, evidenceSample: id,
      drawerTabs: tabCount, svgBytes: Buffer.byteLength(svgText), print,
      externalRequests: requests, screenshots: fs.readdirSync(out).filter(name => name.endsWith('.png'))};
    fs.writeFileSync(path.join(out, 'brand-results.json'), JSON.stringify(result, null, 2));
    console.log(JSON.stringify({browser: 'chromium', pngSlots: images.length, drawerTabs: tabCount,
      svgBytes: Buffer.byteLength(svgText), externalRequests: requests.length, screenshots: result.screenshots}, null, 2));
    await context.close();
  } finally {
    if (browser) await browser.close();
  }
})().catch(error => { console.error(error); process.exitCode = 1; });
