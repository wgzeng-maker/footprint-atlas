// Optional checks of local offline reports. No server or external requests.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const { chromium } = require('playwright');

async function inspect(browser, filename) {
  const page = await browser.newPage();
  const errors = [];
  page.on('pageerror', err => errors.push(err.message));
  page.on('console', msg => { if (msg.type() === 'error') errors.push(msg.text()); });
  page.on('request', req => errors.push('Unexpected request ' + req.resourceType()));
  await page.setContent(fs.readFileSync(filename, 'utf8'), { waitUntil: 'load' });
  assert.deepEqual(errors, []);
  const read = id => page.locator('#' + id).innerText();
  const selected = await page.evaluate(() => ({
    key: row.edit, focus: doc.focus, demo: doc.source === 'demo', size: doc.edits.length,
    region: doc.region, listed: [...document.querySelectorAll('nav button')].length,
    qualified: !!row.qualified, sample: doc.sample,
  }));
  if (selected.focus) assert.equal(selected.key, selected.focus);
  if (!selected.region) assert.equal(selected.listed, selected.size);
  assert.equal(await read('edit'), selected.key);
  if (selected.qualified) {
    await page.locator('#counts').evaluate(el => { el.parentElement.open = true; });
    await page.locator('#quality').evaluate(el => { el.parentElement.open = true; });
  }
  for (const width of [1340, 954, 820, 764, 582, 400, 320]) {
    await page.setViewportSize({ width, height: 900 });
    assert(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth),
      'Horizontal overflow at ' + width);
    const hidden = await page.evaluate(() =>
      [...document.querySelectorAll('.panel,nav button,.summary,.branch')]
        .filter(x => x.clientWidth && x.scrollWidth > x.clientWidth + 1)
        .map(x => x.id || x.className || x.dataset.key));
    assert.deepEqual(hidden, [], 'Clipping at ' + width + ' in ' + hidden);
    if (process.env.ATLAS_SCREENSHOT_DIR && (width === 1340 || width === 400)) {
      const prefix = selected.demo ? 'demo' : selected.sample ? 'excerpt' : 'scan';
      await page.screenshot({ path: path.join(process.env.ATLAS_SCREENSHOT_DIR, prefix + width + '.png'), fullPage: true });
    }
  }
  await page.setViewportSize({ width: 1260, height: 900 });
  if (selected.qualified) {
    const before = await read('branches');
    const summary = await page.locator('.summary').innerText();
    const values = await page.evaluate(() => [row.t11, row.t01, row.t10, row.n]);
    const [z,a,b,n] = values;
    const low = Math.max(0, 2*z+a+b-n), high = Math.min(z+a,z+b);
    const freq = (x, n) => n ? (100*x/n).toFixed(1) + '%' : 'unknown';
    for (const [id, count] of [['few', low], ['many', high], ['reset', z]]) {
      if (await page.locator('#' + id).isEnabled()) await page.click('#' + id);
      assert.equal(await page.inputValue('#slider'), String(count));
      assert.equal(await page.locator('.summary').innerText(), summary);
      assert.equal(await page.locator('.hypothetical').count(), z === count ? 0 : 2);
      const labels = await page.locator('.branch .value strong').allTextContents();
      assert.equal(labels[1], freq(a+z-count,n-b-z));
      assert.equal(labels[3], freq(count,z+b));
    }
    assert.equal(await read('branches'), before);
    if (selected.key === 'R02-G1404T') {
      assert.deepEqual(values,[1396,372,1041,3520]);
      assert.match(await read('coverage'), /93 of 151/);
      assert.match(await read('support'), /unresolved/);
      assert.match(await read('measured'), /19 \/ 35/);
      assert.match(await read('branches'), /allow a rise or a drop/);
      assert.match(await read('quality'), /2\.21 points/);
    }
  }
  await page.fill('#search','no-such-edit****');
  assert(await page.isVisible('#empty'));
  assert(!await page.isVisible('#case'));
  await page.fill('#search', selected.key.toLowerCase());
  assert.equal(await read('edit'), selected.key);
  await page.fill('#search','');
  if (!selected.demo) {
    if (selected.key === 'R02-G1404T') {
      await page.selectOption('#filter','informative');
      assert.equal(await page.locator('#list button').count(), 1);
      await page.selectOption('#filter','conditional');
      assert.equal(await page.locator('#list button').count(), selected.sample ? 2 : 4);
    }
    for (const status of ['no selection','did not repeat','signs only','row candidate']) {
      await page.selectOption('#filter',status);
      const expected = await page.evaluate(s => doc.edits.filter(r => r.status === s).length,status);
      assert.equal(await page.locator('#list button').count(), expected);
      if (expected) {
        await page.locator('#list button').last().click();
        assert.equal(await page.isVisible('#analysis'), status !== 'no selection');
        assert.equal(await page.isVisible('#absent'), status === 'no selection');
      }
    }
  }
  assert.deepEqual(errors, []);
  console.log(selected.size, selected.size === 1 ? 'edit,' : 'edits,', '7 sizes, counts and filters checked offline');
  await page.close();
}

(async () => {
  const files = process.argv.slice(2);
  assert(files.length, 'Provide one or more local report files');
  const browser = await chromium.launch({headless: true, executablePath:process.env.ATLAS_CHROMIUM || undefined});
  try {
    for (const f of files) await inspect(browser, f);
  } finally {
    await browser.close();
  }
})().catch(err => { console.error(err); process.exitCode = 1; });
