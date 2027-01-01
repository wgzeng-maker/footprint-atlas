// Browser audit for the stand-alone network. All navigation stays in memory.
const { chromium } = require('playwright');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const errors = [];
async function load(browser, file) {
  const page = await browser.newPage({ viewport: { width: 1160, height: 860 } });
  page.on('pageerror', (e) => errors.push(e.message));
  page.on('request', (r) => errors.push(r.url()));
  page.on('console', (m) => {
    if (m.type() === 'error') errors.push(m.text());
  });
  await page.setContent(fs.readFileSync(file, 'utf8'));
  const get = (id) => page.locator('#' + id);
  const ready = async () => {
    await page.waitForFunction(
      () =>
        !$('error').hidden ||
        $('layout').hidden ||
        !edit?.blocks ||
        Number($('detail').dataset.ready) === serial,
      null,
      { timeout: 8000 },
    );
    assert.equal(await get('error').isVisible(), false, await get('error').textContent());
    assert.deepEqual(errors, []);
  };
  await ready();
  return { page, get, ready };
}
async function width(page, px) {
  await page.setViewportSize({ width: px, height: 880 });
  const broken = await page.evaluate(async () => {
    await new Promise((r) => requestAnimationFrame(() => requestAnimationFrame(r)));
    const bad = [];
    if (document.documentElement.scrollWidth > innerWidth) bad.push('page');
    for (const k of [
      'layout',
      'detail',
      'data',
      'picture',
      'calls',
      'steps',
      'manual',
      'comparison',
      'trioReport',
      'coverage',
      'evidence',
      'totalsOnly',
    ])
      if ($(k).scrollWidth > $(k).clientWidth + 1) bad.push(k);
    return bad;
  });
  assert.deepEqual(broken, [], 'At ' + px + 'px, ' + broken.join(' '));
}
async function check(browser, file) {
  const { page, get, ready } = await load(browser, file);
  assert.match(await get('count').textContent(), /6 of 258/);
  assert.equal(await page.locator('#network tbody tr').count(), 23);
  assert.match(await get('totals').textContent(), /96 of 742 edits · 37 regions/);
  assert.deepEqual(
    await page.locator('#network th small').allTextContents(),
    [105, 143, 127, 147, 141, 47].map((v) => v + '/254'),
  );
  await get('example').click();
  await get('trioReport').waitFor();
  assert.equal(await get('edit').textContent(), 'R01-G922C');
  await get('reset').click();
  await ready();
  await page.locator('#network tbody tr').first().locator('td button').nth(3).click();
  await ready();
  assert.equal(await get('edit').textContent(), 'R04-A1102T');
  assert.equal(await get('grade').textContent(), 'Less agreement');
  await get('search').fill('r01-g922c');
  await ready();
  await get('links').selectOption('882 / 916');
  await ready();
  assert.match(await get('pair').textContent(), /882 and 916/);
  assert.match(await get('inside').textContent(), /193\/212 \(91.0%\).*489\/620 \(78.9%\)/);
  assert.match(await get('observed').textContent(), /110 of 146/);
  assert.match(await get('observed').textContent(), /30\/110 .*27.3%/);
  assert.match(await get('observed').textContent(), /15\/64 .*23.4%/);
  await get('observed').locator('summary').click();
  assert.match(await get('observed').textContent(), /25.6% to 31.6% across 117 molecules/);
  assert.match(await get('range').textContent(), /\+12.50 to \+78.37/);
  assert.match(await get('verdict').textContent(), /already guarantee/);
  await page.locator('#totalsOnly summary').click();
  assert.match(await get('guess').textContent(), /\+31.12/);
  await page.locator('#steps button').nth(1).click();
  assert.match(await get('verdict').textContent(), /either sequence/);
  // Rapid changes invalidate any stale asynchronous reads.
  await page.evaluate(async () => {
    await Promise.all(
      [
        [882, 916],
        [916, 985],
        [633, 970],
      ].map((p) => inspect(p)),
    );
  });
  await ready();
  assert.match(await get('range').textContent(), /-6.85 to \+79.93/);
  assert.match(await get('verdict').textContent(), /Both sequences/);
  assert.match(await get('observed').textContent(), /96 of 146/);
  await get('manual').locator('summary').click();
  await get('coverage').locator('summary').click();
  for (const w of [320, 360, 490, 539, 541, 720, 940, 941, 948, 1080, 1240, 1480]) await width(page, w);
  await get('left').selectOption('916');
  await get('right').selectOption('985');
  await get('apply').click();
  await ready();
  assert.equal(await get('grade').textContent(), 'Below cutoff');
  assert.equal(await get('steps').locator('button').count(), 3);
  assert.match(await get('result').textContent(), /The label above uses the initial checks/);
  assert.match(await get('role').textContent(), /Manually/);
  await get('search').fill('ZZZ');
  assert.equal(await get('layout').isVisible(), false);
  await get('reset').click();
  await get('filter').selectOption('outside');
  await ready();
  assert.match(await get('totals').textContent(), /^14 of 742/);
  await get('search').fill('R02-A1392T');
  await ready();
  assert.match(await get('outside').textContent(), /Only pairs outside/);
  await get('outside').locator('button').click();
  await ready();
  assert.match(await get('pair').textContent(), /1406 and 1435/);
  await width(page, 320);
  await get('reset').click();
  await get('filter').selectOption('checks');
  await ready();
  assert.match(await get('totals').textContent(), /^101 of 742/);
  await get('search').fill('R01-A923T');
  await ready();
  await get('comparison').locator('summary').click();
  const left = get('lists').locator('table').first();
  const right = get('lists').locator('table').last();
  await right.waitFor();
  assert.equal(await left.locator('.down').count(), 2);
  assert.equal(await left.locator('.up').count(), 2);
  assert.equal(await right.locator('.up').count(), 6);
  assert.equal(await right.locator('.down').count(), 0);
  for (const w of [320, 360, 540, 941, 1240]) await width(page, w);
  await left.getByRole('button', { name: /916 \/ 1230/ }).click();
  await ready();
  assert.equal(await get('grade').textContent(), 'Below cutoff');
  assert.match(await get('result').textContent(), /Less agreement.*-17.5 and -21.3/);
  await get('search').fill('');
  await get('filter').selectOption('readable');
  await ready();
  assert.match(await get('totals').textContent(), /^40 of 742/);
  await get('search').fill('R04-G1142T');
  await ready();
  assert.match(await get('readable').textContent(), /143 of 254.*47 of 254/);
  await get('links').selectOption('1088 / 1297');
  await ready();
  assert.match(await get('observed').textContent(), /47 of 254/);
  await get('readable').locator('button').click();
  await ready();
  assert.match(await get('observed').textContent(), /143 of 254/);
  assert.match(await get('pair').textContent(), /832 and 1064/);
  await width(page, 320);
  await get('reset').click();
  await get('filter').selectOption('sides');
  await ready();
  assert.match(await get('totals').textContent(), /^52 of 742 edits · 19 regions/);
  await get('filter').selectOption('again');
  await ready();
  assert.match(await get('totals').textContent(), /^14 of 742 edits · 2 regions/);
  await get('search').fill('R01-G922C');
  await ready();
  await get('trioReport').waitFor();
  assert.match(await get('trioTitle').textContent(), /916 match 889 or 1230/);
  assert.match(await get('trioBars').textContent(), /15.8%.*84.1%/);
  assert.match(await get('trioOriginal').textContent(), /16 of 71.*14.5% to 48.6%/);
  assert.match(await get('trioFlag').textContent(), /Both extra halves passed/);
  for (const w of [320, 360, 540, 941, 960, 1120, 1440]) await width(page, w);
  await get('trioSelect').selectOption('sites');
  await get('trioReport').waitFor();
  assert.match(await get('trioTitle').textContent(), /882 match 596 or 1206/);
  assert.match(await get('trioFlag').textContent(), /missed the initial cutoff.*missed the cutoff/);
  await get('trioLinks').locator('button').first().click();
  await ready();
  assert.match(await get('pair').textContent(), /596 and 882/);
  assert.equal(await get('pairView').isVisible(), true);
  await get('reset').click();
  await get('filter').selectOption('all');
  await ready();
  assert.match(await get('totals').textContent(), /^742 of 742 edits · 110 regions/);
  const counts = await page.evaluate(async () => {
    const tally = {
      links: 0,
      shown: 0,
      targets: 0,
      eligible: 0,
      options: 0,
      required: 0,
      extra: 0,
      later: 0,
      off: 0,
      need: {},
    };
    for (const w of doc.windows) {
      openWindow(w);
      if (visible.length !== w.edits.length) throw new Error(w.name);
      tally.options += w.selected.length;
      tally.required += w.required.length;
      for (const [k, r] of w.edits.entries()) {
        tally.eligible += r.pairs;
        const all = new Set(r.links.map((x) => x[2]));
        tally.targets += all.size;
        tally.off += new Set(outside(w, r).map((x) => x[2])).size;
        const row = $('network').tBodies[0].rows[k];
        for (const [j, p] of w.selected.entries()) {
          const h = r.links.find((e) => same(e, p));
          const value = h ? mark(h[2]) : p.every((i) => r.sites.includes(i)) ? '·' : '×';
          if (row.cells[j + 1].textContent !== value) throw new Error(r.edit + name(p));
        }
        for (const link of r.links) {
          const p = link.slice(0, 2);
          const cuts = [];
          for (let i = 0; i < 2; i++) {
            const a = await table(w.blocks[i], ...p.map((q) => w.sites.indexOf(q)));
            const b = await table(r.blocks[i], ...p.map((q) => r.sites.indexOf(q)));
            cuts.push(changes(a, b));
            if (assess(a, b, link[2]).need === 'none') throw new Error('Invalid threshold');
          }
          if (direction(cuts) !== (link[2] === 1 ? 'More agreement' : 'Less agreement'))
            throw new Error(r.edit + name(p));
          tally.links++;
          if (!has(w.selected, p)) continue;
          all.delete(link[2]);
          tally.shown++;
          if (!link[3]) continue;
          tally.extra++;
          const u = link[3],
            a = u.slice(0, 4),
            b = u.slice(4, 8);
          const more = await tables(w, r, p, true);
          if (!more.every(([x, y], h) => changes(x, y)[0] === u[8 + h]))
            throw new Error('Extra halves differ');
          if (sum(a) !== sum(b) || sum(u.slice(8)) !== changes(a, b)[0]) throw new Error('Additional rows');
          const tag = assess(a, b, link[2]).need;
          if (tag !== 'none') tally.later++;
          tally.need[tag] = (tally.need[tag] || 0) + 1;
        }
        if (all.size) throw new Error(r.edit + ' direction missing');
      }
    }
    return tally;
  });
  await ready();
  assert.deepEqual(counts, {
    links: 13357,
    shown: 214,
    targets: 164,
    eligible: 2610262,
    options: 78,
    required: 16,
    extra: 122,
    later: 67,
    off: 14,
    need: { sites: 3, edited: 14, both: 50, none: 55 },
  });
  console.log('Network verified', counts);
  await page.close();
}
async function checkFixture(browser, file) {
  const { get, page, ready } = await load(browser, file);
  assert.equal(await get('filter').locator('option').count(), 4);
  assert.equal(await get('example').isVisible(), false);
  await get('filter').selectOption('sides');
  await get('trioReport').waitFor();
  assert.match(await get('trioFlag').textContent(), /No extra check/);
  await get('filter').selectOption('gaps');
  await ready();
  assert.match(await get('totals').textContent(), /2 of 3/);
  await page.locator('#network tbody tr').filter({ hasText: 'a' }).locator('td button').first().click();
  await ready();
  assert.equal(await get('grade').textContent(), 'Unresolved');
  assert.match(await get('guess').textContent(), /complete calls/);
  assert.match(await get('inside').textContent(), /empty group/);
  await get('comparison').locator('summary').click();
  await get('lists').locator('table').first().waitFor();
  assert.match(await get('ranking').textContent(), /Fewer pairs qualify/);
  await width(page, 320);
  await page.getByRole('button', { name: 'Inspect tiny-c' }).click();
  await ready();
  assert.equal(await get('data').isVisible(), false);
  assert.match(await get('inventory').textContent(), /measurement sites differ/);
  await width(page, 320);
  await page.close();
  console.log('Unknown calls and altered grid verified');
}
async function main() {
  const browser = await chromium.launch({
    headless: true,
    ...(process.env.ATLAS_CHROMIUM ? { executablePath: process.env.ATLAS_CHROMIUM } : {}),
  });
  try {
    await check(browser, process.argv[2] || path.resolve(__dirname, '../compact/network.html'));
    if (process.argv[3]) await checkFixture(browser, process.argv[3]);
    assert.deepEqual(errors, []);
  } finally {
    await browser.close();
  }
}
main().catch((e) => {
  console.error(e);
  process.exitCode = 1;
});
