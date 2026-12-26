// Check the single-file map directly from its HTML, with no server or requests.
const { chromium } = require('playwright');
const assert = require('node:assert/strict');
const fs = require('node:fs');

async function check(browser, file) {
  const page = await browser.newPage({ viewport: { width: 1160, height: 975 } });
  const errors = [];
  page.on('request', (r) => errors.push(r.url()));
  page.on('console', (m) => {
    if (m.type() === 'error') errors.push(m.text());
  });
  page.on('pageerror', (e) => errors.push(e.message));
  await page.setContent(fs.readFileSync(file, 'utf8'));
  assert.deepEqual(errors, []);
  const get = (id) => page.locator('#' + id);
  const n = await page.evaluate(() => rows.length);
  const select = (k, v) => get(k).selectOption(v);
  const widths = [320, 360, 390, 441, 735, 736, 940, 941, 1160, 1440];
  async function size(w) {
    await page.setViewportSize({ width: w, height: 940 });
    const issues = await page.evaluate(() => {
      const p = document.documentElement,
        problems = [];
      if (p.scrollWidth > innerWidth) problems.push('body');
      for (const s of ['#map', '#bars', '#counts', '#match', '#stats', '#detail']) {
        const z = document.querySelector(s);
        if (z.scrollWidth > z.clientWidth + 1) problems.push(s);
      }
      return problems;
    });
    assert.deepEqual(issues, [], file + ' width ' + w);
  }
  const question = await page.evaluate(() => {
    let checked = 0,
      links = 0,
      empty = 0;
    const errors = [];
    for (const k of ['within', 'exception']) {
      el('mode').value = k;
      el('size').value = 'all';
      filters();
      el('filter').value = 'all';
      apply();
      for (const r of rows) {
        selected = r;
        const h = r[k];
        const id = r.edit + ' ' + k;
        batch = 0;
        detail();
        if (el('name').textContent !== r.edit) errors.push(id + ' title');
        if (h.left == null) {
          if (!el('details').hidden || !el('explanation').textContent) errors.push(id + ' masked');
          empty++;
          continue;
        }
        links++;
        if (el('details').hidden || !el('readout').textContent.includes(h.left + ' and ' + h.right))
          errors.push(id + ' sites');
        if (
          h.original &&
          !el('original').textContent.includes(
            h.original
              .slice(0, 4)
              .reduce((a, b) => a + b, 0)
              .toLocaleString('en-US') + ' / ',
          )
        )
          errors.push(id + ' coverage');
        for (batch = 0; batch < 3; batch++) {
          if (batch) detail();
          const [x, y] = h.blocks[batch];
          const cells = Array.from(el('cells').querySelectorAll('tbody tr'), (tr) =>
            Array.from(tr.querySelectorAll('td'), (t) => +t.textContent),
          );
          const match = Array.from(el('match').querySelectorAll('tbody tr'), (tr) =>
            Array.from(tr.querySelectorAll('td'), (t) => +t.textContent),
          );
          const lower = [0, 1, 2, 3].map((i) => (y[i] - x[i]) * ([1, 2].includes(i) ? -1 : 1));
          const minimum = Math.max(0, Math.min(...lower), -Math.max(...lower));
          const miss = Array.from(el('match').querySelectorAll('.exception'), (t) => +t.textContent).reduce(
            (x, y) => x + y,
            0,
          );
          if (miss !== minimum) errors.push(id + ' wrong minimum');
          for (let i = 0; i < 4; i++) {
            if (cells[0][i] !== x[i] || cells[1][i] !== y[i] || cells[2][i] !== y[i] - x[i])
              errors.push(id + ' counts');
            if (
              match[i].reduce((x, y) => x + y, 0) !== x[i] ||
              match.reduce((s, t) => s + t[i], 0) !== y[i]
            )
              errors.push(id + ' margins');
          }
          if (!el('held').querySelectorAll('tbody tr')[batch].classList.contains('selected'))
            errors.push(id + ' batch');
          checked++;
        }
        batch = 0;
      }
      for (const opt of el('filter').options) {
        const f = opt.value;
        el('filter').value = f;
        apply();
        const links = new Set();
        if (!visible.length) {
          if (!el('body').hidden || el('empty').hidden) errors.push(k + f + ' no results');
          continue;
        }
        for (const name of regionNames) {
          const pick = visible.find((z) => z.window === name);
          selected = pick;
          regionRows = visible.filter((u) => u.window === name);
          draw();
          const map = el('map');
          for (const button of map.querySelectorAll('.edit')) links.add(button.dataset.edit);
          const active = map.querySelector('.edit[aria-pressed=true]');
          if (active?.dataset.edit !== pick.edit) errors.push(k + f + ' active');
          const want = regionRows.filter((u) => u[k].left != null);
          if (map.querySelectorAll('path').length !== want.length) errors.push(k + f + ' edges');
          if (
            map.querySelectorAll('.read').length !==
            new Set(want.map((u) => u[k].left + ',' + u[k].right)).size
          )
            errors.push(k + f + ' node count');
        }
        if (links.size !== visible.length) errors.push(k + f + ' rows');
      }
    }
    el('size').selectedIndex = 0;
    el('mode').selectedIndex = 0;
    batch = 1;
    filters();
    apply();
    return { checked, links, empty, errors: errors.slice(0, 4) };
  });
  assert.deepEqual(question.errors, []);
  assert.equal(question.links + question.empty, 2 * n);
  assert.equal(question.checked, 3 * question.links);
  if (n === 790) {
    assert.equal(question.links, 1146);
    assert.equal(await get('region').inputValue(), 'R04');
    assert.equal(await get('map').locator('button.edit').count(), 11);
    assert.equal(await get('map').locator('button.read').count(), 6);
    const share = page.locator('button[data-pair="991 / 1064"]');
    const all = new Set();
    for (let j = 0; j < 5; j++) {
      await share.press('Enter');
      all.add(await get('jump').inputValue());
    }
    assert.equal(all.size, 5);
    await get('next').click();
    assert.notEqual(await get('region').inputValue(), 'R04');
    await get('prev').click();
    assert.equal(await get('region').inputValue(), 'R04');
    await select('jump', 'W50-C1093A');
    assert((await get('contrast').textContent()).includes('opposite'));
    assert((await get('readout').textContent()).includes('11/14'));
    await page.locator('[data-step="2"]').click();
    assert((await get('readout').textContent()).includes('18/25'));
    await page.locator('[data-step="1"]').click();
    await page.locator('#counts summary').click();
    await page.locator('#help summary').click();
    for (const width of widths) await size(width);
    await select('mode', 'exception');
    assert.equal(await page.evaluate(() => visible.length), 2);
    await select('filter', 'crossed');
    assert(await get('empty').isVisible());
    await get('clear').click();
    assert.equal(await page.evaluate(() => visible.length), 742);
    await select('size', '2');
    await select('filter', 'all');
    assert.equal(await page.evaluate(() => visible.length), 48);
    await select('jump', 'W66-C916T');
    assert.equal(await get('size').inputValue(), '1');
    assert((await get('logic').innerText()).includes('1 draw'));
    for (const width of [320, 441, 736, 1100]) await size(width);
  } else {
    for (const width of widths) await size(width);
    if (n === 4 && (await page.evaluate(() => byEdit.has('test-reverse')))) {
      await select('jump', 'test-incomplete');
      assert(await get('details').isHidden());
      await select('jump', 'test-lost');
      assert((await get('explanation').textContent()).includes('differ'));
      await select('jump', 'test-reverse');
      assert((await get('original').textContent()).includes('unknown'));
    }
  }
  await page.close();
  assert.deepEqual(errors, []);
  console.log(
    n +
      ' edits, ' +
      question.links +
      ' choices, ' +
      question.checked +
      ' count tables, ' +
      widths.length +
      ' widths · zero requests',
  );
}
(async () => {
  assert(process.argv.length > 2, 'Supply a changes.html or explore.html path');
  const browser = await chromium.launch({
    headless: true,
    executablePath: process.env.ATLAS_CHROMIUM,
    args: ['--disable-dev-shm-usage'],
  });
  try {
    for (const file of process.argv.slice(2)) await check(browser, file);
  } finally {
    await browser.close();
  }
})().catch((e) => {
  console.error(e);
  process.exitCode = 1;
});
