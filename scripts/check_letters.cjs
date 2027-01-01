// Optional browser check of the standalone archive. No server and no external requests.
const { chromium } = require('playwright');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
async function check(browser, file) {
  const page = await browser.newPage({ viewport: { width: 1160, height: 900 } });
  const errors = [];
  page.on('request', (r) => errors.push(r.url()));
  page.on('pageerror', (e) => errors.push(e.message));
  page.on('console', (m) => {
    if (m.type() === 'error') errors.push(m.text());
  });
  await page.setContent(fs.readFileSync(file, 'utf8'));
  const get = (id) => page.locator('#' + id);
  const ready = () =>
    page.waitForFunction(() => !current?.blocks || Number($('panel').dataset.ready) === serial);
  await ready();
  assert.equal(await get('heading').textContent(), 'R01 · Base 923');
  assert.match(await get('answer').textContent(), /\+31\.6 points/);
  assert.match(await get('bound').textContent(), /-8\.4 to \+60\.3/);
  assert.match(await get('original').textContent(), /100 of 146/);
  const size = async (w) => {
    await page.setViewportSize({ width: w, height: 930 });
    const wrong = await page.evaluate(async () => {
      await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
      const missing = [];
      if (document.documentElement.scrollWidth > innerWidth) missing.push('body');
      for (const k of [
        'primary',
        'panel',
        'validation',
        'picker',
        'network',
        'bars',
        'tabs',
        'choices',
        'help',
      ]) {
        if ($(k).scrollWidth > $(k).clientWidth + 1) missing.push(k);
      }
      if (!$('body').hidden) {
        const a = $('network').querySelector('svg').getBoundingClientRect();
        for (const t of $('network').querySelectorAll('text')) {
          let b = t.getBoundingClientRect();
          if (b.left < a.left - 0.5 || b.right > a.right + 0.5) missing.push('label ' + t.textContent);
        }
      }
      if (!$('error').hidden) missing.push($('error').textContent);
      return missing;
    });
    assert.deepEqual(wrong, [], 'Layout at ' + w + 'px, ' + wrong.join(' '));
  };
  await get('table').locator('summary').click();
  for (const w of [320, 360, 491, 570, 740, 741, 900, 951, 1180, 1440]) await size(w);
  await page.locator('#choices button').last().click();
  assert.match(await get('caption').textContent(), /151\/320/);
  await get('all').click();
  assert.equal(await get('all').isDisabled(), true);
  await page.locator('[data-name="second"]').click();
  assert.match(await get('answer').textContent(), /\+26\.6 points/);
  await get('query').fill('R04-1107');
  await ready();
  assert.match(await get('checkmore').textContent(), /Missing T1107A/);
  await get('left').selectOption('1088');
  await get('right').selectOption('1228');
  await get('inspect').click();
  await ready();
  assert.equal(await get('grade').textContent(), 'Manual inspection');
  assert.match(await get('question').textContent(), /1088 and 1228/);
  await get('restore').click();
  await ready();
  assert.match(await get('question').textContent(), /1117 and 1228/);
  await get('query').fill('no_match');
  assert.ok(await get('empty').isVisible());
  await get('reset').click();
  await ready();
  await get('status').selectOption('more');
  await ready();
  assert.equal(await page.locator('#list button').count(), 29);
  await get('status').selectOption('single');
  await ready();
  assert.equal(await page.locator('#list button').count(), 310);
  assert.equal(await get('body').isVisible(), false);
  await get('status').selectOption('repeated');
  await ready();
  await get('next').click();
  await ready();
  assert.match(await get('heading').textContent(), /924/);
  await get('reset').click();
  await ready();
  const stats = await page.evaluate(async () => {
    const summary = { scored: 0, single: 0, repeated: 0, steps: 0, manual: 0, matched: 0 };
    for (const r of rows) {
      if (!r.blocks) {
        summary.single++;
        continue;
      }
      current = r;
      await inspect(r.lead, false);
      if ($('grade').textContent !== words[r.status]) throw new Error('wrong grade');
      summary.scored++;
      if (r.status === 'repeated') summary.repeated++;
      if (r.reserve.n) summary.matched++;
      for (const k of Object.keys(stageMap)) {
        chooseBatch(k);
        summary.steps++;
        if ($('bars').children.length !== record.h.length) throw new Error('missing version');
        for (let i = 0; i < record.h.length; ++i) {
          const h = record.h[i],
            n = sum(h);
          if (n !== (k === 'reserve' ? r.reserve.n : 64)) throw new Error('wrong depth');
          const j = $('cells').querySelectorAll('tbody tr')[i].children;
          if (!h.slice(0, 4).every((v, c) => Number(j[c + 1].textContent) === v))
            throw new Error('categories');
          const lo = separate(h),
            b = agree(h);
          if (lo[0] > b[0] || lo[1] < b[1]) throw new Error('incompatible bounds');
        }
      }
      const p = [r.sites[0], r.sites[r.sites.length - 1]];
      await inspect(p, true);
      summary.manual++;
      if (stageMap.reserve || !manual || $('grade').textContent !== 'Manual inspection')
        throw new Error('changed selection');
    }
    return summary;
  });
  assert.deepEqual(stats, { scored: 195, single: 310, repeated: 3, steps: 614, manual: 195, matched: 29 });
  await page.evaluate(() => {
    pick(rows[0]);
    pick(rows.find((x) => x.site === 924 && x.window === 'R01'));
    pick(rows.find((x) => x.site === 923 && x.window === 'R01'));
  });
  await ready();
  assert.match(await get('answer').textContent(), /\+31\.6 points/);
  assert.equal(await get('error').isVisible(), false);
  assert.deepEqual(errors, []);
  await page.close();
  console.log('Offline letters map', stats);
}
async function main() {
  const browser = await chromium.launch({
    headless: true,
    ...(process.env.ATLAS_CHROMIUM ? { executablePath: process.env.ATLAS_CHROMIUM } : {}),
  });
  try {
    await check(browser, process.argv[2] || path.resolve(__dirname, '../letters/explore.html'));
  } finally {
    await browser.close();
  }
}
main().catch((e) => {
  console.error(e);
  process.exitCode = 1;
});
