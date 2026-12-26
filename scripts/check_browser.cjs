// Optional browser check for a local report. No web server or external assets.
const { chromium } = require('playwright');
const fs = require('node:fs');
const assert = require('node:assert/strict');
const path = require('node:path');

async function inspect(browser, filename) {
  const page = await browser.newPage();
  const issues = [];
  page.on('pageerror', (err) => issues.push(err.message));
  page.on('console', (msg) => {
    if (msg.type() === 'error') issues.push(msg.text());
  });
  page.on('request', (req) => issues.push('Unexpected network request ' + req.resourceType()));
  await page.setContent(fs.readFileSync(filename, 'utf8'), { waitUntil: 'load' });
  await page.waitForSelector('h1', { timeout: 5000 });
  const dir = path.dirname(filename);
  const read = async (id) => page.locator(id).innerText();
  const size = async (width) => {
    await page.setViewportSize({ width, height: 840 });
    assert(
      await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth),
      'Page overflow at ' + width,
    );
    assert(
      await page.evaluate(() =>
        Array.from(document.querySelectorAll('nav button')).every(
          (b) => b.clientWidth >= b.scrollWidth,
        ),
      ),
      'Clipped tab',
    );
  };
  const native = await page.evaluate(() => ({
    portable: !!data.portable,
    sources: channels.slice(),
    edits: unique.slice(0, 10),
    count: unique.length,
    plan: data.decisions.filter((d) => d.decision === 'priority').length,
  }));
  const tab = async (target) => page.locator('[data-tab="' + target + '"]').click();
  await page.locator('#guide').click();
  assert.equal(await page.locator('#explain').isVisible(), true);
  await page.locator('#guide').click();
  await page.fill('#search', 'no such edit');
  assert.equal(await page.locator('#view').isVisible(), false);
  await page.fill('#search', '');
  if (native.plan) {
    await page.selectOption('#scope', 'priority');
    assert.equal(await page.locator('#list button').count(), native.plan);
    await page.selectOption('#scope', 'all');
  }
  if (native.count === 790) {
    await page.selectOption('#scope', 'paired');
    assert.equal(await page.locator('#list button').count(), 8);
    assert.match(await read('#list'), /W04-C1211G/);
    await page.selectOption('#scope', 'masked');
    assert.equal(await page.locator('#list button').count(), 0);
    assert.equal(await page.locator('#view').isVisible(), false);
    await page.selectOption('#scope', 'bracketed');
    assert.equal(await page.locator('#list button').count(), 28);
    await page.selectOption('#scope', 'quiet');
    assert.equal(await page.locator('#list button').count(), 5);
    await page.selectOption('#scope', 'links');
    assert.equal(await page.locator('#list button').count(), 118);
    await page.selectOption('#scope', 'all');
  }
  if (native.portable) {
    await page.selectOption('#scope', 'paired');
    assert.equal(await page.locator('#list button').count(), 1);
    assert.match(await read('#list'), /Only paired flanks/);
    assert.equal(await read('h1'), 'R01-C930A');
    await page.locator('#flankCheck summary').click();
    assert.match(await read('#flankCheck'), /Only paired flanks reach/);
    assert.match(await read('#flankCheck'), /11\.7 pp/);
    await page.selectOption('#scope', 'all');
  }
  let inspected = 0;
  for (const source of native.sources) {
    if (native.sources.length > 1) await page.selectOption('#source', source);
    for (const name of native.edits.slice(0, native.portable ? 10 : 3)) {
      await page.fill('#search', name);
      // An exact name can also be a prefix of a multi-substitution label.
      const index = await page.evaluate((name) => matching.findIndex((t) => t.edit === name), name);
      assert(index >= 0);
      await page.locator('#list button').nth(index).click();
      assert.equal(await read('h1'), name);
      await tab('groups');
      const h = await page.evaluate(() => ({
        n: current.map.groups.length,
        changes: current.changes,
        pairs: current.pairs.examples.length,
        total: current.sites.length,
        peers: records.filter((q) => q.source === current.source && q.window === current.window)
          .length,
      }));
      if (h.n) {
        assert.equal(await page.locator('.groupRow').count(), 4);
        await page.locator('details summary').first().click();
        assert.equal(await page.locator('details').first().locator('tbody tr').count(), 8);
        await page.locator('#flankCheck summary').click();
        const actual = await page.locator('#flankCheck tbody tr').allTextContents();
        const expected = await page.evaluate(() => {
          const cuts = [current.map.distance, ...Object.values(current.stress || {})];
          return cuts.map((d) =>
            d.flanks.crosses ? 'Only paired' : d.low >= 0.1 ? 'Either method' : 'Neither',
          );
        });
        assert.deepEqual(
          actual.map((s, i) => s.endsWith(expected[i])),
          expected.map(() => true),
        );
        await size(320);
      }
      if (h.total) {
        await page.locator('#strip').press('ArrowRight');
        assert.match(await read('#tip'), /Position/);
        if (h.n) {
          const at = (await read('#tip')).split(' · ')[0];
          assert.equal(await page.locator('#profileGroup option').count(), 5);
          for (const key of ['HH', 'HL', 'LH', 'LL', '']) {
            await page.selectOption('#profileGroup', key);
            assert.equal((await read('#tip')).split(' · ')[0], at);
            if (key) {
              assert.match(await read('#profileFigure'), /definite members/);
              const correct = await page.evaluate((state) => {
                const group = current.map.groups.find((g) => g.state === state);
                const points = profileEntries(current, group).filter((s) => s.keep);
                if (!points.length || points.length !== group.wt.profile.length) return false;
                return points.every((p, i) =>
                  ['wt', 'alt'].every((k) => {
                    const [positive, called, extra0, extra1] = group[k].profile[i];
                    const n = group[k].definite;
                    if (n < 5) return p[k].lo == null && p[k].hi == null;
                    return (
                      Math.abs(p[k].lo * (n + extra0) - positive) < 1e-9 &&
                      Math.abs((1 - p[k].hi) * (n + extra1) - (called - positive)) < 1e-9
                    );
                  }),
                );
              }, key);
              assert(correct);
            }
          }
          await page.selectOption('#profileGroup', 'LH');
          await page.locator('#strip').press('End');
          assert(
            (await read('#tip')).startsWith(
              'Position ' + (await page.evaluate(() => current.sites.at(-1).position)),
            ),
          );
          await page.locator('#strip').press('Home');
          assert(
            (await read('#tip')).startsWith(
              'Position ' + (await page.evaluate(() => current.sites[0].position)),
            ),
          );
        }
      }
      if (native.portable) assert.equal(await page.locator('#files a').count(), 0);
      else
        for (const link of await page
          .locator('#files a')
          .evaluateAll((nodes) => nodes.map((a) => a.getAttribute('href')))) {
          assert(fs.existsSync(path.join(dir, link)), 'Broken export link ' + link);
        }
      for (const width of [320, 390, 768, 1024, 1440]) await size(width);
      await tab('agreements');
      if (h.pairs) {
        assert.equal(await page.locator('#pairExample tbody').first().locator('tr').count(), 5);
        await page.selectOption('#pairSelect', String(h.pairs - 1));
        const left = await page.evaluate(() => current.pairs.examples.at(-1).left);
        assert((await read('#pairExample')).includes(String(left)));
        await page.locator('#evidenceSummary summary').click();
        assert.equal(await page.locator('#evidenceSummary tbody tr').count(), 4);
        await page.locator('#pairEvidence summary').click();
        const bodies = page.locator('#pairEvidence tbody');
        const changes = await bodies.first().locator('tr').allTextContents();
        const ex = await page.evaluate(() => current.pairs.examples.at(-1));
        assert.equal(changes.length, 4);
        ex.evidence.forEach((row, i) =>
          row.forEach((interval) => {
            if (!interval) assert(changes[i].includes('Unresolved'));
            else interval.forEach((v) => assert(changes[i].includes((100 * v).toFixed(1) + ' pp')));
          }),
        );
        const groups = await bodies.last().locator('tr').evaluateAll((rows) =>
          rows.map((row) => Array.from(row.cells).slice(1).map((td) => Number(td.textContent.replaceAll(',', '')))),
        );
        assert.deepEqual(groups, [ex.wt, ex.alt].map(([a,b,c,d]) => [a+b+c+d, c+d, b+d]));
        await size(320);
        await page.locator('#pairEvidence summary').click();
        await page.locator('#evidenceSummary summary').click();
        const checks = await page.evaluate(() => current.pairs.repeat);
        if (checks) {
          await page.locator('#pairRepeat summary').click();
          const text = await page.locator('#pairRepeat tbody tr').allTextContents();
          assert.equal(text.length, 4);
          checks.forEach((z, i) => {
            if (z.left == null) assert(text[i].includes('No pilot pick'));
            else {
              assert(text[i].includes(z.left + ' / ' + z.right));
              for (const key of ['pilot_delta', 'second_delta', 'third_delta']) {
                if (z[key] != null) assert(text[i].includes((100*z[key]).toFixed(1) + ' pp'));
              }
            }
          });
          await size(320);
          await page.locator('#pairRepeat summary').click();
        } else assert.equal(await page.locator('#pairRepeat').count(), 0);
        await page.locator('#pairingInfo summary').click();
        assert.match(await read('#pairingInfo'), /Together %/);
        const examples = await page.evaluate(() => {
          const p = current.pairs.examples.at(-1);
          return [p.wt, p.alt, p.original_observed].filter(Boolean);
        });
        const comparisons = await page.locator('#pairingInfo tbody tr').allTextContents();
        assert.equal(comparisons.length, examples.length);
        for (let j = 0; j < examples.length; j++) {
          const [a,b,c,d] = examples[j];
          const n = a*d + b*c;
          const percent = n ? (100*(a*d/n)).toFixed(1)+'%' : '—';
          assert(comparisons[j].includes(percent));
        }
        await page.locator('#pairingInfo summary').click();
      }
      await size(320);
      await tab('coverage');
      assert.equal(await page.locator('#body .scroll').last().locator('tbody tr').count(), h.total);
      for (const width of await page.locator('#footWidth option').allTextContents()) {
        const w = parseInt(width);
        await page.selectOption('#footWidth', String(w));
        const input = page.locator('#footStart');
        for (const at of [
          Number(await input.getAttribute('min')),
          Number(await input.getAttribute('max')),
        ]) {
          await input.fill(String(at));
          await input.press('Tab');
          const truth = await page.evaluate(
            ([width, start]) => {
              const counts = (which) =>
                current.sites.filter(
                  (s) => s[which] && s.position >= start && s.position < start + width,
                ).length;
              return [counts('wt'), counts('alt'), ...(originalFor(current) ? [counts('wt')] : [])];
            },
            [w, at],
          );
          const screen = (
            await page.locator('#placement tbody td:nth-child(2)').allTextContents()
          ).map(Number);
          assert.deepEqual(screen, truth);
        }
      }
      await size(390);
      await tab('window');
      assert.equal(await page.locator('#editsHere button').count(), h.peers);
      await page.locator('#editsHere button').last().click();
      assert.equal(await page.locator('[data-tab="groups"]').getAttribute('aria-pressed'), 'true');
      await size(1280);
      inspected++;
    }
  }
  if (native.portable && process.env.ATLAS_SCREENSHOT) {
    const file = process.env.ATLAS_SCREENSHOT;
    assert(!fs.existsSync(file), 'Use a new screenshot path');
    await size(1180);
    await page.setViewportSize({ width: 1180, height: 876 });
    await page.fill('#search', '');
    await page.locator('#list button').filter({ hasText: 'R01-G922T' }).first().click();
    await page.evaluate(() => {
      window.scrollTo(0, 0);
      document.getElementById('list').scrollTo(0, 0);
    });
    await page.mouse.move(0, 0);
    await page.screenshot({ path: file });
    if (process.env.ATLAS_PROFILE_SCREENSHOT) {
      const profile = process.env.ATLAS_PROFILE_SCREENSHOT;
      assert(!fs.existsSync(profile));
      await page.selectOption('#profileGroup', 'HH');
      await page.locator('.profile-control').locator('..').screenshot({ path: profile });
    }
    if (process.env.ATLAS_MASK_SCREENSHOT) {
      const mask = process.env.ATLAS_MASK_SCREENSHOT;
      assert(!fs.existsSync(mask));
      await page.locator('.stress').screenshot({ path: mask });
    }
  }
  assert.deepEqual(issues, []);
  console.log(
    path.basename(filename),
    inspected,
    'edits inspected, all tabs, no network requests or rendering errors',
  );
  await page.close();
}
(async () => {
  const files = process.argv.slice(2);
  assert(files.length, 'Pass one or more local report files');
  const browser = await chromium.launch({
    headless: true,
    executablePath: process.env.ATLAS_CHROMIUM || undefined,
  });
  try {
    for (const f of files) await inspect(browser, f);
  } finally {
    await browser.close();
  }
})().catch((e) => {
  console.error(e);
  process.exitCode = 1;
});
