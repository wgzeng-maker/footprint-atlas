'use strict';
const doc = JSON.parse(document.getElementById('payload').textContent);
const $ = (id) => document.getElementById(id);
const words = {
  deferred: 'Deferred by the budget',
  unresolved: 'Incomplete pilot',
  repeated: 'Repeated in both checks',
  observed: 'Measured difference',
  failed: 'Did not repeat',
  unknown: 'Difference unresolved',
  weak: 'Below the cutoff',
  single: 'Only one substitution',
  changed: 'Different measurement grids',
  few_rows: 'Insufficient rows',
  few_sites: 'Fewer than two shared sites',
};
const reasons = {
  deferred: 'This position was outside the follow-up budget. Later rows are withheld from this map.',
  unresolved: 'The pilot could not rank this complete base. See decisions.csv in the budget report.',
  single:
    'We need a second replacement at this base to compare alternatives. This version can still be compared with the original in the single-edit report.',
  changed:
    'The opportunities for measurement differ by version. This comparison was withheld. Inspect the excluded positions below.',
  few_sites: 'Fewer than two sites passed the measurement and distance checks.',
  few_rows: 'At least one version has too few rows for this comparison.',
};
const categories = [
  'Both accessible',
  'Only right protected',
  'Only left protected',
  'Both protected',
  'Incomplete',
];
const batchName = {
  pilot: 'First batch',
  second: 'Check 1',
  third: 'Check 2',
  measured: 'Measured',
  reserve: 'Extra draws',
};
const measured = doc.source === 'measured',
  rows = doc.rows,
  cache = new WeakMap();
const sum = (h) => h.reduce((x, y) => x + y, 0),
  num = (n) => n.toLocaleString('en-US'),
  pct = (x) => (100 * x).toFixed(1) + '%';
const sign = (x) => (x > 0 ? '+' : '') + (100 * x).toFixed(1);
const mark = (r) => ['repeated', 'observed'].includes(r.status);
const el = (tag, text, parent) => {
  const z = document.createElement(tag);
  if (text != null) z.textContent = text;
  if (parent) parent.append(z);
  return z;
};
const vec = (tag, attrs, parent, text) => {
  const z = document.createElementNS('http://www.w3.org/2000/svg', tag);
  for (const [k, v] of Object.entries(attrs)) z.setAttribute(k, v);
  if (text != null) z.textContent = text;
  parent.append(z);
  return z;
};
function button(label, click, parent, pressed) {
  let u = el('button', label, parent);
  u.onclick = click;
  if (pressed != null) u.setAttribute('aria-pressed', pressed);
  return u;
}
function option(p, k, s) {
  let o = el('option', s, p);
  o.value = k;
}
function abort(error) {
  $('error').hidden = false;
  $('error').textContent = 'Unable to display these counts. ' + error.message;
}
window.addEventListener('unhandledrejection', (e) => abort(e.reason));
window.addEventListener('error', (e) => abort(e.error || e));
let current,
  subset = [],
  coords = [],
  active = '',
  pattern = -1,
  manual = false,
  serial = 0,
  record,
  stageMap;

function init() {
  if (doc.format !== 'footprint-atlas/letters/1') throw new Error('Unknown export format.');
  $('kind').textContent = measured ? 'Measured · offline' : 'Predictions · offline';
  const n = rows.filter((r) => r.blocks).length;
  for (const [count, text] of [
    [rows.length, 'bases'],
    [n, 'compared'],
    [rows.filter(mark).length, measured ? 'above cutoff' : 'repeated'],
  ]) {
    let z = el('span', null, $('totals'));
    el('b', num(count), z);
    z.append(text);
  }
  option($('status'), 'all', `All edited bases (${num(rows.length)})`);
  if (n) option($('status'), 'compared', `All comparisons (${num(n)})`);
  const extra = rows.filter((r) => r.reserve?.n).length;
  if (extra) option($('status'), 'more', `With extra draws (${num(extra)})`);
  for (const [k, label] of Object.entries(words)) {
    const size = rows.filter((r) => r.status === k).length;
    if (size) option($('status'), k, `${label} (${num(size)})`);
  }
  $('selection').textContent = measured
    ? `At each edited base, the screen picks the largest difference in agreement it can guarantee between two replacements after allowing for missing calls. The cutoff is ${doc.points} percentage points. All measurements also took part in selection. This is exploratory.`
    : `At each edited base, the first ${doc.batch_size} model draws per version select a pair of replacements and a pair of measurement sites. The largest guaranteed difference wins. A repeat needs a change of at least ${doc.points} percentage points in the original direction in all three batches. No failed pair is replaced. Extra draws, when available, were saved selectively. They do not set the result.`;
  $('safeguard').textContent =
    `The original provides context. Each comparison uses the same measurement positions across all versions at that base. The screen excludes unverified border sites${doc.guard < 0 ? '' : ` and positions within ${doc.guard} bases of the edit`}. ${doc.shared ? 'Changed grids use the intersection only.' : 'Changed measurement grids block a comparison.'}`;
  $('method').textContent =
    `The rank calculation asks whether one shared ordering of protection tendencies at each of these two sites can explain the count tables across versions by moving cutoffs. It needs complete data. Extra disagreement for four versions measures how much a simultaneous fit adds beyond fitting two versions at a time. Neither statistic establishes a biological mechanism.`;
  $('foot').textContent =
    `${doc.label}   ·   ${num(rows.reduce((n, r) => n + r.pairs, 0))} within-base pairs scanned   ·   ${doc.skipped_multiple} multibase versions set aside   ·   Zero-based positions`;
  $('query').oninput = () => filter();
  $('status').onchange = () => filter();
  $('reset').onclick = () => {
    $('query').value = '';
    $('status').value = 'all';
    filter();
  };
  $('prev').onclick = () => pick(subset[subset.indexOf(current) - 1]);
  $('next').onclick = () => pick(subset[subset.indexOf(current) + 1]);
  $('left').onchange = fillRight;
  $('inspect').onclick = () => {
    inspect([Number($('left').value), Number($('right').value)], true);
    $('readout').focus();
  };
  $('restore').onclick = () => {
    inspect(current.lead, false);
    $('readout').focus();
  };
  $('all').onclick = () => {
    pattern = -1;
    network();
  };
  current =
    rows.find((r) => mark(r) && r.reserve?.n) || rows.find(mark) || rows.find((r) => r.blocks) || rows[0];
  filter();
}
function filter() {
  let term = $('query').value.toLowerCase().trim(),
    s = $('status').value;
  subset = rows.filter(
    (r) =>
      (s === 'all' || s === r.status || (s === 'compared' && r.blocks) || (s === 'more' && r.reserve?.n)) &&
      [
        r.window,
        String(r.site),
        r.window + '-' + r.site,
        r.window + ' ' + r.site,
        ...r.versions,
        ...r.versions.map((t) => r.window + '-' + t),
      ].some((z) => z.toLowerCase().includes(term)),
  );
  subset.sort(
    (a, b) => Number(mark(b)) - Number(mark(a)) || Number(Boolean(b.blocks)) - Number(Boolean(a.blocks)),
  );
  $('nrows').textContent = `${num(subset.length)} of ${num(rows.length)} bases`;
  $('list').replaceChildren();
  for (const r of subset) {
    const b = button(`${r.window} · ${r.site}`, () => pick(r), $('list'));
    b.dataset.mark = mark(r);
    el('small', words[r.status], b);
  }
  pick(subset.includes(current) ? current : subset[0]);
}
function pick(r) {
  ++serial;
  current = r;
  const x = subset.indexOf(r);
  $('prev').disabled = x <= 0;
  $('next').disabled = x < 0 || x === subset.length - 1;
  $('panel').hidden = !r;
  $('empty').hidden = !!r;
  if (!r) return;
  const menu = $('list');
  for (let i = 0; i < menu.children.length; ++i) menu.children[i].setAttribute('aria-current', i === x);
  const b = menu.children[x];
  menu.scrollLeft += b.getBoundingClientRect().left - menu.getBoundingClientRect().left - 6;
  menu.scrollTop += b.getBoundingClientRect().top - menu.getBoundingClientRect().top - 6;
  $('heading').textContent = `${r.window} · Base ${r.site}`;
  $('body').hidden = $('validation').hidden = $('controls').hidden = !r.blocks;
  $('picker').querySelector('h3').textContent = r.blocks ? 'Inspect other sites' : 'Measurement coverage';
  if (!r.blocks) {
    $('grade').textContent = words[r.status];
    $('grade').dataset.tone = 'warn';
    $('summary').textContent = r.versions.join(' · ') + '. ' + reasons[r.status];
    coords = [];
    coverage();
    return;
  }
  inspect(r.lead, false);
}
async function unpack(f) {
  if (!cache.has(f)) {
    cache.set(
      f,
      (async () => {
        if (!globalThis.DecompressionStream)
          throw new Error('Use a current browser or the terminal report.');
        const input = Uint8Array.from(atob(f.cells), (c) => c.charCodeAt(0));
        const stream = new Blob([input]).stream().pipeThrough(new DecompressionStream('deflate'));
        const b = await new Response(stream).arrayBuffer();
        const m = f.ones.length;
        if (b.byteLength !== ((m * (m - 1)) / 2) * f.width * (f.missing.some(Boolean) ? 4 : 1))
          throw new Error('Unexpected count array length.');
        return new DataView(b);
      })(),
    );
  }
  return cache.get(f);
}
async function table(f, i, j) {
  const m = f.ones.length,
    x = f.ones[i],
    y = f.ones[j],
    rows = f.n;
  if (i < 0 || j >= m || i >= j) throw new Error('Select two retained positions in order.');
  const len = f.missing.some(Boolean) ? 4 : 1;
  const at = ((i * (2 * m - i - 1)) / 2 + j - i - 1) * len,
    view = await unpack(f);
  const get = (k) => view['getUint' + 8 * f.width]((at + k) * f.width, true);
  const d = get(len - 1),
    a = len === 4 ? get(0) : rows - x - y + d,
    b = len === 4 ? get(1) : y - d,
    c = len === 4 ? get(2) : x - d;
  let h = [
    a,
    b,
    c,
    d,
    rows - x - f.missing[i] - a - b,
    x - c - d,
    rows - y - f.missing[j] - a - c,
    y - b - d,
  ];
  h.push(rows - sum(h));
  if (Math.min(...h) < 0) throw new Error('Counts disagree.');
  return h;
}
function fillRight() {
  let t = $('right'),
    p = Number(t.value);
  t.replaceChildren();
  for (const v of current.sites) if (v > Number($('left').value)) option(t, v, v);
  if (p > Number($('left').value) && current.sites.includes(p)) t.value = p;
}
function coverage() {
  const r = current,
    gs = r.sites,
    off = r.excluded;
  $('coverage').textContent =
    `${num(gs.length)} shared sites pass the position filters. ${off.length} excluded. ${num(r.pairs)} pairs scanned. Positions run from ${r.start} to ${r.stop - 1}.`;
  const z = $('ruler');
  z.replaceChildren();
  const l = Math.min(r.start, r.site),
    h = Math.max(r.stop - 1, r.site);
  const x = (p) => 8 + ((p - l) * 684) / Math.max(1, h - l);
  const svg = vec('svg', { viewBox: '0 0 700 49' }, z);
  vec('line', { x1: 8, y1: 27, x2: 692, y2: 27, stroke: '#c8d7da', 'stroke-width': 2 }, svg);
  function tick(p, y, w, fill) {
    vec('rect', { x: x(p) - w / 2, y, width: w, height: 42 - y, fill, rx: 1 }, svg);
  }
  for (const p of gs) tick(p, 22, 2, '#567383');
  for (const [p] of off) tick(p, 15, 3, '#bb8844');
  for (const p of coords) tick(p, 6, 6, '#008371');
  vec('path', { d: `M${x(r.site) - 7} 0h14l-7 11Z`, fill: '#892c67' }, svg);
  const e = $('exclude');
  e.replaceChildren();
  el('p', `Version order   ${r.versions.join(' / ')}. Input rows   ${r.depths.join(' / ')}.`, e);
  if (!off.length) el('p', 'No candidate sites were excluded.', e);
  for (const [p, why, present] of off) {
    const txt =
      why === 'absent'
        ? 'missing in ' + r.versions.filter((t, j) => present[j] === '0').join(', ')
        : why === 'guard'
          ? 'at or near the edit'
          : 'unverified border';
    el('p', `${p} · ${txt}`, e);
  }
  el(
    'p',
    'Unmarked stretches of the ruler contain no candidate sites. Retained positions can still have missing calls. The ruler does not certify footprint detection.',
    e,
  );
  if (r.changed)
    el(
      'p',
      doc.shared
        ? 'Only the intersection is compared. Changing the grid can change interpretation.'
        : 'Grid comparison blocked.',
      e,
    );
  if (!r.blocks) return;
  $('left').replaceChildren();
  for (const p of gs.slice(0, -1)) option($('left'), p, p);
  $('left').value = coords[0];
  fillRight();
  $('right').value = coords[1];
  $('restore').disabled = !manual;
  $('use').textContent =
    `The automatic choice was ${r.lead.join(' and ')}. Inspecting another pair leaves that choice unchanged.`;
}
function moreLedger(m) {
  const h = m.halves[0].map((t, i) => [...t.map((v, k) => v + m.halves[1][i][k]), 0, 0, 0, 0, 0]);
  return { tags: m.versions, h };
}
async function inspect(pair, free) {
  const token = ++serial,
    r = current;
  coords = [...pair];
  manual = free;
  pattern = -1;
  $('body').hidden = $('validation').hidden = true;
  $('grade').textContent = free ? 'Manual inspection' : words[r.status];
  $('grade').dataset.tone = free ? 'warn' : mark(r) ? 'good' : '';
  $('summary').textContent =
    `${r.contrast[0]} versus ${r.contrast[1]} at positions ${coords[0]} and ${coords[1]}. ${free ? 'Exploratory choice.' : r.changed ? 'Shared grid only.' : ''}`;
  coverage();
  const ix = pair.map((p) => r.sites.indexOf(p));
  const ledgers = {};
  for (const name of doc.batches) {
    ledgers[name] = { tags: r.versions, h: await Promise.all(r.blocks[name].map((f) => table(f, ...ix))) };
  }
  const ref = doc.reference[r.window];
  const original = ref ? await table(ref.frame, ...pair.map((p) => ref.sites.indexOf(p))) : null;
  if (token !== serial) return;
  if (!free && r.reserve?.n) ledgers.reserve = moreLedger(r.reserve);
  stageMap = ledgers;
  $('tabs').replaceChildren();
  $('tabs').hidden = measured;
  for (const name of Object.keys(ledgers)) {
    const b = button(batchName[name], () => chooseBatch(name), $('tabs'));
    b.dataset.name = name;
  }
  $('body').hidden = $('validation').hidden = false;
  evidence(original);
  chooseBatch(ledgers.reserve ? 'reserve' : doc.batches[0]);
  $('panel').dataset.ready = String(token);
}
const agree = (h) => [h[0] + h[3], sum(h) - h[1] - h[2]];
function separate(h) {
  const [a, b, c, d, e = 0, f = 0, g = 0, k = 0] = h;
  const n = sum(h),
    x = c + d + f,
    X = n - a - b - e,
    y = b + d + k,
    Y = n - a - c - g;
  return [Math.max(0, x + y - n, n - X - Y), n - Math.max(0, x - Y, y - X)];
}
function diff(q, metric = agree) {
  const [x, y] = current.contrast.map((t) => q.h[q.tags.indexOf(t)]),
    a = metric(x),
    b = metric(y),
    n = sum(x),
    m = sum(y);
  return [(b[0] * n - a[1] * m) / (n * m), (b[1] * n - a[0] * m) / (n * m)];
}
const band = (a, b, format) => format(a) + (a === b ? '' : ' to ' + format(b));
const formatDelta = (q) => band(...diff(q), sign) + ' points';
function evidence(ref) {
  const r = current,
    m = r.reserve;
  $('checktitle').textContent = manual
    ? 'Exploratory pair'
    : measured
      ? 'Selected in the same measurements'
      : 'Did the difference repeat?';
  const panel = $('checklist');
  panel.replaceChildren();
  const first = diff(stageMap[doc.batches[0]]),
    direction = first[0] > 0 ? 1 : first[1] < 0 ? -1 : 0;
  const pass = (g) => (direction > 0 ? g[0] : direction < 0 ? -g[1] : 0) * 100 + 1e-10 >= doc.points;
  for (const [name, q] of Object.entries(stageMap)) {
    const z = el('div', null, panel);
    z.className = 'check';
    el('b', batchName[name], z);
    el('strong', formatDelta(q), z);
    el(
      'span',
      manual || measured
        ? 'Exploratory'
        : name === 'reserve'
          ? 'Separate check'
          : pass(diff(q))
            ? 'Meets cutoff'
            : 'Below cutoff',
      z,
    );
  }
  let text = `${r.contrast[1]} minus ${r.contrast[0]}. `;
  if (manual)
    text += `The original choice at ${r.lead.join(' / ')} is unchanged. These comparisons have no new holdout.`;
  else if (measured)
    text += 'We used the measurements to select the pair. There is no independent check here.';
  else {
    text += `The same direction must reach ${doc.points} percentage points in all three batches of ${doc.batch_size}. `;
    if (m?.n)
      text += `Extra draws were saved selectively. The two halves give ${m.halves.map((h) => formatDelta({ tags: m.versions, h })).join(' and ')}. They do not change the grade.`;
    else if (m)
      text +=
        'No extra check for this contrast. Missing ' +
        m.versions
          .slice(1)
          .filter((t, i) => !m.available[i + 1])
          .join(', ') +
        '.';
  }
  $('checkmore').textContent = text;
  $('original').hidden = !ref;
  if (ref) {
    const n = sum(ref),
      k = sum(ref.slice(0, 4)),
      [lo, hi] = agree(ref);
    $('original').textContent =
      `Measured original DNA · ${k} of ${n} molecules have both calls. Possible agreement is ${band(lo / n, hi / n, pct)}. No measurements of the edited DNA are available here.`;
  }
}
function role(t) {
  return t === current.contrast[0] ? 'a' : t === current.contrast[1] ? 'b' : '';
}
function chooseBatch(name) {
  active = name;
  record = stageMap[name];
  pattern = -1;
  for (const b of $('tabs').children) b.setAttribute('aria-pressed', b.dataset.name === name);
  const { tags, h } = record;
  const [a, b] = current.contrast;
  $('question').textContent = `Same state at ${coords[0]} and ${coords[1]}`;
  $('source').textContent = measured
    ? 'Observed calls'
    : name === 'reserve'
      ? 'Additional predictions'
      : 'Model predictions';
  $('answer').textContent = `${b} minus ${a}    ${formatDelta(record)}`;
  const bars = $('bars');
  bars.replaceChildren();
  let partial = false;
  tags.forEach((t, i) => {
    const z = el('div', null, bars);
    z.className = 'bar-row';
    z.dataset.key = role(t);
    const n = sum(h[i]),
      [x, y] = agree(h[i]);
    partial ||= y > x;
    el('b', t === 'WT' ? 'Original' : t, z);
    let track = el('div', null, z);
    track.className = 'track';
    track.setAttribute('aria-hidden', 'true');
    let fill = el('span', null, track);
    fill.className = 'solid';
    fill.style.width = pct(x / n);
    if (x < y) {
      let part = el('span', null, track);
      part.className = 'uncertain';
      part.style.width = pct((y - x) / n);
    }
    let s = el('strong', band(x / n, y / n, pct), z);
    el('small', `${x} of ${n}${x === y ? '' : ' certain'}`, s);
  });
  $('note').textContent =
    'Agreement counts both accessible and both protected.' +
    (partial ? ' Stripes show the range allowed by missing calls.' : '') +
    (name === 'reserve'
      ? ' The extra comparison uses the original and the two selected alternatives only.'
      : '');
  const [lo, hi] = diff(record, separate),
    [d, e] = diff(record);
  const info =
    lo < 0 && hi > 0 && (d > 0 || e < 0)
      ? ' Only the paired calls settle which version agrees more.'
      : lo > 0 || hi < 0
        ? ' The individual totals already settle the direction.'
        : d <= 0 && e >= 0
          ? ' Even the linked calls leave the direction unsettled.'
          : '';
  $('bound').textContent =
    `The difference in agreement has bounds of ${band(lo, hi, sign)} percentage points.` + info;
  $('guide').textContent =
    'Each line groups molecules with the same outcome. Thicker lines mean a larger fraction of that version.';
  $('choices').replaceChildren();
  categories.slice(0, partial ? 5 : 4).forEach((label, k) =>
    button(
      label,
      () => {
        pattern = pattern === k ? -1 : k;
        network();
      },
      $('choices'),
      false,
    ),
  );
  network();
  showCounts();
}
function network() {
  const { tags, h } = record,
    place = $('network');
  place.replaceChildren();
  const names = categories.slice(0, $('choices').children.length);
  const narrow = place.clientWidth < 510;
  const w = narrow ? 352 : 676,
    end = narrow ? 196 : 455,
    start = narrow ? 74 : 138;
  const height = (narrow ? 44 : 50) * names.length + 8;
  const svg = vec(
    'svg',
    {
      viewBox: `0 0 ${w} ${height}`,
      role: 'img',
      'aria-label':
        'Each DNA version connects to observed patterns. Exact numbers are in the counts table.',
    },
    place,
  );
  const colors = [
    '#637988',
    ...tags.slice(1).map((t) => (role(t) === 'a' ? '#157d70' : role(t) === 'b' ? '#aa521e' : '#3672aa')),
  ];
  const y1 = (i) => (height * (i + 0.5)) / tags.length,
    y2 = (j) => (height * (j + 0.5)) / names.length;
  const amounts = h.map((p) => [...p.slice(0, 4), sum(p.slice(4))]);
  const label = { fill: '#15364a', 'font-size': narrow ? 13 : 15, 'font-weight': 590 };
  const draw = [];
  for (let i = 0; i < tags.length; ++i) {
    for (let j = 0; j < names.length; ++j) if (amounts[i][j]) draw.push([i, j]);
  }
  draw.sort((a, b) => Number(a[1] === pattern) - Number(b[1] === pattern));
  for (const [i, j] of draw) {
    const y = y1(i),
      z = y2(j),
      n = sum(h[i]),
      portion = amounts[i][j] / n;
    let path = vec(
      'path',
      {
        d: `M${start} ${y} C${0.55 * start + 0.45 * end} ${y} ${0.45 * start + 0.55 * end} ${z} ${end} ${z}`,
        fill: 'none',
        stroke: colors[i],
        'stroke-width': 0.65 + (narrow ? 16 : 22) * portion,
        opacity: pattern === j ? 0.96 : pattern < 0 ? 0.7 : 0.085,
      },
      svg,
    );
    vec('title', {}, path, `${tags[i]} · ${names[j]}   ${amounts[i][j]} / ${n}`);
  }
  tags.forEach((t, i) => {
    const s = t === 'WT' ? 'Original' : t,
      max = narrow ? 8 : 13;
    vec('text', { x: 3, y: y1(i) + 5, ...label }, svg, s.length > max ? s.slice(0, max - 1) + '…' : s);
    vec('circle', { cx: start, cy: y1(i), r: narrow ? 4.5 : 6, fill: colors[i] }, svg);
  });
  names.forEach((s, j) => {
    vec(
      'circle',
      { cx: end, cy: y2(j), r: narrow ? 4 : 5, fill: pattern === j ? '#065a50' : '#688697' },
      svg,
    );
    const node = vec(
      'text',
      { x: end + 11, y: y2(j) + 5, ...label, 'font-weight': pattern === j ? 750 : 530 },
      svg,
      s,
    );
    node.style.cursor = 'pointer';
    node.addEventListener('click', () => $('choices').children[j].click());
    $('choices').children[j].setAttribute('aria-pressed', pattern === j);
  });
  $('all').disabled = pattern < 0;
  $('caption').textContent =
    pattern === -1
      ? 'Choose an outcome to see the counts behind each line.'
      : tags
          .map(
            (t, i) =>
              `${t}   ${amounts[i][pattern]}/${sum(h[i])} (${pct(amounts[i][pattern] / sum(h[i]))})`,
          )
          .join('   ·   ');
}
function conditional(h) {
  const [a, b, c, d, e, f, g, t, k] = h;
  if (c + d + f === 0) return 'unresolved';
  return band(d / (c + d + f + g + k), (d + f + t + k) / (d + f + t + k + c), pct);
}
function rankMessage(h) {
  if (h.some((z) => sum(z.slice(4)) > 0)) return 'Shared-rank check unresolved with missing calls.';
  const pts = h.map((z) => [(z[2] + z[3]) / sum(z), (z[1] + z[3]) / sum(z), z[3] / sum(z)]);
  const loss = (x, y, s, t) => Math.max(0, s - x) + Math.max(0, t - y);
  const lower = (x, y) => Math.max(...pts.map(([s, t, q]) => q - loss(x, y, s, t)));
  const upper = (x, y) => Math.min(...pts.map(([s, t, q]) => q + loss(s, t, x, y)));
  const two = Math.max(0, ...pts.map(([x, y, q]) => lower(x, y) - q)) / 2;
  const msg = `Largest required two-version error   ${(two * 100).toFixed(3)} points. `;
  if (h.length < 4) return msg + 'A simultaneous check cannot add error with three versions.';
  const middle = (i) =>
    pts
      .map((p) => p[i])
      .sort((x, y) => x - y)
      .slice(1, 3);
  const [a, b] = middle(0),
    [c, d] = middle(1);
  const extra = Math.max(0, (lower(a, d) + lower(b, c) - upper(a, c) - upper(b, d)) / 4 - two);
  return msg + `Extra error across all four   ${(extra * 100).toFixed(3)} points.`;
}
function showCounts() {
  $('cells').replaceChildren();
  const z = el('table', null, $('cells'));
  let top = el('tr', null, el('thead', null, z)),
    body = el('tbody', null, z);
  for (const k of ['Version', '00', '01', '10', '11', 'Missing', 'Total']) el('th', k, top).scope = 'col';
  const c = $('condition');
  c.replaceChildren();
  el(
    'p',
    `0 means accessible and 1 means protected. The first digit is the call at ${coords[0]}. Missing means at least one call is absent.`,
    c,
  );
  el(
    'p',
    `Among molecules protected at ${coords[0]}, what fraction are also protected at ${coords[1]}?`,
    c,
  );
  record.tags.forEach((t, i) => {
    const h = record.h[i],
      r = el('tr', null, body);
    el('th', t, r).scope = 'row';
    for (const v of [...h.slice(0, 4), sum(h.slice(4)), sum(h)]) el('td', v, r);
    el('p', `${t}   ${conditional(h)}`, c);
  });
  $('rank').textContent = rankMessage(record.h);
}
window.addEventListener('resize', () => {
  if (record && !$('body').hidden && !$('panel').hidden) network();
});
init();
