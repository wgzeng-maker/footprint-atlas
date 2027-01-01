'use strict';
const $ = (id) => document.getElementById(id);
const doc = JSON.parse($('payload').textContent);
const cache = new WeakMap();
const num = (n) => n.toLocaleString('en-US'),
  sum = (h) => h.reduce((s, x) => s + x, 0),
  pct = (x) => (100 * x).toFixed(1) + '%';
const marks = {
  changed: 'The measurement sites differ. A comparison needs an explicit decision about shared positions.',
  few_rows: 'Too few predictions for both checks.',
  few_sites: 'Fewer than two shared positions.',
  deferred: 'The plan did not fund this substitution. Its later rows are withheld.',
  unresolved: 'The initial 16 predictions could not support a ranking.',
  missing: 'The follow-up included missing calls. The budget check remains unresolved.',
};
const patterns = [
  'Both accessible',
  'Right only protected',
  'Left only protected',
  'Both protected',
  'Incomplete',
];
const colors = ['#167f79', '#90b8c4', '#d7a04a', '#203e56', '#c1c4c7'];
let win,
  edit,
  active,
  visible = [],
  serial = 0;
const media = window.matchMedia('(max-width:940px)');
function el(tag, text, container) {
  const node = document.createElement(tag);
  if (text != null) node.textContent = text;
  if (container) container.append(node);
  return node;
}
function option(where, value, text) {
  const o = el('option', text, where);
  o.value = value;
  return o;
}
function button(where, text, action, aria) {
  const b = el('button', text, where);
  b.type = 'button';
  b.onclick = action;
  if (aria) b.setAttribute('aria-label', aria);
  return b;
}
function error(e) {
  $('error').hidden = false;
  $('error').textContent = 'These counts could not be displayed. ' + (e.message || e);
}
window.addEventListener('unhandledrejection', (e) => error(e.reason));
window.addEventListener('error', (e) => error(e.error || e));
/*@@COUNT_READER@@*/
/*@@SIDES@@*/
const same = (x, y) => x[0] === y[0] && x[1] === y[1];
const has = (items, target) => !!items?.some((e) => same(e, target));
const name = (p) => p[0] + ' / ' + p[1];
const mark = (s) => (s > 0 ? '+' : '−');
const changes = (h, g) => [g[0] + g[3] - (sum(h) - h[1] - h[2]), sum(g) - g[1] - g[2] - h[0] - h[3]];
const point = (x, n) => (x > 0 ? '+' : '') + ((100 * x) / n).toFixed(1);
function direction(cuts, size = doc.size) {
  const yes = (x) => x * 100 >= size * doc.points;
  if (cuts.every((h) => yes(h[0]))) return 'More agreement';
  if (cuts.every((h) => yes(-h[1]))) return 'Less agreement';
  if (cuts.every((h) => yes(h[1])) || cuts.every((h) => yes(-h[0]))) return 'Unresolved';
  return 'Below cutoff';
}
function role(w, p) {
  if (!w.exact)
    return has(w.selected, p)
      ? 'Shown in this display. Minimum size is unknown.'
      : 'Outside this display. Minimum size is unknown.';
  if (has(w.required, p)) return 'Required in every smallest display for this region.';
  if (has(w.selected, p)) return 'Shown here. Other smallest displays can omit this pair.';
  if (has(w.optional, p))
    return 'Shown in another possible smallest display. Several columns may need to change together.';
  return 'Outside every smallest display. This link still met the cutoff twice.';
}
function outside(w, r) {
  const pass = r.links.filter(
    (z) => z[3] && 100 * z[2] * sum(z[3].slice(8)) >= doc.points * sum(z[3].slice(0, 4)),
  );
  const seen = new Set(pass.filter((z) => has(w.selected, z)).map((z) => z[2]));
  return pass.filter((z) => !seen.has(z[2]));
}
function visibleEdits(w) {
  const query = $('search').value.trim().toUpperCase(),
    mode = $('filter').value;
  return w.edits.filter(
    (r) =>
      r.edit.toUpperCase().includes(query) &&
      (mode === 'all' ||
        (mode === 'hits' && r.links.length) ||
        (mode === 'sides' && r.sides?.pairs) ||
        (mode === 'again' && r.sides?.pairs?.repeat) ||
        (mode === 'checks' && r.extra) ||
        (mode === 'outside' && outside(w, r).length) ||
        (mode === 'readable' && r.readable?.length) ||
        (mode === 'gaps' && (!r.blocks || r.uncertain))),
  );
}
function reset() {
  $('search').value = '';
  $('filter').value = doc.windows.some((w) => w.targets) ? 'hits' : 'all';
  const initial =
    doc.windows.find((w) => w.name === 'R04' && w.targets) ||
    doc.windows.find((w) => w.targets) ||
    doc.windows.find((w) => w.edits.length);
  refresh(initial.name);
}
function refresh(initial) {
  const sel = $('region');
  sel.replaceChildren();
  let idx = -1,
    n = 0;
  for (const [j, w] of doc.windows.entries()) {
    const count = visibleEdits(w).length;
    if (!count) continue;
    n += count;
    option(sel, j, w.name + ' (' + count + ')');
    if (w.name === initial || idx === -1) idx = j;
  }
  sel.disabled = idx === -1;
  $('totals').textContent =
    num(n) +
    ' of ' +
    num(doc.windows.reduce((s, w) => s + w.edits.length, 0)) +
    ' edits · ' +
    sel.options.length +
    (sel.options.length === 1 ? ' region' : ' regions');
  if (idx === -1) {
    ++serial;
    $('layout').hidden = true;
    $('totals').textContent = 'No match. Change the filter or reset.';
    return;
  }
  sel.value = String(idx);
  $('layout').hidden = false;
  openWindow(doc.windows[idx]);
}
function openWindow(w) {
  win = w;
  visible = visibleEdits(w);
  const n = w.edits.filter((r) => r.links.length).length;
  const total = new Set(w.edits.flatMap((r) => r.links.map((l) => name(l)))).size;
  $('name').textContent = 'Region ' + w.name + ' · ' + n + ' of ' + w.edits.length + ' edits flagged';
  $('count').textContent = w.targets
    ? num(w.selected.length) + ' of ' + num(total) + ' readout pairs shown'
    : 'No flag in this region';
  const unknown = w.edits.filter((r) => !r.blocks).length;
  $('explain').textContent = w.targets
    ? 'Each flagged edit shows every direction that reached ' +
      doc.points +
      ' percentage points in both checks. ' +
      (w.exact ? 'No smaller set covers them all.' : 'The minimum is unknown.')
    : 'A flag needs ' + doc.points + ' percentage points in the same direction twice.';
  $('guide').textContent =
    'Select a sign to see the counts or an edit to explore its other pairs. Each row ends with its full number of links.';
  $('narrow').textContent =
    'A dot is below the cutoff. × means excluded or unscored. ? means unresolved. ' +
    (unknown ? num(unknown) + ' edits unscored. ' : '') +
    (w.observed
      ? 'The fraction under each column counts original molecules with both calls.'
      : 'No original measurements in this window.');
  $('key').hidden = !w.targets;
  build();
  const lead = visible.find((r) => r.links.some((p) => has(w.selected, p) && p.length > 3)) || visible[0];
  pick(lead, null, false);
}
function build() {
  const grid = $('grid');
  grid.replaceChildren();
  const t = el('table', null, grid);
  t.id = 'network';
  const head = el('tr', null, el('thead', null, t));
  const badge = el('th', 'Edit', head);
  badge.scope = 'col';
  for (const p of win.selected) {
    const th = el('th', null, head);
    th.scope = 'col';
    th.append(String(p[0]), el('br'), String(p[1]));
    if (win.observed) {
      const f = win.observed;
      const key = win;
      const node = el('small', '', th);
      table(f, ...p.map((k) => win.sites.indexOf(k))).then((h) => {
        if (win === key) node.textContent = sum(h.slice(0, 4)) + '/' + sum(h);
      });
    }
    th.title = role(win, p);
  }
  el('th', 'Links', head).scope = 'col';
  const body = el('tbody', null, t);
  for (const [i, r] of visible.entries()) {
    const row = el('tr', null, body);
    const h = el('th', null, row);
    h.scope = 'row';
    button(h, r.version, () => pick(r, null, true), 'Inspect ' + r.edit);
    for (const p of win.selected) {
      const td = el('td', null, row);
      const link = r.links.find((e) => same(e, p));
      const valid = r.blocks && p.every((k) => r.sites.includes(k));
      if (!valid) {
        el('span', '×', td).className = 'mark';
        continue;
      }
      const uncertain = has(r.ambiguous, p);
      const b = button(
        td,
        link ? mark(link[2]) : uncertain ? '?' : '·',
        () => pick(r, p, true),
        r.version +
          ' at ' +
          name(p) +
          (link ? (link[2] > 0 ? ' increase' : ' decrease') : uncertain ? ' unresolved' : ' below cutoff'),
      );
      b.className = 'mark' + (link ? (link[2] > 0 ? ' pos' : ' neg') : '');
      b.dataset.pair = name(p);
    }
    el('td', r.blocks ? num(r.links.length) : '—', row);
    row.dataset.item = i;
  }
  grid.scrollTop = grid.scrollLeft = 0;
}
function pick(r, p, move) {
  ++serial;
  edit = r;
  $('readout').hidden = !r;
  $('empty').hidden = !!r;
  if (!r) return;
  $('index').textContent = win.name + ' · Base ' + r.site;
  $('edit').textContent = r.edit;
  $('inventory').textContent = r.blocks
    ? num(r.sites.length) +
      ' positions · ' +
      num(r.pairs) +
      ' pairs scanned · ' +
      num(r.links.length) +
      ' linked' +
      (r.uncertain ? ' · ' + num(r.uncertain) + ' unresolved' : '')
    : marks[r.status];
  $('data').hidden = !r.blocks;
  prepareTrio(r, !p && ['sides', 'again'].includes($('filter').value));
  $('comparison').open = false;
  $('comparison').hidden = !win.selected.length;
  $('lists').replaceChildren();
  $('manual').open = false;
  $('invalid').textContent = '';
  $('coverage').open = false;
  $('sites').textContent =
    (r.sites.length ? 'Shared positions    ' + r.sites.join(', ') : 'No positions retained.') +
    (r.changed ? ' Measurement sites changed.' : '');
  $('excluded').textContent = r.excluded.length
    ? 'Excluded    ' +
      r.excluded
        .map(
          ([k, c]) =>
            k + ' (' + ({ guard: 'near edit', border: 'boundary', absent: 'grid change' }[c] || c) + ')',
        )
        .join(', ')
    : 'No additional sites excluded.';
  const menu = $('links');
  menu.replaceChildren();
  $('outside').replaceChildren();
  $('readable').replaceChildren();
  if (r.blocks) {
    for (const [i, j, s, n, best] of r.readable || []) {
      button($('readable'), 'Inspect ' + mark(s) + ' at ' + name([i, j]), () => inspect([i, j]));
      el(
        'p',
        'Both sites readable on ' +
          num(n) +
          ' of ' +
          num(win.measured) +
          ' original molecules. Best displayed ' +
          (s === 1 ? 'increase' : 'decrease') +
          ' has ' +
          num(best) +
          ' of ' +
          num(win.measured) +
          '.',
        $('readable'),
      );
    }
    const off = outside(win, r);
    for (const s of new Set(off.map((z) => z[2]))) {
      const picks = off.filter((z) => z[2] === s);
      button($('outside'), 'Inspect ' + mark(s) + ' at ' + name(picks[0]), () =>
        inspect(picks[0].slice(0, 2)),
      );
      el(
        'p',
        'Only pairs outside the display retained this ' +
          (s > 0 ? 'increase' : 'decrease') +
          ' in pooled extra draws (' +
          picks.length +
          ' ' +
          (picks.length === 1 ? 'pair' : 'pairs') +
          ').',
        $('outside'),
      );
    }
    const ordered = r.links
      .slice()
      .sort((x, y) => Number(has(win.selected, y)) - Number(has(win.selected, x)));
    for (const l of ordered)
      option(
        menu,
        name(l),
        mark(l[2]) + '  ' + name(l) + (has(win.selected, l) ? ' · shown' : '') + (l[3] ? ' · extra' : ''),
      );
    const start =
      p ||
      ($('filter').value === 'outside' && off[0]) ||
      ($('filter').value === 'readable' && r.readable?.[0]) ||
      ordered[0] ||
      r.sites.slice(0, 2);
    const first = $('left');
    first.replaceChildren();
    for (const a of r.sites.slice(0, -1)) option(first, a, a);
    inspect(start.slice(0, 2));
  } else highlight(null);
  if (move && media.matches) $('detail').scrollIntoView({ block: 'start' });
}
function highlight(p) {
  const index = visible.indexOf(edit);
  for (const tr of $('network').tBodies[0].rows) {
    const thisRow = Number(tr.dataset.item) === index;
    tr.setAttribute('aria-current', thisRow);
    for (const b of tr.querySelectorAll('button[data-pair]'))
      b.setAttribute('aria-pressed', !!(thisRow && p && b.dataset.pair === name(p)));
  }
}
function right(preferred) {
  const b = $('right');
  b.replaceChildren();
  for (const k of edit.sites) if (k > Number($('left').value)) option(b, k, k);
  if (preferred > Number($('left').value)) b.value = String(preferred);
}
async function tables(w, r, p, extra) {
  const [ref, alt] = extra ? [w.extra[r.extra[0].n], r.extra] : [w.blocks, r.blocks];
  const left = p.map((x) => w.sites.indexOf(x));
  const right = p.map((x) => r.sites.indexOf(x));
  return Promise.all(alt.map(async (f, k) => [await table(ref[k], ...left), await table(f, ...right)]));
}
async function compare(w, r) {
  if (!$('comparison').open || !r?.blocks || !w.selected.length) return;
  const extra = !!r.extra;
  const n = (r.extra || r.blocks)[0].n;
  $('basis').textContent =
    (extra ? 'Extra predictions. ' : 'Same two batches used for selection. ') +
    num(n) +
    ' per version in each batch. Values show changes in agreement in percentage points. A sign needs ' +
    doc.points +
    ' points in both batches. Select a pair for the counts.';
  $('ranking').textContent =
    'The second list ranks pairs by how much the two site percentages predict agreement will change under independence. Both tables show actual paired predictions. Ranking requires complete predictions' +
    (w.observed ? ' and 20 jointly readable originals.' : '.') +
    (w.by_sites.length < w.selected.length ? ' Fewer pairs qualify here.' : '');
  const area = document.createDocumentFragment();
  for (const [title, items] of [
    ['Compact map', w.selected],
    ['Ranked by site percentages', w.by_sites],
  ]) {
    if (!items.length) continue;
    const t = el('table', null, area);
    el('caption', title, t);
    const h = el('tr', null, el('thead', null, t));
    for (const label of ['Pair', 'Batch 1', 'Batch 2', 'Both']) el('th', label, h).scope = 'col';
    const b = el('tbody', null, t);
    for (const p of items) {
      const row = el('tr', null, b);
      if (!p.every((x) => r.sites.includes(x))) {
        el('td', name(p), row);
        el('td', 'Excluded for this edit', row).colSpan = 3;
        continue;
      }
      const batches = await tables(w, r, p, extra);
      if (w !== win || r !== edit || !$('comparison').open) return;
      button(
        el('td', null, row),
        name(p),
        () => {
          $('comparison').open = false;
          inspect(p);
          $('links').focus({ preventScroll: true });
          $('detail').scrollIntoView({ block: 'nearest' });
        },
        title + ' · Inspect ' + name(p),
      );
      const cuts = batches.map(([x, y]) => changes(x, y));
      for (const [lo, hi] of cuts)
        el('td', lo === hi ? point(lo, n) : point(lo, n) + ' to ' + point(hi, n), row);
      const result = direction(cuts, n);
      const mark = el(
        'td',
        { 'More agreement': '+', 'Less agreement': '−', Unresolved: '?', 'Below cutoff': '·' }[result],
        row,
      );
      mark.setAttribute('aria-label', result);
      mark.title = result;
      mark.className = { 'More agreement': 'up', 'Less agreement': 'down' }[result] || '';
    }
  }
  $('lists').replaceChildren(area);
}
async function inspect(pair) {
  const revision = ++serial;
  const w = win,
    r = edit;
  $('evidence').hidden = true;
  const link = edit.links.find((l) => same(l, pair));
  const menu = $('links');
  $('left').value = String(pair[0]);
  right(pair[1]);
  highlight(pair);
  menu.querySelector('[data-manual]')?.remove();
  if (!link) option(menu, name(pair), name(pair) + ' · manual').dataset.manual = 'true';
  menu.value = name(pair);
  $('role').textContent = link
    ? role(win, pair)
    : 'Manually selected. This comparison did not qualify for the network.';
  $('invalid').textContent = '';
  const first = pair.map((p) => w.sites.indexOf(p));
  const [batches, halves, original, prefix] = await Promise.all([
    tables(w, r, pair, false),
    r.extra ? tables(w, r, pair, true) : null,
    w.observed ? table(w.observed, ...first) : null,
    w.prefix ? table(w.prefix, ...first) : null,
  ]);
  const span = w.spans?.[first[0]][first[1] - first[0] - 1];
  if (revision !== serial) return;
  const grade = direction(batches.map(([a, b]) => changes(a, b)));
  if (
    (link && grade !== (link[2] > 0 ? 'More agreement' : 'Less agreement')) ||
    (!link && ['More agreement', 'Less agreement'].includes(grade))
  )
    throw new Error('Link status disagrees with counts.');
  if (halves) batches.push(halves[0].map((h, i) => h.map((v, j) => v + halves[1][i][j])));
  active = { pair, link, batches, original, grade, halves };
  $('pair').textContent = 'Sites ' + pair[0] + ' and ' + pair[1];
  $('grade').textContent = grade;
  $('steps').replaceChildren();
  for (const [i, [a, b]] of batches.entries()) {
    const [lo, hi] = changes(a, b),
      n = sum(a);
    const btn = button($('steps'), ['First check', 'Second check', 'Extra draws'][i], () => stage(i));
    el('b', lo === hi ? point(lo, n) : point(lo, n) + ' to ' + point(hi, n), btn);
  }
  $('observed').replaceChildren();
  if (original) {
    el(
      'b',
      sum(original.slice(0, 4)) + ' of ' + sum(original) + ' original molecules have both calls.',
      $('observed'),
    );
    const n = sum(original),
      known = sum(original.slice(0, 4)),
      agree = original[0] + original[3];
    if (!(known <= span && span <= n)) throw new Error('Invalid original coverage.');
    if (known)
      el(
        'p',
        'Agreement on readable molecules    ' + agree + '/' + known + ' (' + pct(agree / known) + ').',
        $('observed'),
      );
    if (prefix) {
      const value = prefix[0] + prefix[3];
      el(
        'p',
        'First ' +
          sum(prefix) +
          ' original predictions    ' +
          value +
          '/' +
          sum(prefix) +
          ' (' +
          pct(value / sum(prefix)) +
          ') agree.',
        $('observed'),
      );
    }
    const panel = el('details', null, $('observed'));
    el('summary', 'What could missing calls change?', panel);
    const interval = (m) =>
      m
        ? pct(agree / m) + ' to ' + pct((agree + m - known) / m) + ' across ' + num(m) + ' molecules.'
        : 'No spanning molecules.';
    el('p', 'All originals    ' + interval(n), panel);
    el('p', 'With evidence of span    ' + interval(span), panel);
    el(
      'p',
      'Span requires a call at or beyond each end of the pair. The ranges fill missing calls in these samples and omit sampling uncertainty. Only original DNA has measurements in this comparison.',
      panel,
    );
  } else
    $('observed').textContent =
      'No original measurements for this comparison. These are model predictions.';
  stage(batches.length === 3 ? 2 : 0);
  $('evidence').hidden = false;
  $('detail').dataset.ready = String(revision);
}
function limits(h) {
  const n = sum(h),
    [a, b, c, d, e = 0, f = 0, g = 0, j = 0] = h;
  const x = c + d + f,
    X = n - a - b - e,
    y = b + d + j,
    Y = n - a - c - g;
  return {
    sites: [Math.max(0, x + y - n, n - X - Y), n - Math.max(0, x - Y, y - X)],
    paired: [a + d, n - b - c],
    product: a + b + c + d === n ? ((a + b) * (a + c) + (c + d) * (b + d)) / (n * n) : null,
  };
}
function assess(a, b, sign) {
  const n = sum(a),
    w = limits(a),
    v = limits(b);
  const range = (u, t) => [t[0] - u[1], t[1] - u[0]];
  const pass = ([lo, hi]) => 100 * (sign === 1 ? lo : -hi) >= doc.points * n;
  const sites = range(w.sites, v.sites);
  const wt = pass(range(w.paired, v.sites)),
    ed = pass(range(w.sites, v.paired));
  const need = !sign
    ? ''
    : !pass(range(w.paired, v.paired))
      ? 'none'
      : pass(sites)
        ? 'sites'
        : wt && ed
          ? 'either'
          : wt
            ? 'original'
            : ed
              ? 'edited'
              : 'both';
  return { sites, need, product: w.product == null || v.product == null ? null : v.product - w.product };
}
function explain(a, b) {
  const n = sum(a),
    sign = active.link?.[2];
  const {
    sites: [lo, hi],
    need,
    product,
  } = assess(a, b, sign);
  const fmt = (x) => (x > 0 ? '+' : '') + ((x * 100) / n).toFixed(2);
  $('range').textContent =
    'Possible change in this batch    ' + fmt(lo) + (lo === hi ? '' : ' to ' + fmt(hi)) + ' points.';
  const target = (sign > 0 ? 'increase' : 'decrease') + ' of at least ' + doc.points + ' points';
  $('verdict').textContent = sign
    ? {
        sites: 'The separate percentages already guarantee the ' + target + '.',
        none: 'Even the paired counts in this batch do not guarantee the flagged ' + target + '.',
        original: 'To guarantee the ' + target + ', only the original DNA needs paired calls.',
        edited: 'To guarantee the ' + target + ', only the edited DNA needs paired calls.',
        either: 'Paired calls on either sequence suffice to guarantee the ' + target + '.',
        both: 'Both sequences need paired calls to guarantee the ' + target + '.',
      }[need]
    : '';
  $('guess').textContent =
    product == null
      ? 'The independence estimate requires complete calls.'
      : 'Assuming the sites vary independently gives ' +
        fmt(product * n) +
        ' points. This is an estimate using the same site percentages.';
}
function stage(k) {
  const [a, b] = active.batches[k];
  explain(a, b);
  const n = sum(a);
  for (const [j, v] of [...$('steps').children].entries()) v.setAttribute('aria-pressed', k === j);
  let message = 'Change in agreement in percentage points. Both batches were searched to choose the links.';
  if (k === 2) {
    const cuts = active.halves.map(([x, y]) => changes(x, y));
    const y = cuts.map((d) => d[0]);
    const pass = active.link ? y.filter((z) => 200 * z * active.link[2] >= doc.points * n).length : null;
    message =
      'Extra draws only. ' +
      (pass === null
        ? direction(cuts, n / 2) + ' across the halves. The label above uses the initial checks.'
        : [
            'Neither half clears the cutoff.',
            'One half clears the cutoff.',
            'Both halves clear the cutoff.',
          ][pass]) +
      ' Changes of ' +
      y.map((z) => point(z, n / 2)).join(' and ') +
      ' points.';
  }
  $('result').textContent = message;
  const data = [a, b].map((h) => [...h.slice(0, 4), sum(h.slice(4))]);
  $('picture').replaceChildren();
  for (const [i, h] of data.entries()) {
    const div = el('div', null, $('picture'));
    div.className = 'bar';
    el('span', i === 0 ? 'Original' : 'Edited', div);
    const strip = el('div', null, div);
    strip.className = 'track';
    for (const [j, v] of h.entries()) {
      const z = el('span', null, strip);
      z.style.width = pct(v / n);
      z.style.background = colors[j];
      z.title = patterns[j] + ' · ' + v + '/' + n;
    }
  }
  $('calls').replaceChildren();
  const t = el('table', null, $('calls'));
  const head = el('tr', null, t);
  for (const text of ['Pattern', 'Original', 'Edited']) el('th', text, head).scope = 'col';
  for (let j = 0; j < 5; ++j) {
    const tr = el('tr', null, t),
      label = el('td', null, tr),
      dot = el('span', null, label);
    dot.className = 'swatch';
    dot.style.background = colors[j];
    label.append(patterns[j]);
    for (const h of data) el('td', num(h[j]), tr);
  }
  const tr = el('tr', null, t);
  el('td', 'Agreement', tr);
  for (const h of data) {
    const total = h[0] + h[3];
    el('td', pct(total / n) + (h[4] ? '–' + pct((total + h[4]) / n) : ''), tr);
  }
  const inside = (h) => {
    const d = h[2] + h[3];
    return d ? num(h[3]) + '/' + num(d) + ' (' + pct(h[3] / d) + ')' : 'empty group';
  };
  $('inside').replaceChildren();
  el(
    'b',
    'Among draws protected at ' +
      active.pair[0] +
      ', how many also look protected at ' +
      active.pair[1] +
      '?',
    $('inside'),
  );
  el('div', 'Original ' + inside(a) + ' · Edited ' + inside(b), $('inside'));
  if (data[0][4] + data[1][4])
    el(
      'p',
      'The group uses complete calls only. The agreement range allows every value for missing calls.',
      $('inside'),
    );
}
function init() {
  if (doc.format !== 'footprint-atlas/compact/1') throw new Error('Unknown map.');
  if (!doc.windows.some((w) => w.edits.some((r) => r.readable?.length)))
    $('filter').querySelector('[value="readable"]').remove();
  if (!doc.windows.some((w) => w.edits.some((r) => r.sides?.pairs)))
    $('filter').querySelector('[value="sides"]').remove();
  if (!doc.windows.some((w) => w.edits.some((r) => r.sides?.pairs?.repeat)))
    $('filter').querySelector('[value="again"]').remove();
  if (!doc.archive || doc.funded || doc.skip + 2 * doc.size > 192) {
    for (const k of ['outside', 'checks'])
      $('filter')
        .querySelector('[value="' + k + '"]')
        .remove();
  }
  if (doc.funded) $('origin').textContent = 'Funded edits · Offline';
  $('search').oninput = $('filter').onchange = () => refresh(win?.name);
  $('region').onchange = () => openWindow(doc.windows[Number($('region').value)]);
  $('reset').onclick = reset;
  const example = doc.windows.find((w) => w.name === 'R01')?.edits.find((r) => r.edit === 'R01-G922C');
  if (
    doc.archive &&
    !doc.funded &&
    doc.skip === 64 &&
    doc.size === 64 &&
    doc.guard === 5 &&
    doc.points === 10 &&
    example?.sides?.pairs?.repeat
  ) {
    $('example').hidden = false;
    $('example').onclick = () => {
      $('search').value = example.edit;
      $('filter').value = 'again';
      refresh('R01');
      if (media.matches) $('detail').scrollIntoView({ block: 'start' });
    };
  }
  $('links').onchange = () => inspect($('links').value.split(' / ').map(Number));
  $('comparison').ontoggle = () => compare(win, edit);
  $('side').ontoggle = () => showTrio(win, edit);
  $('trioSelect').onchange = () => showTrio(win, edit);
  $('left').onchange = () => right(Number($('right').value));
  $('apply').onclick = () => inspect([Number($('left').value), Number($('right').value)]);
  $('method').textContent =
    'The two checks each contain ' +
    doc.size +
    ' draws after skipping the first ' +
    doc.skip +
    '. ' +
    (doc.guard < 0
      ? 'No distance filter.'
      : 'Positions within ' + doc.guard + ' bases of the edit are excluded.') +
    ' ' +
    (doc.shared
      ? 'The scan uses shared coordinates when grids change.'
      : 'Grid changes stop a comparison.') +
    ' Unknown calls can make a direction unresolved. The same few readouts may miss effects on other edits.';
  $('foot').textContent =
    doc.label +
    ' · All positions are zero-based offsets in the model input. ' +
    (doc.funded
      ? 'Only funded selections are scored.'
      : 'All eligible positions were scanned before compression.');
  reset();
}
init();
