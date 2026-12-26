'use strict';
const el = (id) => document.getElementById(id);
const panel = JSON.parse(el('data').textContent);
const rows = panel.rows;
const byEdit = new Map(rows.map((z) => [z.edit, z]));
const labels = {
  both: 'Both versions needed twice',
  linked: 'Paired calls needed twice',
  repeated: 'Size repeated',
  direction: 'Direction changed',
  smaller: 'Below the cutoff',
  few: 'Group too small',
  none: 'No qualifying pair',
  unsupported: 'Unresolved input',
  lost: 'Did not repeat',
  passed: 'Same sign twice',
  crossed: 'Also survives crossed checks',
};
const reasons = {
  grid_changed: 'The available positions differ between sequences.',
  few_sites: 'Fewer than two positions remain.',
  few_draws: 'Fewer than 192 draws in one sequence.',
  missing_calls: 'This screen needs complete prediction draws.',
  no_rows: 'No usable rows.',
};

const total = (a) => a.reduce((x, y) => x + y, 0);
const hasPair = (h) => h.left != null;
const address = (h) => h.left + ' / ' + h.right;
const fmt = (n) => n.toLocaleString('en-US');
const pct = (v) => (v == null ? '—' : (100 * v).toFixed(1) + '%');
const pp = (v, unit = true) =>
  v == null ? '—' : (v > 0 ? '+' : '') + (100 * v).toFixed(2) + (unit ? ' pp' : '');
const status = (h, m) => (m === 'within' ? ['linked', 'both'].includes(h.grade) : h.same_sign);
const group = (v) => Array.from(new Set(v));
const lexical = (a, b) => (a < b ? -1 : a > b ? 1 : 0);
function node(tag, text, cls) {
  const q = document.createElement(tag);
  if (text != null) q.textContent = text;
  if (cls) q.className = cls;
  return q;
}
function options(menu, entries, current) {
  menu.replaceChildren(...entries.map(([id, txt]) => new Option(txt, id)));
  if (entries.some(([id]) => String(id) === String(current))) menu.value = current;
}
function summary(holder, title, detail) {
  holder.replaceChildren(node('strong', title), document.createTextNode(detail));
}
function table(head, lines, active = -1) {
  const t = node('table'),
    a = t.createTHead().insertRow(),
    b = t.createTBody();
  head.forEach((s) => {
    const q = node('th', s);
    q.scope = 'col';
    a.append(q);
  });
  lines.forEach((line, j) => {
    const r = b.insertRow();
    if (j === active) r.className = 'selected';
    line.forEach((s, k) => {
      const cell = node(k ? 'td' : 'th', s);
      if (!k) cell.scope = 'row';
      r.append(cell);
    });
  });
  return t;
}
function within(v) {
  return v[2] + v[3] ? v[3] / (v[2] + v[3]) : null;
}
function info([x, y]) {
  const [a, b, c, d] = y.map((v, i) => v - x[i]);
  const l = c + d,
    r = b + d,
    u = within(x),
    v = within(y);
  const gap = Math.max(0, Math.abs(a + d) - Math.abs(l) - Math.abs(r)) / 2;
  return {
    left: l / 64,
    right: r / 64,
    within: u == null || v == null ? null : v - u,
    agree: (a + d) / 64,
    exception: (Math.sign(a + d) * gap) / 64,
  };
}
function match([x, y]) {
  const m = (total(x.slice(2)) > total(y.slice(2)) ? 2 : 0) + (x[1] + x[3] > y[1] + y[3] ? 1 : 0);
  const a = x.slice(),
    b = y.slice(),
    v = a.map(() => [0, 0, 0, 0]);
  const send = (s, t) => {
    const i = s ^ m,
      j = t ^ m,
      n = Math.min(a[i], b[j]);
    v[i][j] += n;
    a[i] -= n;
    b[j] -= n;
  };
  for (let j = 0; j < 4; j++) send(j, j);
  for (const [s, t] of [
    [0, 1],
    [0, 2],
    [1, 3],
    [2, 3],
    [0, 3],
    [3, 1],
    [3, 2],
    [1, 0],
    [2, 0],
  ])
    send(s, t);
  if (total(a) || total(b)) throw Error('Incomplete matching');
  return { v, m };
}
let regionRows = [],
  regionNames = [],
  visible = [],
  selected,
  batch = 1;
const mode = () => el('mode').value;
const base = () =>
  rows.filter((r) => el('size').value === 'all' || String(r.changes.length) === el('size').value);
function filters() {
  const m = mode(),
    z = base();
  const opts =
    m === 'within'
      ? [
          ['both', 'Both needed twice'],
          ['linked', 'Pairs needed twice'],
          ['passed', 'Size repeated twice'],
        ]
      : [
          ['linked', 'Same sign twice'],
          ['crossed', 'Crossed checks'],
        ];
  opts.push(['choices', 'First choices'], ['all', 'Every edit']);
  const counts = opts.map(([k, v]) => [k, z.filter((r) => matches(r, k)).length, v]);
  options(
    el('filter'),
    counts.map(([k, n, v]) => [k, v + ' (' + fmt(n) + ')']),
    counts.find((q) => q[1])?.[0],
  );
}
function matches(row, f) {
  const h = row[mode()];
  if (f === 'both') return h.grade === 'both';
  if (f === 'linked') return status(h, mode());
  if (f === 'passed') return status(h, mode()) || h.grade === 'repeated';
  if (f === 'crossed') return !!h.crossed;
  if (f === 'choices') return hasPair(h);
  return true;
}
function chooseRegion(name, edit) {
  el('region').value = name;
  const k = regionNames.indexOf(name);
  el('prev').disabled = k <= 0;
  el('next').disabled = k < 0 || k === regionNames.length - 1;
  const m = mode();
  regionRows = visible
    .filter((r) => r.window === name)
    .sort(
      (a, b) =>
        (a[m].left ?? Infinity) - (b[m].left ?? Infinity) ||
        (a[m].right ?? Infinity) - (b[m].right ?? Infinity) ||
        lexical(a.edit, b.edit),
    );
  const tally = new Map();
  for (const r of regionRows) {
    if (hasPair(r[m])) {
      const key = address(r[m]);
      tally.set(key, 1 + (tally.get(key) || 0));
    }
  }
  const max = Math.max(0, ...tally.values());
  const pick =
    regionRows.find((r) => r.edit === edit) ||
    regionRows.find((r) => hasPair(r[m]) && max === tally.get(address(r[m]))) ||
    regionRows[0];
  el('networkNote').textContent =
    fmt(regionRows.length) +
    (regionRows.length === 1 ? ' edit' : ' edits') +
    ' shown · ' +
    fmt(tally.size) +
    (tally.size === 1 ? ' distinct pair. ' : ' distinct pairs. ') +
    (max > 1 ? 'One pair is shared by ' + max + ' edits.' : '');
  choose(pick.edit);
}
function choose(edit, focus = null) {
  selected = byEdit.get(edit);
  el('jump').value = edit;
  draw();
  detail();
  const q = el('map').querySelector('button.edit[aria-pressed=true]');
  if (q) {
    const port = el('viewport'),
      target = focus?.role === 'read' ? el('map').querySelector('button.read[aria-pressed=true]') : q;
    if (focus) target.focus({ preventScroll: true });
    const dist = target.getBoundingClientRect().top - port.getBoundingClientRect().top;
    if (dist < 0 || dist + 38 > port.clientHeight) port.scrollTop += dist - port.clientHeight / 2 + 16;
  }
}
function draw() {
  const m = mode(),
    map = el('map'),
    snap = selected[m],
    current = hasPair(snap) ? address(snap) : null;
  const ns = 'http://www.w3.org/2000/svg',
    svg = document.createElementNS(ns, 'svg');
  const height = regionRows.length * 41;
  map.style.height = height + 'px';
  svg.setAttribute('viewBox', '0 0 100 ' + height);
  svg.setAttribute('preserveAspectRatio', 'none');
  svg.setAttribute('aria-hidden', 'true');
  map.replaceChildren(svg);
  const pairs = new Map();
  function btn(cls, name, y, pressed, handler) {
    const b = node('button', name, cls);
    b.style.top = y - 16.5 + 'px';
    b.setAttribute('aria-pressed', String(pressed));
    b.title = name;
    b.onclick = handler;
    map.append(b);
    return b;
  }
  regionRows.forEach((r, i) => {
    const y = 20.5 + 41 * i,
      h = r[m],
      key = hasPair(h) ? address(h) : null;
    const button = btn('edit', r.edit, y, r === selected, () => choose(r.edit, { role: 'edit' }));
    button.dataset.edit = r.edit;
    button.setAttribute('aria-label', r.edit + ' · ' + (key || labels[h.grade]));
    if (!key) {
      button.classList.add('unlinked');
      return;
    }
    if (current === key && r !== selected) button.classList.add('peer');
    if (!pairs.has(key)) pairs.set(key, []);
    pairs.get(key).push({ r, y });
  });
  for (const [key, links] of pairs) {
    const y = total(links.map((q) => q.y)) / links.length;
    const b = btn('read', key, y, key === current, () => {
      const at = links.findIndex((q) => q.r === selected);
      choose(links[(at + 1) % links.length].r.edit, { role: 'read' });
    });
    b.dataset.pair = key;
    b.setAttribute('aria-label', 'Positions ' + key + '. Cycle through ' + links.length + ' edits');
    for (const q of links) {
      const p = document.createElementNS(ns, 'path');
      p.setAttribute('d', 'M44 ' + q.y + ' C56 ' + q.y + ' 55 ' + y + ' 67 ' + y);
      p.setAttribute('stroke', q.r === selected ? '#006b61' : key === current ? '#4da796' : '#bdcdd2');
      p.setAttribute('stroke-width', q.r === selected ? 3 : 2);
      p.setAttribute('fill', 'none');
      p.setAttribute('vector-effect', 'non-scaling-stroke');
      svg.append(p);
    }
  }
}
function apply(target = null) {
  const m = mode(),
    all = base();
  visible = all.filter((r) => matches(r, el('filter').value));
  const linked = visible.filter((r) => hasPair(r[m]));
  const pairs = group(linked.map((r) => JSON.stringify([r.window, r[m].left, r[m].right])));
  const counts = new Map();
  for (const r of visible) counts.set(r.window, 1 + (counts.get(r.window) || 0));
  regionNames = Array.from(counts.keys()).sort((a, b) => counts.get(b) - counts.get(a) || lexical(a, b));
  el('stats').replaceChildren(
    ...[
      [visible.length, 'edits of ' + fmt(all.length)],
      [linked.length, 'links shown'],
      [pairs.length, 'distinct pairs'],
      [counts.size, 'regions'],
    ].map(([v, k]) => {
      const s = node('div');
      s.append(node('strong', fmt(v)), node('span', k));
      return s;
    }),
  );
  el('question').textContent =
    m === 'within'
      ? 'Among molecules protected on the left, how much did right protection change? The cutoff is ' +
        panel.points +
        ' percentage points. Check whether the right rate also moved in the full sample.'
      : 'Can the pair counts fit a model where each site changes in just one direction? The search selects the largest fraction that must break this rule. A small exception can reflect sampling noise.';
  el('empty').hidden = !!visible.length;
  el('body').hidden = !visible.length;
  if (!visible.length) {
    el('jump').selectedIndex = -1;
    el('map').replaceChildren();
    return;
  }
  options(
    el('region'),
    regionNames.map((r) => [
      r,
      r + ' · ' + fmt(counts.get(r)) + (counts.get(r) === 1 ? ' edit' : ' edits'),
    ]),
  );
  const chosen = visible.find((r) => r.edit === target);
  chooseRegion(chosen?.window || regionNames[0], chosen?.edit);
}
function bars(h, z) {
  const nodes = el('bars');
  const chart = [
    ['Right among left', z.within],
    ['Right overall', z.right],
    ['Left overall', z.left],
  ];
  const top = Math.max(
    0.1,
    ...h.blocks.flatMap((b) => {
      const d = info(b);
      return [Math.abs(d.left), Math.abs(d.right), Math.abs(d.within || 0)];
    }),
  );
  nodes.replaceChildren();
  for (const [name, amount] of chart) {
    const v = node('div', null, 'measure'),
      track = node('div', null, 'track');
    const fill = node('div', null, 'fill' + (amount < 0 ? ' minus' : ''));
    fill.style.width = (50 * Math.abs(amount || 0)) / top + '%';
    fill.style.left = (amount < 0 ? 50 + (50 * amount) / top : 50) + '%';
    track.append(fill);
    v.append(node('span', name), track, node('strong', pp(amount)));
    nodes.append(v);
  }
}
function pattern(x, y, z) {
  const columns = ['00', '01', '10', '11'];
  const h = table(
    ['Calls', ...columns],
    [
      ['Original', ...x],
      ['Edited', ...y],
      ['Difference', ...y.map((v, j) => v - x[j])],
    ],
  );
  el('cells').replaceChildren(
    h,
    node(
      'p',
      '0 = accessible, 1 = protected. The left position comes first. Each version has 64 draws.',
      'fine',
    ),
  );
  const { v, m } = match([x, y]);
  const t = table(
    ['Row / col', ...columns],
    v.map((a, j) => [columns[j], ...a]),
  );
  for (let i = 0; i < 4; i++)
    for (let j = 0; j < 4; j++) {
      if (v[i][j] && (i ^ m) & ~(j ^ m)) t.tBodies[0].rows[i].cells[j + 1].className = 'exception';
    }
  const note =
    'Rows sum to original counts. Columns sum to edited counts. ' +
    (z.exception
      ? 'Highlighted counts require opposite movement. '
      : 'All counts fit with one direction per position. ') +
    'This is one way to match distributions on paper. It does not show a molecule changing.';
  el('match').replaceChildren(node('h3', 'One possible matching'), node('p', note), t);
}
function detail() {
  const r = selected,
    m = mode(),
    h = r[m],
    yes = hasPair(h);
  el('name').textContent = r.edit;
  el('grade').textContent = labels[h.grade];
  el('grade').className = status(h, m) ? 'focus' : 'caution';
  const loc =
    r.changes.length <= 6
      ? 'Edited position' + (r.changes.length === 1 ? ' ' : 's ') + r.changes.join(', ')
      : fmt(r.changes.length) + ' changed positions';
  el('coverage').textContent =
    loc +
    ' · ' +
    fmt(r.pairs) +
    ' pairs scanned · ' +
    fmt(h.candidates) +
    (h.candidates === 1 ? ' candidate' : ' candidates') +
    (r.grid === 'shared_only' ? ' · shared positions only' : '');
  el('details').hidden = !yes;
  el('explanation').textContent = yes
    ? ''
    : reasons[r.status] ||
      'No pair met the first-batch requirements for this question. Other patterns may still change.';
  if (!yes) return;
  const [x, y] = h.blocks[batch],
    z = info([x, y]);
  for (const b of el('details').querySelectorAll('[data-step]'))
    b.setAttribute('aria-pressed', String(Number(b.dataset.step) === batch));
  const ratio = (a) =>
    a[2] + a[3] ? a[3] + '/' + (a[2] + a[3]) + ' (' + pct(within(a)) + ')' : 'empty group';
  el('readout').replaceChildren(
    node('strong', 'Sites ' + h.left + ' and ' + h.right),
    node('div', 'Right among left · Original ' + ratio(x) + ' · Edited ' + ratio(y)),
  );
  bars(h, z);
  let text = '';
  if (m === 'within' && z.within != null) {
    if (Math.min(x[2] + x[3], y[2] + y[3]) < 5)
      text = 'At least one group has fewer than five draws. Treat the fraction as unstable.';
    else if (z.within * z.right < 0)
      text =
        'The right rate moved in opposite directions in the group and overall. The left group changed from ' +
        (x[2] + x[3]) +
        ' to ' +
        (y[2] + y[3]) +
        ' of 64 draws.';
    else if (z.within && z.right === 0)
      text =
        'The right rate was unchanged overall. Inside the left-protected group, it moved by ' +
        pp(z.within) +
        '.';
    else if (Math.sign(z.within) === Math.sign(z.right) && Math.abs(z.right) * 100 >= panel.points)
      text = 'The overall right rate also reached the cutoff in the same direction in this batch.';
  }
  el('contrast').textContent = text;
  el('contrast').hidden = !text;
  const change = Math.abs(z.exception) * 64;
  const gap =
    'The change in agreement was ' +
    pp(z.agree) +
    '. The two absolute site changes sum to ' +
    pp(Math.abs(z.left) + Math.abs(z.right)) +
    '. ';
  if (change) {
    summary(
      el('logic'),
      fmt(change) + (change === 1 ? ' draw' : ' draws') + ' out of 64 must break the one-way rule',
      gap +
        'Both ' +
        (z.exception > 0 ? '00 and 11' : '01 and 10') +
        ' increased while the other two patterns fell. This can occur by chance.',
    );
  } else {
    summary(
      el('logic'),
      'One-way shifts could explain these counts',
      gap + 'Other explanations are possible.',
    );
  }
  pattern(x, y, z);
  const checked = table(
    ['Batch', 'Right among left', 'Right overall', 'Exception'],
    h.blocks.map((a, j) => {
      const d = info(a);
      return [
        ['First', 'Check 1', 'Check 2'][j],
        pp(d.within, false),
        pp(d.right, false),
        pp(d.exception, false),
      ];
    }),
    batch,
  );
  const needed = (k) =>
    ({
      sites: 'the individual rates were enough',
      original: 'the original pairs alone were enough',
      alternative: 'the edited pairs alone were enough',
      either: 'either set of pairs was enough',
      both: 'both sets of pairs were needed',
      below: 'the change missed the cutoff',
    })[k] || 'the group was too small';
  const comment =
    m === 'within' && h.keep[1] === h.keep[2]
      ? 'In both checks, ' + needed(h.keep[1]) + '.'
      : m === 'within'
        ? 'In check 1, ' + needed(h.keep[1]) + '. In check 2, ' + needed(h.keep[2]) + '.'
        : '';
  const notes =
    m === 'within'
      ? comment
      : 'Crossed checks · ' +
        pp(h.cross_bc) +
        ' and ' +
        pp(h.cross_cb) +
        '. These compare the original from one check with the edit from the other.';
  el('held').replaceChildren(
    checked,
    node(
      'p',
      'Percentage points. A positive exception favors 00 and 11. A negative one favors 01 and 10.',
      'fine',
    ),
    node('p', notes),
  );
  const a = h.original;
  if (a) {
    const n = total(a.slice(0, 4)),
      members = a[2] + a[3];
    const tail = members
      ? 'Among ' +
        members +
        ' readable molecules with left protection, ' +
        a[3] +
        ' also had right protection. '
      : 'There are no jointly readable rows protected on the left. ';
    summary(
      el('original'),
      'Measured original · ' + fmt(n) + ' / ' + fmt(total(a)) + ' molecules with both calls',
      tail + 'These counts cannot confirm the edit prediction.',
    );
  } else
    summary(
      el('original'),
      'Original coverage unknown',
      'No measured original molecules were supplied here.',
    );
}

function start() {
  const sizes = group(rows.map((r) => r.changes.length)).sort((a, b) => a - b);
  options(el('size'), [
    ...sizes.map((n) => [n, n === 1 ? 'Single edits' : n + ' changed bases']),
    ['all', 'All versions'],
  ]);
  options(
    el('jump'),
    rows
      .slice()
      .sort((a, b) => lexical(a.edit, b.edit))
      .map((r) => [r.edit, r.edit]),
  );
  el('cutoff').textContent =
    'At least five left-protected draws per version are required. We choose the largest absolute conditional change that reaches ' +
    panel.points +
    ' percentage points and needs paired counts to establish the cutoff. Both later batches must reach that cutoff in the original direction to count as repeated.';
  el('eligibility').textContent =
    'The scan uses shared measurable positions. ' +
    (panel.guard >= 0
      ? 'It excludes positions within ' + panel.guard + ' bases of a change. '
      : 'No extra distance filter is applied. ') +
    'Coordinates count from zero. A row without an eligible pair is distinct from an unchanged pair.';
  for (const id of ['mode', 'size'])
    el(id).onchange = () => {
      filters();
      apply();
    };
  el('filter').onchange = () => apply(selected?.edit);
  el('region').onchange = () => chooseRegion(el('region').value);
  for (const [b, s] of [
    ['prev', -1],
    ['next', 1],
  ])
    el(b).onclick = () => chooseRegion(regionNames[regionNames.indexOf(el('region').value) + s]);
  el('clear').onclick = () => {
    el('filter').value = 'all';
    apply();
  };
  el('jump').onchange = () => {
    const r = byEdit.get(el('jump').value);
    if (!base().includes(r)) {
      el('size').value = String(r.changes.length);
      filters();
    }
    if (!matches(r, el('filter').value)) el('filter').value = 'all';
    apply(r.edit);
  };
  for (const b of el('details').querySelectorAll('[data-step]')) {
    b.onclick = () => {
      batch = Number(b.dataset.step);
      detail();
    };
  }
  filters();
  apply();
}
start();
