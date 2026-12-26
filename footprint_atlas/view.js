'use strict';
const $ = (id) => document.getElementById(id);
const data = JSON.parse($('data').textContent);
const cfg = data.settings;
const plans = new Map(data.decisions.map((x) => [x.edit, x]));
const navy = '#152f43',
  blue = '#335a87',
  sea = '#006c61',
  mute = '#4d6370',
  warm = '#a84e1e';
const fmt = (x) => x.toLocaleString('en-US');
const pct = (x) => (x == null ? '—' : (100 * x).toFixed(1) + '%');
const points = (x) => (x > 0 ? '+' : '') + (100 * x).toFixed(1) + ' pp';
const diff = (a, b) => (Math.abs(a - b) < 1e-10 ? points(a) : points(a) + ' to ' + points(b));
const range = (a, b) => (a == null ? '—' : Math.abs(a - b) < 1e-10 ? pct(a) : pct(a) + '–' + pct(b));
const esc = (x) =>
  String(x).replace(
    /[&<>"']/g,
    (a) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' })[a],
  );
const ratio = (a) => (a && a[1] ? a[0] / a[1] : null);
const label = (x) => (x === 'wt' ? 'Original' : 'Alternative');
const status = {
  complete: 'Groups available',
  bounded: 'Missing calls',
  flanks_only: 'Outside sites sparse',
  grid_changed: 'Measurement sites changed',
  few_flank_sites: 'Too few flank sites',
  few_sites: 'Too few sites',
  few_draws: 'Awaiting later draws',
  missing_calls: 'Missing predictions',
  no_rows: 'No comparable rows',
  few_joint_reads: 'Too few joint calls',
  scored: 'Pairs checked',
};
const shield = (reason) => status[reason] || reason;
const kind = (s) => (s === 'predicted' ? 'Predictions' : 'Measurements');
const rank = (x) => plans.get(x.edit)?.rank ?? Infinity;
const records = data.records.slice().sort((a, b) => rank(a) - rank(b) || a.edit.localeCompare(b.edit));
const unique = [...new Set(records.map((r) => r.edit))];
const channels = [...new Set(records.map((r) => r.source))];
let current = records[0],
  tab = 'groups',
  matching = [];
const legend = `<div class="legend"><span class="wt"><i></i>Original</span><span class="alt"><i></i>Alternative</span></div>`;
const table = (
  head,
  rows,
) => `<div class="scroll"><table><thead><tr>${head.map((x) => `<th scope="col">${x}</th>`).join('')}</tr></thead>
  <tbody>${rows.map((row) => `<tr>${row.map((x) => `<td>${x}</td>`).join('')}</tr>`).join('')}</tbody></table></div>`;
function options(elem, pairs) {
  elem.replaceChildren(...pairs.map(([v, n]) => new Option(n, v)));
}
function init() {
  $('version').textContent = 'v' + data.version;
  if (records[0].label.startsWith('Saved mouse')) {
    $('credit').textContent =
      ' · Analysis of simulated edits using Kundaje Lab SMFNet. Source data under CC BY 4.0. See the Footprint Atlas repository for methods and credits.';
  }
  $('parameters').textContent =
    `Sites within ${cfg.guard} bases of a change are excluded. Flanks span ${cfg.radius} bases. Each side needs ${cfg.min_sites} sites. High means at least ${cfg.threshold}% protected. A large pair difference starts at ${cfg.pair_points} percentage points. The quiet threshold is ${cfg.site_points} points.`.replace(
      'Sites within -1 bases of a change are excluded.',
      'All sites were requested.',
    );
  $('guide').onclick = () => {
    $('explain').hidden = !$('explain').hidden;
    $('guide').setAttribute('aria-expanded', String(!$('explain').hidden));
  };
  const number = (x, name) => `<span><strong>${fmt(x)}</strong>${name}</span>`;
  $('topline').innerHTML =
    number(new Set(records.map((r) => r.window)).size, 'windows') +
    number(unique.length, 'edits') +
    (plans.size
      ? number(data.decisions.filter((x) => x.decision === 'priority').length, 'prioritized') +
        number(data.decisions.filter((x) => x.decision === 'audit').length, 'for audit')
      : '') +
    (data.portable
      ? '<span class="tag">Excerpt · ranks from 790 edits</span>'
      : '<span class="tag">Offline report</span>') +
    (data.changes_map ? '<a class="tag" href="changes.html">Compare edits by shared pairs →</a>' : '');
  options(
    $('source'),
    channels.map((x) => [x, kind(x)]),
  );
  $('source').hidden = channels.length < 2;
  options($('scope'), [
    ['all', 'All edits'],
    ...(plans.size
      ? [
          ['priority', 'Priority'],
          ['audit', 'Audit'],
          ['defer', 'Deferred'],
          ['quiet', 'Quiet endpoints'],
        ]
      : []),
    ['links', 'Large pair shift'],
    ['paired', 'Only paired flanks ≥10 pp'],
    ...(records.some((r) => r.stress)
      ? [
          ['masked', 'All masks · ≥10 pp'],
          ['bracketed', 'Both sides · ≥10 pp'],
        ]
      : []),
    ['gap', 'Limited coverage'],
  ]);
  if (data.portable) {
    $('search').placeholder = 'Find an included edit';
    $('explain').insertAdjacentHTML(
      'afterbegin',
      '<p>This excerpt contains selected simulated mouse examples. Ranks and filters come from the full panel. Run the software for all 790 comparisons, downloadable tables and network files.</p>',
    );
  }
  const a = data.audit;
  $('note').innerHTML =
    a && a.pool
      ? `<h3>Shortlist audit</h3><p class="dim">${a.sample} of ${a.pool} lower-ranked edits were reserved for a random check. ${a.audited_hits} flagged, ${a.missing} unavailable. Based on that sample alone, the 95% range is ${a.low} to ${a.high} flags in this pool. The complete set of available results has ${a.known_hits} known flags there and ${a.remaining_unknown} still unchecked. The audit describes a model screening rule.</p>`
      : '';
  $('order').textContent = plans.size ? 'Pilot rank' : 'By window';
  $('search').oninput = () => filter(false);
  $('scope').onchange = () => filter(false);
  $('source').onchange = () => filter(true);
  for (const btn of $('tabs').querySelectorAll('button'))
    btn.onclick = () => {
      tab = btn.dataset.tab;
      draw();
    };
  filter(true);
}
function filter(keep) {
  const term = $('search').value.toLowerCase().trim(),
    scope = $('scope').value;
  matching = records.filter((r) => {
    if (r.source !== $('source').value || !r.edit.toLowerCase().includes(term)) return false;
    if (scope === 'all') return true;
    if (scope === 'masked') return r.stress?.all?.low >= 0.1;
    if (scope === 'bracketed') return r.stress?.bracketed?.low >= 0.1;
    if (scope === 'paired') return r.map.distance?.flanks?.crosses;
    if (scope === 'links') return r.pairs.large > 0;
    if (scope === 'quiet') return r.pairs.quiet > 0;
    if (scope === 'gap')
      return r.grid !== 'matched' || r.map.status !== 'complete' || r.pairs.status !== 'scored';
    return scope === plans.get(r.edit)?.decision;
  });
  if (['quiet', 'masked', 'bracketed'].includes(scope) && $('source').value === 'measured') {
    $('scope').value = 'all';
    return filter(true);
  }
  current = (keep && matching.find((r) => r.edit === current?.edit)) || matching[0];
  for (const key of ['quiet', 'masked', 'bracketed'])
    $('scope')
      .querySelector('[value="' + key + '"]')
      ?.toggleAttribute('disabled', $('source').value === 'measured');
  $('total').textContent = fmt(matching.length) + ' of ' + fmt(unique.length);
  $('list').replaceChildren(
    ...matching.map((r) => {
      const d = plans.get(r.edit),
        b = document.createElement('button');
      const note =
        r.grid !== 'matched'
          ? shield('grid_changed')
          : r.map.distance?.flanks?.crosses
            ? 'Only paired flanks ≥10 pp'
            : r.pairs.status !== 'scored'
              ? shield(r.pairs.status)
              : r.pairs.quiet > 0
                ? 'Quiet endpoints'
                : r.pairs.large > 0
                  ? 'Large pair shift'
                  : r.map.status !== 'complete'
                    ? shield(r.map.status)
                    : 'No flagged site pairs';
      b.innerHTML = `<span class="name"><b>${esc(r.edit)}</b><small>${esc(note)}</small></span><span class="rank">${d?.rank ? '#' + d.rank : ''}</span>`;
      b.setAttribute('aria-current', String(current === r));
      b.onclick = () => {
        $('list').querySelector('[aria-current=true]')?.setAttribute('aria-current', 'false');
        b.setAttribute('aria-current', 'true');
        current = r;
        draw();
      };
      return b;
    }),
  );
  if (!matching.length)
    $('list').innerHTML = ['masked', 'bracketed'].includes(scope)
      ? '<p class="notice">No matching lower bound reaches 10 points. A missing comparison cannot count as a negative. Choose All edits to return.</p>'
      : '<p class="notice">No matches. Try a shorter name or choose All edits.</p>';
  $('list').scrollTo(0, 0);
  draw();
}
function draw() {
  const r = current;
  $('view').hidden = !r;
  if (!r) return;
  const d = plans.get(r.edit),
    m = r.map,
    s = r.pairs;
  const tag = d?.decision ?? 'Measured';
  const what = r.source === 'predicted' ? 'model draws' : 'measured rows';
  const title = r.label.startsWith('Synthetic')
    ? 'Synthetic example'
    : r.source === 'predicted'
      ? 'Model predictions'
      : 'Measured calls';
  const sourceNotice =
    r.source === 'predicted'
      ? 'The edited DNA here has model predictions.'
      : 'Separate molecules, grouped by DNA version.';
  $('title').innerHTML =
    `<div class="eyebrow">${title} &nbsp; / &nbsp; ${esc(r.window)}</div>
    <div class="titleline"><h1>${esc(r.edit)}</h1><span class="chip ${tag === 'unresolved' ? 'amber' : ''}">${esc(tag[0].toUpperCase() + tag.slice(1))}${d?.rank ? ' · #' + d.rank : ''}</span></div>
    <p class="dim">${s.n_ref} original and ${s.n_alt} alternative ${what} · ${fmt(s.pairs)} pairs checked · Edit at ${r.changes.join(', ')}</p>` +
    (r.grid !== 'matched'
      ? `<div class="notice"><b>Measurement grid changed.</b> ${r.lost.length} lost and ${r.gained.length} gained. ${r.grid === 'shared_only' ? 'Only shared sites enter the comparison.' : 'This comparison stays unresolved. Inspect Coverage for the original readings.'}</div>`
      : '') +
    (r.warning ? `<div class="notice">${esc(r.warning)}</div>` : '');
  for (const btn of $('tabs').querySelectorAll('button'))
    btn.setAttribute('aria-pressed', String(btn.dataset.tab === tab));
  $('body').innerHTML =
    tab === 'groups'
      ? groups(r)
      : tab === 'agreements'
        ? pairs(r)
        : tab === 'coverage'
          ? coverage(r)
          : windowView(r);
  if ($('footWidth')) wireCoverage(r);
  if ($('editsHere'))
    for (const b of $('editsHere').querySelectorAll('button[data-edit]')) {
      b.onclick = () => {
        $('search').value = '';
        $('scope').value = 'all';
        current = records.find((x) => x.edit === b.dataset.edit && x.source === r.source);
        tab = 'groups';
        filter(true);
        $('list')
          .querySelector('[aria-current=true]')
          ?.scrollIntoView({ block: 'nearest', inline: 'nearest' });
        $('view').scrollIntoView({ block: 'start' });
        $('tabs').querySelector('button').focus({ preventScroll: true });
      };
    }
  if (tab === 'groups' || tab === 'agreements')
    $('body').insertAdjacentHTML('beforeend', localContext(r) + confirmation(r));
  if ($('pairSelect')) {
    $('pairSelect').onchange = () => example(r);
    example(r);
  }
  if ($('profileFigure')) wireProfile(r);
  if (data.portable) {
    $('files').textContent = 'Portable example · ' + sourceNotice;
    return;
  }
  $('files').innerHTML =
    `<a download href="${esc(r.graph)}">Network · GraphML</a><a download href="${esc(r.counts)}">All pairs · CSV.gz</a>${r.pairs.information?.length ? '<a download href="pair_evidence.csv">What pairing adds · CSV</a>' : ''}${r.pairs.repeat?.length ? '<a download href="pair_repeat.csv">Pilot checks · CSV</a>' : ''}<a download href="groups.graphml">All maps · GraphML</a><a download href="sites.csv.gz">All sites · CSV.gz</a><a download href="profiles.csv.gz">Within groups · CSV.gz</a><a download href="placements.csv.gz">Coverage · CSV.gz</a>${originalFor(r)?.counts ? `<a download href="${esc(originalFor(r).counts)}">Measured original · CSV.gz</a>` : ''}<span class="fine">${sourceNotice}</span>`;
}

const svgText = (x, y, s, size = 14, fill = navy, weight = 550, anchor = 'middle') =>
  `<text x="${x}" y="${y}" text-anchor="${anchor}" font-size="${size}" fill="${fill}" font-weight="${weight}">${esc(s)}</text>`;
const pctGroup = (a) => range(a.definite / a.n, a.possible / a.n);
const outside = (a) => range(a.outside_low, a.outside_high);
const states = { LL: 'Low / Low', LH: 'Low / High', HL: 'High / Low', HH: 'High / High' };
const stateDots = (state, x, y) =>
  state
    .split('')
    .map(
      (k, j) =>
        `<circle cx="${x + 16 * j}" cy="${y}" r="5.8" fill="${k === 'H' ? navy : '#fff'}" stroke="${navy}" stroke-width="1.6"/>`,
    )
    .join('');
function network(h) {
  const doRange = h.groups.some((g) =>
    [g.wt, g.alt].some((a) => a.definite !== a.possible || a.outside_low !== a.outside_high),
  );
  if (doRange) return '';
  const svg = [
    svgText(223, 22, 'Left / right', 14, mute),
    svgText(391, 22, 'Share of molecules', 14, mute),
    svgText(562, 22, 'Outside protection', 14, mute),
  ];
  for (let j = 0; j < 4; j++) {
    const g = h.groups[j],
      y = 66 + j * 66;
    for (const [k, x, to, c] of [
      ['wt', 56, 154, blue],
      ['alt', 744, 646, sea],
    ]) {
      const a = g[k],
        width = a.definite / a.n;
      if (width > 0)
        svg.push(
          `<path d="M${x},165 C${(x + to) / 2},165 ${(x + to) / 2},${y} ${to},${y}" fill="none" stroke="${c}" stroke-opacity=".64" stroke-width="${1.1 + width * 19}" />`,
        );
    }
    svg.push(
      `<rect x="154" y="${y - 27}" width="492" height="54" rx="9" fill="${j % 2 ? '#f4f8f9' : '#fff'}" stroke="#cedbe0"/>`,
      stateDots(g.state, 172, y),
      svgText(204, y + 5, states[g.state], 15, navy, 610, 'start'),
    );
    for (const [pos, fn] of [
      [391, pctGroup],
      [562, outside],
    ]) {
      svg.push(
        svgText(pos - 11, y + 5, fn(g.wt), 16, blue, 660, 'end'),
        svgText(pos, y + 4, '/', 15, mute, 450),
        svgText(pos + 11, y + 5, fn(g.alt), 16, sea, 660, 'start'),
      );
    }
  }
  for (const [x, c, name] of [
    [56, blue, 'Original'],
    [744, sea, 'Alternative'],
  ]) {
    svg.push(
      `<rect x="${x - 51}" y="135" width="102" height="60" rx="12" fill="${c}"/>`,
      svgText(x, 161, name, 14, '#fff', 700),
      svgText(x, 180, (x === 56 ? h.groups[0].wt.n : h.groups[0].alt.n) + ' rows', 13, '#fff', 500),
    );
  }
  return `<svg class="chart bigmap" viewBox="0 0 800 304" aria-label="Each link width represents the fraction of molecules in a group. Exact numbers in the table below." role="img">${svg.join('')}</svg>`;
}
function groupTable(h) {
  return table(
    ['Flanks', 'DNA', 'Count', 'Share', 'Outside', 'Spread'],
    h.groups.flatMap((g) =>
      ['wt', 'alt'].map((k) => {
        const a = g[k];
        return [
          states[g.state],
          `<span class="${k}">${label(k)}</span>`,
          a.definite === a.possible ? a.definite : a.definite + '–' + a.possible,
          pctGroup(a),
          outside(a),
          pct(a.sd),
        ];
      }),
    ),
  );
}
function stack(h) {
  const col = (v, fn) => `<span class="wt">${fn(v.wt)}</span> / <span class="alt">${fn(v.alt)}</span>`;
  const html = h.groups
    .map(
      (g) => `<div class="groupRow"><b>${states[g.state]}</b>
  <div>Share</div><div>${col(g, pctGroup)}</div><div>Outside</div><div>${col(g, outside)}</div></div>`,
    )
    .join('');
  return `<div class="mobileRows">${html}</div>`;
}
const originalFor = (r) =>
  r.source === 'predicted' && Object.hasOwn(data.originals || {}, r.window)
    ? data.originals[r.window]
    : null;
const spanPoints = (a, b) =>
  a == null
    ? '—'
    : (a * 100).toFixed(1) + (Math.abs(a - b) < 1e-10 ? '' : '–' + (b * 100).toFixed(1)) + ' pp';
const winningSet = (s) =>
  ({
    'HL|HH': 'High on left',
    'LH|HH': 'High on right',
    'LL|LH': 'Low on left',
    'LL|HL': 'Low on right',
  })[s] || (s ? s.split('|').join(' or ') : '—');
function flankComparison(r) {
  const g = r.map.distance;
  if (!g?.flanks) return '';
  const scenarios = [[r.stress ? 'Complete predictions' : 'Supplied data', g]];
  if (r.stress) {
    scenarios.push(['All original masks', r.stress.all]);
    if (r.stress.bracketed) scenarios.push(['Calls on both sides', r.stress.bracketed]);
  }
  const rows = scenarios.map(([title, d]) => [
    title,
    ...[d.flanks.left, d.flanks.right, d.low, d.flanks.gain].map((v) => spanPoints(v, v)),
    d.flanks.crosses ? 'Only paired' : d.low >= 0.1 ? 'Either method' : 'Neither',
  ]);
  const claim = g.flanks.crosses
    ? 'Only paired flanks reach 10 points in the supplied data.'
    : g.low >= 0.1
      ? 'A single flank already reaches 10 points.'
      : 'Neither comparison requires a difference of 10 points.';
  return `<details id="flankCheck"><summary>Does keeping the two sides paired help?</summary>
    <p class="dim">${claim} Each side summarizes protection on a molecule as high or low. The paired comparison keeps track of which left and right labels occur on the same molecule.</p>
    ${table(['Data', 'Left', 'Right', 'Paired', 'Added', 'At 10 pp'], rows)}
    <p class="fine">Values are minimum differences in percentage points. Added is the paired minimum minus the larger of the two single-side minima. This compares summaries. Sampling noise or small changes on both sides can produce a gain without protein cooperation.</p></details>`;
}
function uncertainty(r) {
  const g = r.map.distance,
    q = r.stress;
  if (!g) return '';
  if (!q)
    return `<p class="dim intro">Overall group difference (total variation) <b>${spanPoints(g.low, g.high)}</b>. The range allows fractional assignments of uncertain rows. Sampling error remains.</p>`;
  const line = (name, n, lo, hi, witness) => {
    const start = 100 * lo,
      stop = 100 * hi;
    return `<div class="rangeItem"><span>${name}${n ? `<small>${n} original masks</small>` : ''}</span>
     <svg aria-hidden="true" viewBox="0 0 300 24" class="rangeBar">
       <path d="M5 12H295" stroke="#e1eaed" stroke-width="7" stroke-linecap="round"/>
       <path d="M${5 + start * 2.9} 12H${5 + stop * 2.9}" stroke="${sea}" stroke-width="7" stroke-linecap="round"/>
       <circle cx="${5 + q.all.complete * 290}" cy="12" r="5.2" stroke="white" stroke-width="1.2" fill="${blue}"/>
     </svg>
     <b>${spanPoints(lo, hi)}${lo > 0 && witness ? `<small>Floor from ${winningSet(witness)}</small>` : ''}</b></div>`;
  };
  const t = q.bracketed;
  return `<section class="panel stress">
   <h2>How much could missing readings hide?</h2>
   <p class="dim intro">Compare all four group shares at once. The blue dot shows the difference using complete predictions. The green line shows every possible size after hiding calls.</p>
   <div class="rangeScale" aria-hidden="true"><span></span><span>0 <em>50</em> 100 pp</span><span></span></div>
   ${line('Complete predictions', 0, g.low, g.high)}
   ${line('All original reads', q.all.masks, q.all.low, q.all.high, q.all.witness)}
   ${t ? line('Calls on both sides', t.masks, t.low, t.high, t.witness) : '<p class="fine">Fewer than 20 original rows have calls beyond both flanks. The narrower check is unavailable.</p>'}
   <p class="fine">Both lines describe model predictions after applying missing-call patterns from the original DNA. The subset keeps reads with a call beyond each flank. This changes which reads count. The ranges cover missing data only.</p>
   <details><summary>What does this difference mean?</summary><p class="dim">A difference of 10 percentage points means moving 10% of the total share between groups would make their frequencies match. This is total variation. We compare distributions without tracking individual molecules. A floor above zero means missing calls alone cannot erase the entire difference under this check.</p>
   <p class="dim intro">Each predicted row receives each original pattern of missing calls once. This assumes those patterns transfer to either DNA version independently of the predicted state. It cannot validate the edit. Inspect the Coverage tab for the experimental calls.</p></details>
   </section>`;
}
function originalBox(r) {
  const w = originalFor(r);
  if (!w) return '';
  const a = w.assignment;
  if (!a.groups || !r.map.groups.length)
    return `<p class="notice">The original has ${w.rows} measured rows. This map is unresolved.</p>`;
  const gap = a.later_gap;
  const detail = gap
    ? gap.distance > 0
      ? `Even with the most favorable allocation of unknowns, the predicted and measured shares on the original DNA differ by at least ${spanPoints(gap.distance, gap.distance)}. For ${winningSet(gap.witness)}, the model has ${gap.minimum_predicted}/128 while at most ${gap.maximum_observed}/${w.rows} measured rows could fit.`
      : 'The measured ranges allow the original prediction if ambiguous rows can be split between groups. That alone cannot confirm its accuracy.'
    : 'The original model comparison needs 128 complete later draws on the flanks.';
  return `<details class="measuredBox"><summary>Original experiment · ${a.resolved} of ${w.rows} rows have one clear group</summary>
    <p class="dim">Only original DNA enters this check. A measured molecule may fit more than one group when some calls are missing.</p>
    ${table(
      ['Flanks', 'Definite', 'Possible', 'Allowed share', 'Predicted'],
      a.groups.map((v, i) => [
        states[v.state],
        v.definite,
        v.possible,
        range(v.definite / w.rows, v.possible / w.rows),
        pctGroup(r.map.groups[i].wt),
      ]),
    )}
    <p class="dim intro">${detail}</p><p class="fine">Possible counts include definite ones. A row can count as possible for several groups. Sampling noise and model error can both affect this comparison.</p></details>`;
}

function groups(r) {
  const h = r.map;
  let head = `<div class="row"><h2>How the molecules group</h2>${legend}</div>
   <p class="dim intro">High means at least ${cfg.threshold}% protected. Each group describes the left flank (${h.left} sites) and right flank (${h.right}). The outside column averages ${h.outside} other sites on those same molecules.</p>`;
  if (h.groups.length) {
    const graph = network(h);
    head += graph + `<div class="${graph ? 'smallmap' : ''}">${stack(h)}</div>`;
    if (h.partial_calls)
      head +=
        '<div class="notice">Missing calls can affect group labels or outside protection. Ranges include all possible completions. Upper bounds can overlap.</div>';
    if (h.status === 'flanks_only')
      head +=
        '<div class="notice">Too few positions outside the flanks for the within-group comparison.</div>';
    let findings = [];
    for (const g of h.groups) {
      const a = g.wt,
        b = g.alt;
      const values = [
        ['share', b.definite / b.n - a.possible / a.n, b.possible / b.n - a.definite / a.n],
      ];
      if (a.outside_low != null && b.outside_low != null)
        values.push(['outside', b.outside_low - a.outside_high, b.outside_high - a.outside_low]);
      for (const [what, lo, hi] of values)
        if (lo > 1e-8 || hi < -1e-8)
          findings.push({
            what,
            lo,
            hi,
            name: states[g.state],
            depth: [a.definite, b.definite],
            size: Math.min(Math.abs(lo), Math.abs(hi)),
          });
    }
    const strongest = (what) =>
      findings.filter((f) => f.what === what).sort((a, b) => b.size - a.size)[0];
    const x = strongest('share'),
      y = strongest('outside');
    const a = x
      ? `The largest shift in group share is <b>${x.name}</b> (${diff(x.lo, x.hi)}).`
      : 'No individual group has a shift with a fixed sign.';
    const b = y
      ? `The largest within-group difference outside the flanks is in <b>${y.name}</b> (${diff(y.lo, y.hi)}). This comparison includes ${y.depth[0]} original and ${y.depth[1]} alternative molecules with known group labels.`
      : 'No supported group shows a definite direction of change outside the flanks.';
    head += `<div class="explain">${a} ${b}</div><details><summary>Counts and variation within each group</summary>${groupTable(h)}
     <p class="fine">Outside is the mean protection per row. Spread is its standard deviation. A dash indicates fewer than five definite members, insufficient sites or uncertain spread.</p></details>`;
  } else
    head += `<div class="notice">${shield(h.status)}. The group comparison stays unresolved.</div>`;
  return (
    head +
    originalBox(r) +
    uncertainty(r) +
    flankComparison(r) +
    breakdown(h) +
    settingsTable(r) +
    profile(r)
  );
}
function profile(r) {
  const options = r.map.groups
    .map((g) => `<option value="${g.state}">Within ${states[g.state]}</option>`)
    .join('');
  return `<section class="panel"><div class="row profile-control"><h2>Protection by position</h2>
      ${options ? `<select aria-label="Molecules to include in the position profile" id="profileGroup"><option value="">All molecules</option>${options}</select>` : ''}
    </div><div id="profileFigure"></div></section>`;
}
function profileEntries(r, g) {
  let k = 0;
  return r.sites.map((s) => {
    const keep = g ? s.group_grid : s.pair_grid;
    function get(channel) {
      if (!g) {
        const info = s[channel];
        const q = ratio(info);
        return { called: info?.[1], protected: info?.[0], n: info?.[2], lo: q, hi: q };
      }
      if (!keep) return {};
      const value = g[channel],
        n = value.definite;
      const [z, m, a, b] = value.profile[k];
      // Exact pointwise bounds. Optional rows may require a particular call
      // to meet the group's threshold at this very position.
      return {
        called: m,
        protected: z,
        n,
        lo: n >= 5 ? z / (n + a) : null,
        hi: n >= 5 ? (n + b - m + z) / (n + b) : null,
      };
    }
    const wt = get('wt'),
      alt = get('alt');
    if (keep) k++;
    const supported = keep && wt.lo != null && alt.lo != null;
    return {
      position: s.position,
      zone: s.zone,
      reason: g ? s.group_reason : s.pair_reason,
      keep,
      wt,
      alt,
      lo: supported ? alt.lo - wt.hi : null,
      hi: supported ? alt.hi - wt.lo : null,
    };
  });
}
function wireProfile(r) {
  const chooser = $('profileGroup');
  let chosen = -1;
  function draw() {
    const g = r.map.groups.find((x) => x.state === chooser?.value);
    const sites = profileEntries(r, g);
    const L = 38,
      R = 789,
      Y = 100,
      scale = 72;
    const x = (p) => L + ((p - r.start) / (r.stop - r.start)) * (R - L);
    const svg = [];
    if (g) {
      const l = x(Math.max(r.start, Math.min(r.stop, r.map.center - cfg.radius)));
      const u = x(Math.max(r.start, Math.min(r.stop, r.map.center + cfg.radius)));
      svg.push(`<rect x="${l}" y="15" width="${u - l}" height="164" fill="#ecf0f4"/>`);
    }
    for (const v of [-1, 0, 1]) {
      const y = Y - scale * v;
      svg.push(
        `<line x1="${L}" y1="${y}" x2="${R}" y2="${y}" stroke="${v ? '#dfe7e9' : '#647b85'}" stroke-width="1"/>`,
        svgText(L - 6, y + 4, v * 100, 12, mute, 500, 'end'),
      );
    }
    for (const change of r.changes)
      if (change >= r.start && change < r.stop)
        svg.push(
          `<path d="M${x(change)} 15v164" stroke="${warm}" stroke-dasharray="4,4" stroke-width="2"/>`,
        );
    for (const site of sites) {
      const { lo, hi } = site,
        at = x(site.position);
      if (lo == null) {
        svg.push(`<path d="M${at - 3} 97l6 6m0 -6l-6 6" stroke="#657884" stroke-width="1.3"/>`);
        continue;
      }
      const y = Y - lo * scale,
        top = Y - hi * scale,
        ink = lo > 0 ? sea : hi < 0 ? blue : mute;
      if (Math.abs(hi - lo) < 1e-12)
        svg.push(
          `<path d="M${at} ${Y}V${y}" stroke="${ink}" stroke-width="2.3"/><circle cx="${at}" cy="${y}" r="2.3" fill="${ink}"/>`,
        );
      else
        svg.push(
          `<path d="M${at} ${y}V${top}m-2 0h4M${at - 2} ${y}h4" fill="none" stroke="${ink}" stroke-width="1.7"/>`,
        );
    }
    for (const [p, where] of [
      [r.start, 'start'],
      [Math.floor((r.start + r.stop) / 2), 'middle'],
      [r.stop - 1, 'end'],
    ])
      svg.push(svgText(x(p), 191, p + ' bp', 13, mute, 500, where));
    const known = sites.filter((s) => s.lo != null);
    let summary = 'No comparable calls for a position profile.';
    if (g) {
      const a = g.wt.definite,
        b = g.alt.definite;
      summary = `<b>${states[g.state]}</b> · ${a} original and ${b} alternative definite members. `;
      summary +=
        Math.min(a, b) < 5
          ? 'At least five per version are needed to compare this group.'
          : 'The shaded positions inside the flanks help define this group. Use the outside positions to check other parts of the same molecules.';
    } else if (known.length) {
      const biggest = known.reduce((a, b) => (Math.abs(a.lo) >= Math.abs(b.lo) ? a : b));
      const mean = known.reduce((a, b) => a + b.lo, 0) / known.length;
      summary = `The mean change over ${known.length} comparable sites is <b>${points(mean)}</b>. The largest shift is <b>${points(biggest.lo)}</b> at position ${biggest.position}.`;
    }
    const caution = g
      ? 'Capped lines cover possible values under missing readings and uncertain group membership. Sampling error can be large. Groups are selected on protection, so apparent differences inside them can reflect which rows entered the group.'
      : 'The all-molecule profile uses called rows only. The pair and group filters can use different positions.';
    $('profileFigure').innerHTML = `<p class="dim">${summary}</p>
      <svg id="strip" role="img" tabindex="0" aria-label="Alternative minus original protection by position. Move left or right to inspect sites." class="chart" viewBox="0 0 810 200">${svg.join('')}<path id="cursor" stroke="${navy}" stroke-width="1.3" stroke-dasharray="3,3"/></svg>
      <div id="tip" class="site-tip" aria-live="polite"></div>
      <p class="fine">Change in percentage points (pp). Orange marks the edit. Crosses indicate excluded or unavailable values. ${caution}</p>`;
    const el = $('strip'),
      tip = $('tip');
    if (!sites.length) {
      tip.textContent = 'There are no sites in this window.';
      return;
    }
    function select(i) {
      chosen = Math.max(0, Math.min(i, sites.length - 1));
      const s = sites[chosen];
      function print(v) {
        if (v.n == null) return g ? 'excluded' : 'no site';
        const count = `${v.protected}/${v.called} called`;
        if (g) return `${range(v.lo, v.hi)} (${count} protected among definite members)`;
        return `${pct(v.lo)} (${count} protected)`;
      }
      tip.textContent =
        `Position ${s.position} · ${s.zone} · ` +
        (g && !s.keep ? shield(s.reason) : `Original ${print(s.wt)} · Alternative ${print(s.alt)}`) +
        (!s.keep && !g ? ' · Excluded' : '') +
        (s.lo == null ? '' : ` · ${diff(s.lo, s.hi)}`);
      $('cursor').setAttribute('d', 'M' + x(s.position) + ' 15v161');
    }
    function point(e) {
      const box = el.getBoundingClientRect(),
        p =
          r.start + ((((e.clientX - box.left) / box.width) * 810 - L) / (R - L)) * (r.stop - r.start);
      select(
        sites.reduce(
          (k, s, i) => (Math.abs(s.position - p) < Math.abs(sites[k].position - p) ? i : k),
          0,
        ),
      );
    }
    el.addEventListener('pointermove', point);
    el.addEventListener('click', point);
    el.addEventListener('keydown', (e) => {
      if (['ArrowLeft', 'ArrowRight', 'Home', 'End'].includes(e.key)) {
        e.preventDefault();
        select(
          e.key === 'Home'
            ? 0
            : e.key === 'End'
              ? sites.length - 1
              : chosen + (e.key === 'ArrowLeft' ? -1 : 1),
        );
      }
    });
    // Keep the cursor at the same coordinate when comparing groups.
    if (chosen < 0) chosen = sites.findIndex((s) => s.keep && s.zone === 'outside');
    select(chosen);
  }
  if (chooser) chooser.onchange = draw;
  draw();
}

function pairs(r) {
  const m = r.pairs,
    predicted = r.source === 'predicted';
  let head = `<div class="row"><h2>Agreement on the same molecule</h2>${legend}</div><p class="dim intro">Two positions agree when both are accessible or both are protected.</p>`;
  if (m.status !== 'scored')
    return (
      head +
      `<div class="notice">${shield(m.status)}. The comparison is unresolved. See Coverage.</div>`
    );
  const main = predicted
    ? `<b>${fmt(m.large)}</b> of ${fmt(m.pairs)} pairs changed by at least ${cfg.pair_points} percentage points in the same direction in both later batches. <b>${fmt(m.quiet)}</b> passed the separate quiet-endpoint rule.`
    : `<b>${fmt(m.large)}</b> of ${fmt(m.pairs)} pairs retained a difference of at least ${cfg.pair_points} points across all completions of missing calls. ${fmt(m.supported)} had at least five joint calls per version.`;
  const expl = predicted
    ? `The quiet-endpoint rule compares the first 64 with the next 128 draws. Both sites stay within ${cfg.site_points} points in each sample and agreement shifts at least ${cfg.pair_points} points both times. The two rules can flag different pairs. Repeated predictions can still reflect chance.`
    : 'These are descriptive counts across many comparisons. Sampling noise can produce large shifts even with complete readings.';
  head += `<div class="explain">${main}</div>`;
  if (m.repeat?.length) head += repeatSummary(m);
  if (m.information?.length) head += evidenceSummary(m);
  if (m.examples.length) {
    head += `<section class="panel"><div class="row"><h2>Inspect a pair</h2><select id="pairSelect" aria-label="Highlighted pair">${m.examples.map((p, i) => `<option value="${i}">${p.left} / ${p.right}${p.pilot_choice ? ' · Pilot choice' : p.quiet ? ' · Quiet endpoints' : p.large ? ' · Large change' : ' · Best covered'}</option>`).join('')}</select></div>
    <div id="pairExample"></div></section>`;
  }
  return (
    head +
    `<p class="fine intro">${expl} ${data.portable ? 'This excerpt includes selected examples only.' : 'Only selected examples appear here. All tested pairs are available in the CSV below.'}</p>` +
    profile(r)
  );
}
const evidenceNames = ['Both protected', 'Right given left', 'Left given right', 'Excess over product'];
function repeatSummary(m) {
  const outcomes = {
    none: 'No pilot pick',
    few: 'Small group',
    direction: 'Sign failed',
    smaller: 'Below cutoff',
    repeated: 'Repeated',
    linked: 'Needed pairs twice',
  };
  const picked = m.repeat.filter((h) => h.left != null);
  const repeated = picked.filter((h) => ['repeated', 'linked'].includes(h.outcome));
  const block = (h, key) => {
    const u = h[key + '_delta'];
    const what = {below:'Below cutoff', sites:'Sites only', original:'Original', alternative:'Alternative',
      either:'Either version', both:'Both versions'}[h[key + '_keep']];
    return u == null ? '—' : diff(u, u) + ' · ' + fmt(h[key + '_n']) + (what ? '<br>' + what : '');
  };
  const rows = m.repeat.map((h, i) => [
    evidenceNames[i],
    h.left == null ? '—' : h.left + ' / ' + h.right,
    ...['pilot', 'second', 'third'].map((k) => block(h, k)),
    outcomes[h.outcome],
  ]);
  const title = picked.length
    ? `${repeated.length} of ${picked.length} pilot choices repeated in both later batches`
    : 'No pilot pair needed linked data to clear the cutoff';
  return `<details id="pairRepeat"><summary>${title}</summary>
    <p>Choose one pair per measure using only the first 64 draws. Keep the largest change that needs linked data to establish a shift of at least ${m.repeat[0].points} points. Check the same pair and direction in two more batches of 64. Different measures may select the same pair.</p>
    ${table(['Measure', 'Positions', 'Pilot', 'Batch B', 'Batch C', 'Outcome'], rows)}
    <p class="fine">Below each shift we show which version’s pairs to keep alongside site totals. “Either version” means one set of pairs suffices regardless of which you keep. “Both versions” means neither alone is enough.</p>
    <p class="fine">Each change is followed by the smaller group count across versions. Fewer than five leaves a batch unresolved. “Needed pairs twice” means both later changes cleared the cutoff and each needed linked data. “Repeated” means both cleared it and site totals explained at least one. These are checks on simulations. They do not test binding or biological reproducibility.</p></details>`;
}
function evidenceSummary(m) {
  const p = m.information[0].points;
  const body = m.information.map((x, i) => [
    evidenceNames[i],
    ...[x.sites, x.original, x.both, x.below, x.uncertain, x.few].map(fmt),
    x.left == null ? '—' : `${x.left} / ${x.right}`,
  ]);
  return `<details id="evidenceSummary"><summary>What does keeping pairs add across all ${fmt(m.pairs)} links?</summary>
    <p>Count a change of at least ${p} percentage points only if it survives every way of filling missing calls. The first three columns show the first step where we can tell. ${m.repeat?.length ? 'These counts pool the two later batches. Examples chosen after pooling can be extreme by chance.' : ''}</p>
    ${table(['Measure', 'Site totals', '+ Original links', '+ Both versions', 'Smaller', 'Uncertain', 'Too few', 'Example'], body)}
    <p class="fine">"Given left" restricts the group to molecules protected on the left. Excess subtracts the product of the two site percentages expressed as fractions. Too few means fewer than five complete pairs in either version for that group. The example has the largest guaranteed shift among pairs that needed linked information. These are descriptive counts. The same molecules contribute to many pairs.</p></details>`;
}
function evidenceDetail(p) {
  if (!p.evidence) return '';
  const support = (label, h) => [
    label,
    fmt(h.reduce((s, n) => s + n, 0)),
    fmt(h[2] + h[3]),
    fmt(h[1] + h[3]),
  ];
  const body = p.evidence.map((row, i) => [
    evidenceNames[i],
    ...row.map((z) => z ? diff(...z) : 'Unresolved'),
  ]);
  return `<details id="pairEvidence"><summary>Can the site percentages alone tell us what changed?</summary>
    <p>Start with the separate totals at ${p.left} and ${p.right}. Restore the original pairs, then the alternative pairs. Each column shows the possible change in percentage points.</p>
    ${table(['Measure', 'Site totals', '+ Original pairs', '+ Both versions'], body)}
    ${table(['Complete rows', 'Total', 'Protected at ' + p.left, 'Protected at ' + p.right], [support('Original', p.wt), support('Alternative', p.alt)])}
    <p class="fine">Right given left asks how often ${p.right} is protected among molecules protected at ${p.left}. Reverse the roles for left given right. If a group can be empty, its change stays unresolved. The screen sets aside groups with fewer than five complete rows in either version. Ranges include missing calls. Sampling uncertainty and assay mistakes remain possible.</p></details>`;
}
function pairingInfo(r, p) {
  if (!p.paired_wt || !p.paired_alt) return '';
  const predicted = r.source === 'predicted';
  const kind = predicted ? 'draws' : 'reads';
  const entries = [
    ['Original ' + kind, p.paired_wt],
    ['Alternative ' + kind, p.paired_alt],
  ];
  if (p.paired_original) entries.push(['Original experiment', p.paired_original]);
  const rows = entries.map(([label, z]) => {
    const span =
      z.low == null
        ? 'No possible comparison'
        : range(z.low, z.high) + (z.guaranteed ? '' : ' if defined');
    return [label, fmt(z.same), fmt(z.split), pct(z.q), span];
  });
  return `<details id="pairingInfo"><summary>Do the two protected marks fall on the same molecule?</summary>
    <p class="dim intro">Compare two molecules that differ at both positions. Each position is protected on one of the two. The marks can sit together on one molecule or split across the two.</p>
    ${table(['Sample', 'Together', 'Split', 'Together %', 'Allowing missing calls'], rows)}
    <p class="fine">Together and split count comparisons that reuse molecules. A dash means no qualifying comparison. “If defined” means some ways to fill the gaps leave none. The range covers missing calls only. Sampling error and label errors can still matter.</p></details>`;
}
function example(r) {
  const p = r.pairs.examples[Number($('pairSelect').value)],
    m = r.pairs;
  const bar = (k, a, n) =>
    `<div class="barcell ${k}"><span style="width:${(100 * a) / n}%"></span><b>${a} / ${n}</b></div>`;
  const counts = [
    'Accessible / accessible',
    'Accessible / protected',
    'Protected / accessible',
    'Protected / protected',
    'Missing one or both',
  ].map((key, i) => {
    let a = i === 4 ? m.n_ref - p.wt.reduce((u, v) => u + v, 0) : p.wt[i],
      b = i === 4 ? m.n_alt - p.alt.reduce((u, v) => u + v, 0) : p.alt[i];
    return [key, bar('wt', a, m.n_ref), bar('alt', b, m.n_alt)];
  });
  const wide = (a) => a[0] + a[3];
  const interval = (a, k) => range(wide(a) / k, 1 - (a[1] + a[2]) / k);
  let message = `The agreement rate goes from <b>${interval(p.wt, m.n_ref)}</b> to <b>${interval(p.alt, m.n_alt)}</b>. Change <b>${diff(p.low, p.high)}</b>.`;
  if (p.first != null)
    message += ` Pilot ${points(p.pilot)}. Later halves ${points(p.first)} and ${points(p.second)}.`;
  const actual = originalFor(r);
  let baseline = '';
  if (p.original_observed && actual) {
    const total = p.original_observed.reduce((a, b) => a + b, 0);
    baseline = `<p class="notice">Original measurements only · ${total} of ${actual.rows} molecules had both calls. ${wide(p.original_observed)} agreed. Including missing calls, possible agreement is ${interval(p.original_observed, actual.rows)}.</p>`;
  }
  $('pairExample').innerHTML =
    table([p.left + ' / ' + p.right, 'Original', 'Alternative'], counts) +
    `<p class="dim intro">${message}</p>` +
    baseline +
    evidenceDetail(p) +
    pairingInfo(r, p);
}
function coverage(r) {
  const observed = originalFor(r);
  const orig = new Map(observed?.sites.map(([p, m, n]) => [p, [m, n]]) || []);
  const a = r.coverage.filter((x) => x.version === 'wt'),
    b = r.coverage.filter((x) => x.version === 'alt');
  const gaps = r.coverage.filter((x) => x.width === 15);
  const note = gaps
    .map(
      (g) => `${label(g.version)} <b>${g.gap} bases</b>${g.gap ? ' starting at ' + g.gap_start : ''}`,
    )
    .join(' · ');
  const blank = (x) => (x.placements ? pct(x.zero / x.placements) : '—');
  const unread = (x) => (x.rows && x.placements ? pct(x.unread / (x.rows * x.placements)) : '—');
  const head = `<div class="row"><h2>Where the assay can read</h2>${legend}</div>
    <p class="dim intro">A target inside a footprint does not guarantee that a protein can be identified. ${r.source === 'predicted' ? 'Original and alternative columns use model draws. Experimental counts are labeled separately.' : 'These counts use the supplied measured rows.'}</p>
    <div class="explain">${note}</div>
    ${placementPanel(r)}<h3 class="panel">Possible footprint placements</h3>`;
  const rows = a.map((v, j) => [
    v.width + ' bp',
    fmt(v.placements),
    blank(v),
    blank(b[j]),
    unread(v),
    unread(b[j]),
    ...(observed ? [unread(observed.coverage[j])] : []),
  ]);
  let html =
    head +
    table(
      [
        'Width',
        'Placements',
        'No target · orig.',
        'No target · alt.',
        'No call · orig.',
        'No call · alt.',
        ...(observed ? ['No call · measured original'] : []),
      ],
      rows,
    ) +
    `<p class="fine">No target means the span contains no eligible position. No call includes those placements and those with only missing calls, counting each placement on each row. The percentages measure coverage. Empty readings leave an interval unresolved.</p>`;
  if (r.targets.length)
    html +=
      `<h3 class="panel">Your named intervals</h3>` +
      table(
        ['Label', 'Version', 'Span', 'Targets', 'No calls', 'One call', 'Two or more'],
        r.targets.map((t) => [
          esc(t.label),
          label(t.version),
          t.start + '–' + (t.stop - 1),
          t.targets,
          t.unread,
          t.single,
          t.several,
        ]),
      );
  function mark(a) {
    return !a ? 'No site' : !a[1] ? 'Unknown' : a[0] + '/' + a[1] + ' · ' + pct(ratio(a));
  }
  html += `<h3 class="panel">All ${r.sites.length} positions in the union</h3>
  <p class="dim">Protected / called. A site can be measurable but excluded from a comparison. The pair filter uses this edit. The group filter uses every edit in the window.</p>`;
  if (r.border.length)
    html += `<div class="notice">Unknown sequence context at output boundaries ${r.border.join(', ')}. These positions are excluded.</div>`;
  const check = (x) =>
    ({
      included: 'Yes',
      version_specific: 'One version only',
      grid_changed: 'Grid changed',
      edit_guard: 'Edit buffer',
      edge_context: 'Unknown edge',
      other_version: 'Other edit',
    })[x] || '—';
  return (
    html +
    table(
      [
        'Position',
        'Region',
        'Original',
        'Alternative',
        ...(observed ? ['Measured original'] : []),
        'Pair grid',
        'Group grid',
      ],
      r.sites.map((s) => [
        s.position,
        s.zone,
        mark(s.wt),
        mark(s.alt),
        ...(observed ? [mark(orig.get(s.position))] : []),
        check(s.pair_reason),
        check(s.group_reason),
      ]),
    )
  );
}

function breakdown(h) {
  const b = h.breakdown;
  if (!b) return '';
  return `<details><summary>Where does the overall change come from?</summary>
 <p class="dim intro">Across outside sites, mean protection changed by <b>${points(b.total)}</b>.
 The two versions share <b>${pct(b.shared)}</b> of their group proportions with at least five molecules on each side.
 Comparing that share within its groups contributes <b>${points(b.within)}</b>. The remaining proportions contribute <b>${points(b.remainder)}</b>.</p>
 <p class="fine">This adds up before rounding. Sparse groups enter the remainder. The calculation compares fractions of a sample. Individual molecules are never tracked between versions.</p></details>`;
}
function settingsTable(r) {
  if (!r.sensitivity.length) return '';
  const rows = r.sensitivity.map((x) => [
    x.varied === 'default' ? 'As run' : x.varied,
    x.guard < 0 ? 'Off' : x.guard + ' bp',
    x.radius + ' bp',
    x.threshold + '%',
    x.largest ? states[x.largest] : shield(x.status),
    x.low != null ? diff(x.low, x.high) : '—',
  ]);
  return `<details><summary>How much do the labels depend on the settings?</summary>
 <p class="dim intro">Each row varies one setting. The last columns show the largest group shift with a known sign. Equal magnitudes use the first group in the map. Blank changes can reflect sparse data or unchanged shares.</p>
 ${table(['Varied', 'Buffer', 'Flank', 'High', 'Group or status', 'Share shift'], rows)}
 <p class="fine">Grouping changes which molecules qualify. The pilot ranking stays fixed.</p></details>`;
}
function localContext(r) {
  if (!r.context.length) return '';
  const p = r.context[0].focus;
  const rows = r.context.map((z) => [
    z.distance === 'site' ? 'Position ' + p : z.distance + ' bp',
    z.sites,
    fmt(z.wt_known) + ' / ' + fmt(z.wt_total),
    fmt(z.alt_known) + ' / ' + fmt(z.alt_total),
    z.low == null ? '—' : diff(z.low, z.high),
  ]);
  return `<section class="panel"><h2>Does the change extend to nearby sites?</h2>
 <p class="dim intro">The first 64 predictions per version put the largest absolute change at position ${p}.
 These counts use ${r.source === 'predicted' ? 'the next 128 predictions per version' : 'the supplied measurements'}. Each band excludes the selected position.</p>
 ${table(['Distance', 'Sites', 'Calls · orig.', 'Calls · alt.', 'Protection shift'], rows)}
 <p class="fine">Called / possible readings on the comparison grid. Ranges allow every missing call to vary. A dash means no eligible site in this band.</p></section>`;
}
function confirmation(r) {
  const result = r.confirmation;
  if (!result) return '';
  const messages = {
    grid_changed: 'The sequence changed the measurement positions.',
    missing_version: 'One DNA version has no measured rows.',
    identical_versions: 'The two measured matrices are identical.',
    matches_predictions: 'A measured matrix matches a block of predictions.',
    incomplete_pilot: 'The pilot is incomplete or has too few positions.',
    no_pilot_direction: 'No pilot direction',
    no_joint_readings: 'No joint calls',
    fixed_margins: 'Fixed counts',
  };
  const start = '<section class="panel"><h2>Pilot choices checked on measured rows</h2>';
  if (!result.tests.length)
    return (
      start +
      `<div class="notice">${messages[result.status] || 'No comparisons available.'} No tests run.</div></section>`
    );
  const names = { site: 'Protection', agreement: 'Agreement', association: 'Association' };
  return (
    start +
    `<p class="dim intro">Positions and direction came from model draws. The tests below use measurements only, assuming independent, exchangeable molecules within each version.</p>` +
    table(
      ['Question', 'Position', 'Original / alt. rows', 'Adjusted p', 'Result'],
      result.tests.map((t) => [
        names[t.question],
        t.left + (t.right == null ? '' : ' / ' + t.right),
        [t.wt, t.alt].map((v) => v.reduce((a, b) => a + b, 0)).join(' / '),
        t.adjusted == null ? '—' : t.adjusted.toPrecision(3),
        messages[t.status] ||
          (t.passes ? 'Passed' : t.attainable ? 'Inconclusive' : 'Threshold unreachable'),
      ]),
    ) +
    `<p class="fine">Corrected over ${result.tests[0].family} planned checks. Association tests whether the odds ratio changes with DNA version, allowing individual site frequencies to differ. These comparisons cannot identify a causal mechanism.</p></section>`
  );
}
function windowView(r) {
  const siblings = records.filter((x) => x.source === r.source && x.window === r.window);
  const labels = ['LL', 'LH', 'HL', 'HH'];
  const rows = siblings.map((x) => {
    const change = (g) =>
      g
        ? diff(
            g.alt.definite / g.alt.n - g.wt.possible / g.wt.n,
            g.alt.possible / g.alt.n - g.wt.definite / g.wt.n,
          )
        : '—';
    return [
      `<button data-edit="${esc(x.edit)}" aria-current="${x === r}">${esc(x.version)}</button>`,
      plans.get(x.edit)?.rank ?? '—',
      ...labels.map((name, i) => change(x.map.groups[i])),
      x.pairs.large == null ? '—' : x.pairs.large,
      shield(x.map.status),
    ];
  });
  return `<section id="editsHere"><h2>${data.portable ? 'Included changes' : 'All changes'} in ${esc(r.window)}</h2>
 <p class="dim intro">Select a version to open its map. The four columns compare each group's share to the original DNA in percentage points. H and L refer to high and low protection on the left and right flanks.</p>
 ${table(['Version', 'Rank', ...labels, 'Large pairs', 'Group status'], rows)}
 <p class="fine">The shared group definition is centered at ${r.map.center}. Each edit has its own pair filter. Dashes indicate unavailable results. Rankings use all eligible comparisons in the pilot.</p></section>`;
}
function placementPanel(r) {
  const widths = r.coverage.filter((x) => x.version === 'wt' && x.placements);
  if (!widths.length)
    return '<p class="notice">Window shorter than 15 bases. Use named intervals for short spans.</p>';
  return `<section class="panel"><div class="row"><h3>Move a footprint along the sequence</h3>
    <select aria-label="Footprint size" id="footWidth">${widths.map((x) => `<option value="${x.width}">${x.width} bases</option>`).join('')}</select></div>
    <p class="dim intro">Each point is a possible starting position. The color counts eligible sites inside the span, before any analysis filter.</p>
    <div class="coverkey fine"><span><i style="background:#b2bfc5"></i>No target</span><span><i style="background:#d18d3b"></i>One target</span><span><i style="background:#08776c"></i>Two or more</span></div>
    <div class="trackWrap">
    <div class="laneLabels fine"><strong>Original</strong><strong>Alternative</strong></div>
    <div><svg viewBox="0 0 1000 74" preserveAspectRatio="none" id="footTrack" aria-hidden="true"></svg>
    <input id="footSlider" aria-label="Footprint start" type="range" step="1"></div>
    </div>
    <div class="row"><label class="fine">Start <input type="number" id="footStart" step="1"></label><b id="spanName"></b></div>
    <div id="placement" aria-live="polite"></div><p class="fine">Counts of molecules with zero, one or several readings. Eligibility and the number of actual calls can differ.</p>
 </section>`;
}
function wireCoverage(r) {
  const width = $('footWidth'),
    start = $('footStart'),
    slider = $('footSlider'),
    chart = $('footTrack');
  let active, entries, length, max;
  function drawTrack() {
    active = Number(width.value);
    entries = r.coverage.filter((x) => x.width === active);
    max = r.stop - active;
    length = max - r.start + 1;
    const marks = [];
    entries.forEach((track, k) => {
      const offset = k * 32 + 6;
      // Number of targets changes only where a site enters or exits the span.
      const steps = new Map([
        [r.start, 0],
        [max + 1, 0],
      ]);
      const add = (p, n) => steps.set(p, (steps.get(p) || 0) + n);
      for (const s of r.sites)
        if (s[track.version]) {
          add(Math.max(r.start, s.position - active + 1), 1);
          add(Math.min(max + 1, s.position + 1), -1);
        }
      let count = 0,
        prev = r.start;
      for (const point of [...steps.keys()].sort((a, b) => a - b)) {
        if (point > prev)
          marks.push(
            `<rect x="${((prev - r.start) * 1000) / length}" width="${((point - prev) * 1000) / length + 0.15}" y="${offset}" height="26" fill="${count === 0 ? '#b2bfc5' : count === 1 ? '#d18d3b' : '#08776c'}"/>`,
          );
        count += steps.get(point);
        prev = point;
      }
    });
    chart.innerHTML =
      marks.join('') +
      '<path id="focusLine" stroke="#132e44" stroke-width="2.4" vector-effect="non-scaling-stroke"/>';
    for (const t of [start, slider]) {
      t.min = r.start;
      t.max = max;
    }
    locate(start.value !== '' ? Number(start.value) : r.changes[0] - Math.floor(active / 2));
  }
  function locate(where) {
    const at = Math.min(Math.max(Math.round(where), r.start), max);
    start.value = slider.value = at;
    const cursor = ((at - r.start + 0.5) * 1000) / length;
    $('focusLine').setAttribute('d', `M${cursor} 1V70`);
    $('spanName').textContent = at + '–' + (at + active - 1) + ' bp';
    const rows = entries.map((t) => {
      const found = t.runs.find((a) => a[0] <= at && at < a[1]);
      const n = r.sites.filter(
        (s) => s[t.version] && s.position >= at && s.position < at + active,
      ).length;
      const zero = found ? found[3] : n === 0 ? t.rows : 0,
        one = found ? found[4] : n === 1 ? t.rows : 0;
      return [label(t.version), n, ...(t.rows ? [zero, one, t.rows - zero - one] : ['—', '—', '—'])];
    });
    const actual = originalFor(r)?.coverage.find((t) => t.width === active);
    if (actual) {
      const hit = actual.runs.find((t) => t[0] <= at && at < t[1]);
      const k = rows[0][1],
        zero = hit ? hit[3] : k === 0 ? actual.rows : 0,
        one = hit ? hit[4] : k === 1 ? actual.rows : 0;
      rows.push(['Measured original', k, zero, one, actual.rows - zero - one]);
    }
    $('placement').innerHTML = table(['Version', 'Targets', 'No calls', 'One', 'Several'], rows);
  }
  width.onchange = drawTrack;
  start.onchange = () => locate(Number(start.value));
  slider.oninput = () => locate(Number(slider.value));
  chart.onclick = (e) => {
    const box = chart.getBoundingClientRect();
    locate(r.start + Math.floor(((e.clientX - box.left) * length) / box.width));
  };
  drawTrack();
}
init();
