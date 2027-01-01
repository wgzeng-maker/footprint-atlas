// Complete paired tables determine the four match patterns exactly.
// This file is inlined by web.render and shares the compact count reader.
let trioTicket = 0;

function prepareTrio(r, open) {
  ++trioTicket;
  const item = r.sides,
    holder = $('side');
  $('trioSelect').replaceChildren();
  $('trioReport').hidden = true;
  holder.hidden = !item;
  holder.open = !!item && open;
  $('pairView').hidden = holder.open;
  if (!item) return;
  $('trioIntro').textContent =
    num(item.tested) +
    ' trios checked. ' +
    num(item.skipped) +
    ' unresolved. ' +
    num(item.pairs?.hits || 0) +
    ' qualifying trios from paired calls and ' +
    num(item.sites?.hits || 0) +
    ' under independence.';
  for (const [mode, label] of [
    ['pairs', 'Paired calls'],
    ['sites', 'Site percentages'],
  ]) {
    const found = item[mode];
    if (found) option($('trioSelect'), mode, label + ' · ' + found.sites.join(' / '));
  }
  $('sideChoice').hidden = !$('trioSelect').options.length;
  if (holder.open) showTrio(win, r);
}

function trioEstimate(tables) {
  const [lm, lr, mr] = tables,
    n = sum(lm);
  if (tables.some((h) => sum(h) !== n || sum(h.slice(4)) !== 0)) throw new Error('Incomplete trio');
  const [a, b, c] = tables.map((h) => h[0] + h[3]);
  const all = (a + b + c - n) / 2;
  const left = a - all,
    right = c - all;
  if (!Number.isInteger(all) || Math.min(all, left, right, b - all) < 0) throw new Error('Invalid trio');
  const x = (lm[2] + lm[3]) / n,
    m = (lm[1] + lm[3]) / n,
    y = (lr[1] + lr[3]) / n;
  const discord = (1 - x) * y + x * (1 - y);
  const product = discord ? ((1 - x) * (1 - m) * y + x * m * (1 - y)) / discord : null;
  return { n, left, right, product, score: left - right };
}

function trioCoverage(hist) {
  let left = 0,
    right = 0,
    canLeft = 0,
    canRight = 0,
    complete = 0,
    requires = 0;
  for (const [code, n] of hist.entries()) {
    const a = Math.floor(code / 9),
      b = Math.floor(code / 3) % 3,
      c = code % 3;
    if (a < 2 && c < 2 && a !== c) requires += n;
    if (a < 2 && b < 2 && c < 2) {
      complete += n;
      if (a !== c) {
        if (b === a) left += n;
        else right += n;
      }
    }
    // Each class has two possible orientations of accessible and protected.
    const ok = (x, y, z) => (a === 2 || a === x) && (b === 2 || b === y) && (c === 2 || c === z);
    if (ok(0, 0, 1) || ok(1, 1, 0)) canLeft += n;
    if (ok(0, 1, 1) || ok(1, 0, 0)) canRight += n;
  }
  const low = left + canRight ? left / (left + canRight) : 1;
  const high = canLeft + right ? canLeft / (canLeft + right) : 0;
  const range = canLeft + canRight ? pct(low) + ' to ' + pct(high) : 'no possible disagreement';
  return { left, right, complete, range, empty: !requires };
}

async function trioBatches(w, r, [i, j, k]) {
  const coords = [
    [i, j],
    [i, k],
    [j, k],
  ];
  async function collect(extra) {
    const frames = await Promise.all(coords.map((p) => tables(w, r, p, extra)));
    return [0, 1].map((a) => [0, 1].map((b) => frames.map((f) => f[a][b])));
  }
  const result = await collect(false);
  if (r.extra) {
    const other = await collect(true);
    result.push(
      ...other,
      other[0].map((seq, s) => seq.map((h, p) => h.map((v, g) => v + other[1][s][p][g]))),
    );
  }
  return result.map((a) => a.map(trioEstimate));
}

async function showTrio(w, r) {
  const ticket = ++trioTicket;
  $('pairView').hidden = $('side').open;
  $('trioReport').hidden = true;
  const mode = $('trioSelect').value;
  const nominee = r.sides?.[mode];
  if (!nominee || !$('side').open) return;
  const [i, j, k] = nominee.sites;
  const bins = await trioBatches(w, r, nominee.sites);
  if (ticket !== trioTicket || win !== w || edit !== r || !$('side').open) return;
  const atExtra = bins.length === 5;
  const selected = bins[bins.length - 1];
  const labels = ['Original', 'Edited'];
  $('trioTitle').textContent = 'Does ' + j + ' match ' + i + ' or ' + k + '?';
  $('trioCaption').textContent =
    'Keep molecules where the outer positions disagree. Bars show how often ' +
    j +
    ' matches the left (' +
    i +
    ') or right (' +
    k +
    '). Percentages give the left share in ' +
    (atExtra ? 'all extra predictions.' : 'the second check.');
  const bars = $('trioBars');
  bars.replaceChildren();
  const legend = el('small', null, bars);
  el('span', 'Left · ' + i, legend);
  el('span', 'Right · ' + k, legend);
  for (const [t, v] of selected.entries()) {
    const row = el('div', null, bars);
    row.className = 'bar';
    el('span', labels[t], row);
    const strip = el('div', null, row);
    strip.className = 'track';
    if (v.left + v.right) {
      const share = v.left / (v.left + v.right);
      for (const z of [share, 1 - share]) el('span', null, strip).style.width = pct(z);
      el('strong', pct(share), row);
    } else {
      el('span', 'Empty group', row);
    }
  }
  const scores = $('trioScores');
  scores.replaceChildren();
  const t = el('table', null, scores);
  const h = el('tr', null, t);
  for (const text of ['Prediction', ...labels]) el('th', text, h).scope = 'col';
  for (const [index, b] of bins.entries()) {
    const tr = el('tr', null, t);
    el('td', ['First', 'Second', 'Extra 1', 'Extra 2', 'Pooled extras'][index], tr);
    for (const v of b) {
      const td = el('td', v.left + v.right ? v.left + '/' + (v.left + v.right) : 'Empty', tr);
      el('span', point(v.score, v.n) + ' pts', td).className = 'muted';
    }
  }
  const rule =
    'The lead in points counts left-only minus right-only matches over all predictions. Negative favors the right. A reversal needs at least ' +
    doc.points +
    ' points on opposite sides in both checks.';
  const grade = ([a, b]) =>
    100 * -a.score * nominee.direction >= doc.points * a.n &&
    100 * b.score * nominee.direction >= doc.points * b.n;
  const passed = bins.slice(0, 2).every(grade);
  const again = atExtra && bins.slice(2, 4).every(grade);
  if ((mode === 'pairs' && !passed) || (atExtra && again !== nominee.repeat))
    throw new Error('Inconsistent trio grade');
  $('trioFlag').textContent =
    (passed ? 'Paired calls passed both initial checks. ' : 'Paired calls missed the initial cutoff. ') +
    (atExtra
      ? again
        ? 'Both extra halves passed.'
        : 'At least one extra half missed the cutoff.'
      : 'No extra check.');
  const obs = w.trios?.find((z) => z[0] === i && z[1] === j && z[2] === k);
  let sentence = 'No original measurements for this trio.';
  if (obs) {
    const v = trioCoverage(obs[3]);
    sentence =
      'Measured original DNA · ' +
      v.complete +
      ' of ' +
      sum(obs[3]) +
      ' molecules have all three calls. ' +
      (v.left + v.right
        ? v.left + ' of ' + (v.left + v.right) + ' disagreements match left. '
        : 'No complete disagreements. ') +
      'Allowing for missing calls gives ' +
      v.range +
      '.' +
      (v.empty ? ' The group could be empty.' : '');
  }
  $('trioOriginal').textContent = sentence;
  const approx = selected.map((v) => (v.product === null ? 'empty' : pct(v.product)));
  $('trioText').textContent =
    rule +
    ' Under independence, the estimated left shares for the two bars are ' +
    approx.join(' and ') +
    '. The edits are predictions. These patterns cannot track a molecule through time.';
  $('trioLinks').replaceChildren();
  for (const p of [
    [i, j],
    [j, k],
    [i, k],
  ])
    button(
      $('trioLinks'),
      name(p),
      () => {
        $('side').open = false;
        $('pairView').hidden = false;
        inspect(p);
        $('links').focus();
      },
      'Inspect pair ' + name(p),
    );
  $('trioReport').hidden = false;
  $('side').dataset.ready = ticket;
}
