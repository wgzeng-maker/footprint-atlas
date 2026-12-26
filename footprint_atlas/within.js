'use strict';
// Every label, including a window supplied by the user, is plain text.
const doc = JSON.parse(document.getElementById('payload').textContent);
const $ = id => document.getElementById(id);
const put = (id, t) => { $(id).textContent = t; };
const make = (tag, text = '', className = '') => {
  const node = document.createElement(tag);
  node.textContent = text;
  node.className = className;
  return node;
};
const call = b => b ? 'protected' : 'accessible';
const pct = x => x == null ? 'unknown' : (100 * x).toFixed(1) + '%';
const pp = x => x == null ? 'unknown' : (x > 0 ? '+' : '') + (100 * x).toFixed(2);
const num = n => n.toLocaleString('en-US');
const prob = x => x == null ? 'unknown' : Number(x.toPrecision(3)).toString();
const color = x => x > 0 ? 'up' : x < 0 ? 'down' : '';
const windows = new Map(doc.windows.map(w => [w.window, w]));
const dummy = doc.source === 'demo';
let row;
function measure(id, x) {
  put(id, pp(x));
  $(id).className = color(x);
}

function bar(box, label, pos, n, kind) {
  const value = make('div', '', 'value');
  const rate = n ? pos / n : null;
  value.append(make('span', label), make('strong', pct(rate)));
  const track = make('div', '', 'track ' + kind);
  const fill = make('i');
  fill.style.width = (rate ?? 0) * 100 + '%';
  track.append(fill);
  box.append(value, track);
}

// Rearrange the two edited columns while preserving each one-site frequency.
function reassign(z) {
  const r = row;
  const y = r.t01 + r.t11;
  const hypothetical = z !== r.t11;
  $('slider').value = z;
  $('reset').disabled = !hypothetical;
  $('few').disabled = z === Number($('slider').min);
  $('many').disabled = z === Number($('slider').max);
  put('joint', num(z));
  $('branches').replaceChildren();
  const feedback = [];
  for (const g of r.groups) {
    const branch = make('div', '', 'branch');
    const group = make('div', '', 'group');
    const state = call(g.group ? r.x_event : !r.x_event);
    const k = g.group ? z : y - z;
    const rate = g.edit_n ? k / g.edit_n : null;
    const delta = g.orig == null || rate == null ? null : rate - g.orig;
    group.append(make('h3', `${r.x} ${state}`),
      make('p', `Share of draws   ${pct(g.original_fraction)} → ${pct(g.edited_fraction)}`));
    const detail = make('div', '', 'detail' + (hypothetical ? ' hypothetical' : ''));
    detail.append(make('h3', `${r.y} ${call(r.y_event)} in this group`));
    bar(detail, 'Original', g.orig_pos, g.orig_n, '');
    bar(detail, hypothetical ? 'Hypothetical' : 'Edited', k, g.edit_n, hypothetical ? 'hyp' : 'new');
    detail.append(make('div', delta == null ? 'Change unresolved' : pp(delta) + ' points', 'delta ' + color(delta)));
    if (g.direction !== 'unresolved') {
      const direction = {
        'must increase':'force a rise', 'must decrease':'force a drop', 'same only':'fix the same rate',
        'no increase':'rule out a rise', 'no decrease':'rule out a drop', 'either direction':'allow a rise or a drop',
      }[g.direction];
      detail.append(make('p', `Given the original pairs, the edited totals ${direction} at these counts (${pct(g.low)} to ${pct(g.high)}).`, 'fine'));
    }
    if (g.odds != null) detail.append(make('p', `Keeping the original odds ratio gives ${pct(g.odds)}.`, 'fine'));
    branch.append(group, make('div', '', 'join'), detail);
    $('branches').append(branch);
    feedback.push(`${pct(rate)} when ${r.x} is ${state}`);
  }
  $('alternative').className = hypothetical ? 'hyp' : '';
  put('alternative', (hypothetical ? 'Hypothetical pairing. ' : 'Predicted pairing. ') +
    `Site ${r.y} is ${call(r.y_event)} on ${feedback.join(' and ')}.`);
  put('guide', hypothetical ?
    'Gold bars show a rearrangement of the edited calls. The group sizes and both site averages are fixed. The counts and tests below still describe the predictions.' :
    'Arrows compare separate sets of predictions. Nothing here tracks a molecule over time.');
}

function explain(r) {
  const x = r.t10 + r.t11, y = r.t01 + r.t11;
  const lo = Math.max(0, x + y - r.n), hi = Math.min(x, y);
  put('question', `How often is site ${r.y} ${call(r.y_event)}?`);
  put('subtitle', `Group predictions by the call at site ${r.x}. Compare original and edited DNA over ${num(r.n)} draws each. All changes are in percentage points.`);
  measure('composition', r.composition);
  measure('inside', r.within);
  measure('net', r.dy);
  const intro = r.composition == null ? 'One original group is empty. Its response is unknown.' :
    r.composition * r.dy < 0 ? 'Changing group sizes alone predicts the opposite direction.' :
    'The first number uses the original rates inside both groups at the edited group sizes.';
  put('explain', intro + ' ' + (r.feasible ?
    'If you kept only site averages, the counts would also fit unchanged rates inside both groups.' :
    'The two site averages alone rule out unchanged group rates at these sample counts.'));
  put('constraint', `Of ${num(r.n)} edited draws, ${num(x)} have ${r.x} ${call(r.x_event)} and ${num(y)} have ${r.y} ${call(r.y_event)}. How many could have both?`);
  $('slider').min = lo;
  $('slider').max = hi;
  $('slider').disabled = lo === hi;
  put('few', 'Fewest · ' + num(lo));
  put('many', 'Most · ' + num(hi));
  put('actual', 'Predicted · ' + num(r.t11));
  put('fixed', r.within == null ? 'The overall change stays fixed.' :
    'The total change and both contributions stay fixed. Only the split of the response between groups can change.');
  reassign(r.t11);
}

function evidence(r) {
  const wt = r.original;
  const seen = wt.measured > 0;
  put('coverage', seen ? `In the original experiment, ${num(wt.complete)} of ${num(wt.measured)} molecules had readings at both positions. The edit effect is predicted.` :
    'No measurements for the original DNA were supplied here. All results above come from predictions.');
  $('measured').replaceChildren();
  if (seen) {
    const table = make('table');
    const header = make('tr');
    for (const label of [`${r.x} call`, 'Complete', 'Allow missing calls']) header.append(make('th',label));
    table.append(header);
    for (const g of r.groups) {
      const tr = make('tr');
      const possible = g.measured_min_n === 0 ? ' if present' : '';
      const span = g.measured_max_n ? `${pct(g.measured_low)} to ${pct(g.measured_high)}${possible}` : 'unavailable';
      tr.append(make('th',call(g.group ? r.x_event : !r.x_event)),
        make('td',`${g.measured_pos} / ${g.measured_n}`),make('td',span));
      table.append(tr);
    }
    $('measured').append(make('p',`Measured share with ${r.y} ${call(r.y_event)} in each group. Ranges allow any value for each missing call.`,'fine'),table);
  }
  const sign = !wt.guaranteed || wt.low == null || wt.high == null ? 'unresolved' :
    wt.low > 0.5 ? 'positive' : wt.high < 0.5 ? 'negative' : 'unresolved';
  put('support', seen ? `Allowing all completions of missing calls leaves the sign of association ${sign}. The smallest gap between original measured and predicted frequencies is ${pct(wt.gap)} in total variation. This is a sample comparison with sampling noise.` : '');
  const table = make('table');
  const head = make('tr');
  for (const t of ['Original or edit', 'Neither', 'Y only', 'X only', 'Both']) head.append(make('th', t));
  table.append(head);
  for (const [prefix, tag] of [['w','Original'],['t','Edited']]) {
    const tr = make('tr');
    tr.append(make('th', tag));
    for (const k of ['00','01','10','11']) tr.append(make('td', num(r[prefix+k])));
    table.append(tr);
  }
  $('counts').replaceChildren(make('p', `X means ${r.x} ${call(r.x_event)}. Y means ${r.y} ${call(r.y_event)}. This table always shows the supplied prediction counts.`), table);
  const q = $('quality');
  q.replaceChildren();
  const line = text => q.append(make('p',text));
  line(`The first 64 draws gave ${num(r.qualified)} qualifying pairs out of ${num(r.ordered)} ordered pairs. Each original and edited group needed at least ${doc.minimum} pilot draws. The later check uses one pair chosen in that pilot.`);
  if (dummy) {
    line('This demonstration repeats constructed counts. It has no statistical evidence.');
    return;
  }
  line(`The test asks whether X increased, Y decreased and the two events were positively associated on original DNA. Adjusted p using independent paired draws is ${prob(r.adjusted)}. Using independent blocks of 16 gives ${prob(r.block_adjusted)}. The threshold is 0.05.`);
  if (r.status === 'row candidate' && !r.stable) {
    line('Sampling uncertainty leaves open whether the underlying averages really allow unchanged group rates.');
  }
  if (doc.source === 'archive') {
    line('Earlier follow-up favored selected edits. The correction covers five possible depths and the full single-edit panel. The analysis is retrospective. No mutation was tested experimentally here.');
  }
  for (const g of r.groups) {
    const group = call(g.group ? r.x_event : !r.x_event);
    const bounds = b => b ? (100*b).toFixed(2) + ' points' : 'unresolved';
    line(`With ${r.x} ${group}, the lower bound on a drop in Y is ${bounds(g.row_bound)} under independent rows and ${bounds(g.block_bound)} under blocks. ` +
      (g.odds == null ? '' : `Keeping the original odds ratio and using the edited averages gives ${pct(g.odds)} for Y, compared with ${pct(g.changed)} predicted.`));
  }
  line('Changing a conditional frequency alone does not establish a molecular interaction. The tests quantify simulation noise. They do not cover model error or earlier exploration.');
}

function select(r, scroll = false) {
  row = r;
  $('empty').hidden = !!r;
  $('case').hidden = !r;
  if (!r) return;
  for (const b of $('list').children) {
    const current = b.dataset.key === r.edit;
    if (current) b.setAttribute('aria-current', 'true');
    else b.removeAttribute('aria-current');
    if (current && scroll) $('list').scrollTop = b.offsetTop - $('list').firstChild.offsetTop;
  }
  const w = windows.get(r.window);
  put('edit', r.edit);
  put('badge', r.status + (r.status === 'row candidate' && r.block_adjusted > 0.05 ? ' · block test unresolved' : ''));
  $('badge').className = r.status === 'row candidate' ? 'positive' : '';
  put('scope', `${r.sites} sites retained  ·  ${w.removed} outside the shared grid  ·  ${w.unverified} unverified  ·  ${w.guarded} within ${doc.guard} bases of edits`);
  $('absent').hidden = !!r.qualified;
  $('analysis').hidden = !r.qualified;
  if (!r.qualified) return;
  explain(r);
  evidence(r);
}

function refresh(initial = false) {
  const filter = $('filter').value;
  const query = $('search').value.trim().toLowerCase();
  const entries = doc.edits.filter(r => (filter === 'any' || r.status === filter ||
    (filter === 'conditional' && r.groups?.some(g => g.row_bound)) ||
    (filter === 'informative' && r.groups?.some(g => g.row_bound && g.direction === 'either direction'))) &&
    r.edit.toLowerCase().includes(query));
  const buttons = entries.map(r => {
    const b = make('button', r.edit);
    b.append(make('small', r.status + (r.qualified ? ` · ${r.x} / ${r.y}` : '')));
    if (r.groups?.some(g => g.row_bound)) b.append(make('small', 'Group drop · row test', 'flag'));
    b.dataset.key = r.edit;
    b.onclick = () => select(r);
    return b;
  });
  $('list').replaceChildren(...buttons);
  put('total', `${num(entries.length)} of ${num(doc.edits.length)} shown` +
    (doc.sample ? ` · ${num(doc.panel)} screened` : ''));
  const preferred = initial ? doc.focus : row?.edit;
  select(entries.find(r => r.edit === preferred) || entries.find(r => r.status === 'row candidate') || entries[0], true);
}
$('slider').oninput = e => reassign(Number(e.target.value));
$('few').onclick = () => reassign(Number($('slider').min));
$('many').onclick = () => reassign(Number($('slider').max));
$('reset').onclick = () => reassign(row.t11);
$('search').oninput = () => refresh();
$('filter').onchange = () => refresh();
$('search').value = doc.region ? doc.region + '-' : '';
if (dummy) $('filter').parentElement.hidden = true;
const nav = $('list');
new ResizeObserver(() => {
  const active = nav.querySelector('[aria-current=true]');
  if (active) nav.scrollTop = active.offsetTop - nav.firstChild.offsetTop;
}).observe(nav);
put('source', doc.sample ? 'Selected examples · saved SMFNet predictions' :
  ({archive:'Saved mouse SMFNet predictions',input:'Supplied predictions',demo:'Constructed example'})[doc.source]);
refresh(true);
