'use strict';
const el = id => document.getElementById(id);
const doc = JSON.parse(el('data').textContent);
const { rows, labels } = doc;
const safe = value => String(value).replace(/[&<>"']/g, c =>
  ({'&':'&amp;', '<':'&lt;', '>':'&gt;', '"':'&quot;', "'":'&#39;'}[c]));
const fmt = v => Number(v).toLocaleString('en-US');
const rate = v => {
  const [a,b=1] = v.split('/').map(Number);
  return (100*a/b).toFixed(3) + '%';
};
const prob = p => {
  if (p == null) return '—';
  return Number(p) < 1e-4 ? p.replace(/^(.*?)(e.*)$/,(_,a,b)=>Number(a).toFixed(3)+b) : String(Number(p).toPrecision(4));
};
const type = r => r.sign===1 ? 'inc' : r.sign===-1 ? 'dec' : r.sign===0 ? 'none' : 'blank';
const status = r => ({inc:'Odds ratio rose', dec:'Odds ratio fell', none:'Inconclusive', blank:'Unresolved'})[type(r)];
const color = r => ({inc:'#006b61',dec:'#aa4626',none:'#94a8b1',blank:'#7d8995'})[type(r)];
const change = (v,mul=100,places=1) => v==null?'—':(v>0?'+':'')+(mul*v).toFixed(places);
const shift = (v,mul=100,places=1) =>
  `<td class="${v==null||v===0?'':v<0?'minus':'plus'}">${change(v,mul,places)}</td>`;
const table = (head,lines) => `<table><thead><tr>${head.map(q=>`<th scope="col">${q}</th>`).join('')}</tr></thead>
  <tbody>${lines.map(line=>`<tr>${line}</tr>`).join('')}</tbody></table>`;
const passes = [], byEdit = new Map();
rows.forEach((r,j)=>{
  if (!byEdit.has(r.edit)) byEdit.set(r.edit,[]);
  byEdit.get(r.edit).push(j);
  if (r.status==='passed') passes.push(j);
});
let selected = passes[0] ?? 0, page = 0;
const rowSize=12;
const summary = rows.filter(r=>r.status==='unresolved').length;

function overview(){
  el('context').textContent = doc.context || 'Each sample compares two DNA versions. A 1 is the event being counted, such as protection. A missing call stays unknown.';
  el('totals').innerHTML = `<b>${fmt(passes.length)} of ${fmt(rows.length)} pairs</b> passed across all ${labels.length} sample${labels.length!==1?'s':''}. ${fmt(summary)} unresolved. Allowance for incorrect records per version &nbsp; ${rate(doc.rate)}.`;
  el('model').textContent = doc.assumption + ' The correction covers '+fmt(doc.family)+' comparisons.';
  if (doc.omitted.length)
    el('excluded').innerHTML = `<details><summary>${doc.omitted.length} comparisons without a pair ledger</summary>${doc.omitted.map(z=>`<div>${safe(z.edit)} · ${safe(z.sample)} · ${safe(z.reason)}</div>`).join('')}</details>`;
  if(!rows.length){
    for (const k of ['explore','results','readout']) el(k).hidden=true;
    el('noPairs').hidden=false;
    return;
  }
  for(const k of byEdit.keys()) el('edit').add(new Option(k,k));
  for(const id of labels) el('sample').add(new Option(id,id));
  el('first').disabled=!passes.length;
  el('first').hidden=!passes.length;
  el('first').textContent=passes.length===1?'Show passing pair':'Next passing pair';
  el('edit').onchange=()=>{
    const menu=byEdit.get(el('edit').value);
    choose(menu.find(i=>rows[i].status==='passed')??menu[0]);
  };
  el('pair').onchange=()=>choose(+el('pair').value);
  el('sample').onchange=counts;
  el('first').onclick=()=>choose(passes.find(j=>j>selected)??passes[0]);
  el('prev').onclick=()=>{page--;matrix();};
  el('next').onclick=()=>{page++;matrix();};
  choose(selected);
}

function choose(i){
  selected=i;
  const r=rows[i];
  el('edit').value=r.edit;
  const select=el('pair');
  const choices=byEdit.get(r.edit);
  select.replaceChildren();
  for (const j of choices){
    const a=rows[j];
    select.add(new Option(`${a.left} / ${a.right} · ${status(a)}`,String(j)));
  }
  select.value=String(i);
  page=Math.floor(i/rowSize);
  network();matrix();result();counts();
}

function network(){
  const r=rows[selected];
  const choices=byEdit.get(r.edit);
  const limit=el('map').clientWidth<490?6:14;
  const start=Math.min(Math.max(0,choices.length-limit),Math.max(0,choices.indexOf(selected)-Math.floor(limit/2)));
  const group=choices.slice(start,start+limit);
  const positions=[...new Set(group.flatMap(i=>[rows[i].left,rows[i].right]))].sort((a,b)=>a-b);
  const width=Math.max(275,el('map').clientWidth);
  const margin=Math.max(28, 6 + String(positions.at(-1)).length*5);
  const center=p=>margin+(width-2*margin)*positions.indexOf(p)/(positions.length-1);
  const crowded=(width-2*margin)/(positions.length-1)<2*margin;
  const base=93;
  const tags=[];
  let svg=`<svg role="group" aria-label="Tested links for ${safe(r.edit)}" viewBox="0 0 ${width} ${crowded?150:140}">
    <path d="M10 ${base}H${width-10}" stroke="#aebec3" stroke-width="2" fill="none"/>`;
  const order=group.filter(i=>i!==selected).concat(selected);
  for (const i of order){
    const p=rows[i],a=center(p.left),b=center(p.right),active=i===selected;
    const t=base-50-82*(b-a)/width;
    const path=`M${a},${base} Q${(a+b)/2},${t} ${b},${base}`;
    const title=`${p.left} and ${p.right}. ${status(p)}`;
    if (active) svg+=`<path d="${path}" stroke="#d4ebe6" stroke-width="11" fill="none"/>`;
    svg+=`<g role="button" tabindex="0" aria-label="${title}" aria-pressed="${active}" class="hit" data-key="${i}">
      <title>${title}</title><path d="${path}" fill="none" stroke="${color(p)}" stroke-width="${active?4:2.6}" ${type(p)==='blank'?'stroke-dasharray="4 3"':''}/>
      <path d="${path}" stroke="transparent" fill="none" stroke-width="14"/></g>`;
  }
  for (const p of positions) {
    const active=p===r.left||p===r.right;
    svg+=`<circle cx="${center(p)}" cy="${base}" r="${active?5.5:3.5}" fill="${active?'#153347':'#81959e'}" pointer-events="none"/>`;
    if(active || !crowded) {
      const y=crowded?(p===r.left?115:138):(active?126:113);
      tags.push(`<text text-anchor="middle" x="${center(p)}" y="${y}" fill="${active?'#153347':'#50656f'}" font-weight="${active?700:450}" font-size="${active?14:12}">${p}</text>`);
    }
  }
  el('map').innerHTML=svg+tags.join('')+'</svg>';
  el('map').querySelectorAll('.hit').forEach(item=>{
    const id=Number(item.dataset.key);
    item.onclick=()=>choose(id);
    item.onkeydown=ev=>{
      if (ev.key===' '||ev.key==='Enter'){
        ev.preventDefault();
        choose(id);
        el('map').querySelector(`[data-key="${id}"]`).focus();
      }
    };
  });
  el('window').textContent=`Links ${start+1}–${start+group.length} of ${choices.length} for this comparison. Positions are evenly spaced for legibility. An arc connects two measurements on the same molecule. Select any arc or use the positions menu.`;
}

function matrix(){
  const slice=rows.slice(page*rowSize,page*rowSize+rowSize);
  const lines=slice.map((r,k)=>{
    const id=page*rowSize+k;
    return `<td><button type="button" data-key="${id}" ${id===selected?'aria-current="true"':''}>${safe(r.edit)} · ${r.left} / ${r.right}</button></td>
    <td>${status(r)}</td><td>${prob(r.p_adjusted)}</td><td>${r.break_rate?rate(r.break_rate):'—'}</td>`;
  });
  el('matrixBody').innerHTML=table(['Comparison and positions','Result','Adjusted p','First failing allowance'],lines);
  el('matrixBody').querySelectorAll('button').forEach(btn=>btn.onclick=()=>{
    choose(+btn.dataset.key);
    el('results').focus();
  });
  el('page').textContent=`${page+1} / ${Math.ceil(rows.length/rowSize)}`;
  el('prev').disabled=!page;
  el('next').disabled=page+1>=Math.ceil(rows.length/rowSize);
}
function result(){
  const r=rows[selected],samples=r.samples,valid=samples.filter(z=>z.status==='recorded');
  let description='Different samples can give different answers. Check the changes below.';
  if (r.sign===null) description='A sample lacks the pair or has no joint reading. This comparison cannot resolve a common change.';
  else if (valid.length) {
    const more=valid.filter(z=>z.joint>1e-12).length, less=valid.filter(z=>z.joint< -1e-12).length;
    if(more===valid.length||less===valid.length)
      description=`The fraction with two 1s ${more?'increased':'decreased'} in ${valid.length===1?'this sample':'all '+valid.length+' samples'}.`;
    else description=`The fraction with two 1s increased in ${more} and decreased in ${less} of ${valid.length} samples.`;
    if (r.sign===0) description+=' The data do not establish a consistent change in the odds ratio under this rule.';
    else description+=` After accounting for both site totals, the odds ratio ${r.sign===1?'rose':'fell'} across samples.`;
  }
  const body=samples.map(z=>{
    let name=`<th scope="row">${safe(z.sample)}</th>`;
    if (z.status!=='recorded') return name+`<td colspan="6">${z.status==='absent'?'Pair absent':'No joint reading'}</td>`;
    return name+shift(z.left_shift)+shift(z.right_shift)+shift(z.joint)+shift(z.within)+shift(z.reverse)+shift(z.log_odds,1,2);
  });
  el('results').innerHTML=`<div class="row"><h2>${safe(r.edit)} · ${r.left} / ${r.right}</h2>
    <span class="tag ${type(r)}">${status(r)}</span></div><p>${description}</p>
    <div class="scroll">${table(['Sample','Left','Right','Both','Right given left','Left given right','Log odds ratio'],body)}</div>
    <p class="fine">Changes from original to alternative among records read at both positions. The first five columns of numbers are percentage points. “Right given left” restricts the group to rows with a 1 on the left. The final column shows the change in log odds ratio.</p>
    ${r.sign===null?'':`<div class="box">Adjusted p &nbsp; <strong>${prob(r.p_adjusted)}</strong>
    ${r.break_rate?` &nbsp; · &nbsp; First failing allowance &nbsp; <strong>${rate(r.break_rate)}</strong> in ${safe(r.weakest)}. This is a worst case. The true assay error rate is unknown.`:''}</div>`}`;
}
function grid(label,v) {
  const indices=[[0,1,4],[2,3,5],[6,7,8]];
  const a=indices.map((line,y)=>`<th scope="row">${['0','1','?'][y]}</th>`+line.map((j,x)=>
    `<td class="${j===3?'strong':x===2||y===2?'gap':''}">${fmt(v[j] ?? 0)}</td>`).join(''));
  const n=v.slice(0,4).reduce((t,z)=>t+z,0),total=v.reduce((t,z)=>t+z,0);
  const mean=n?(100*v[3]/n).toFixed(1)+'% with two 1s':'No joint readings';
  return `<div><h3>${label}</h3><div class="scroll">${table(['L / R','0','1','?'],a)}</div><p class="fine">${fmt(n)} of ${fmt(total)} read at both sites · ${mean}</p></div>`;
}
function counts(){
  const r=rows[selected],z=r.samples.find(q=>q.sample===el('sample').value);
  el('audit').hidden=z.status!=='recorded';
  el('numbers').innerHTML=z.wt?`<div class="duo">${grid('Original',z.wt)}${grid('Alternative',z.alt)}</div>`:'<p>No counts available in this sample.</p>';
  if(el('audit').hidden)return;
  el('limits').innerHTML=`<p>At the chosen allowance up to ${fmt(z.wt_budget)} original and ${fmt(z.alt_budget)} alternative rows can have incorrect calls. All missing calls are already allowed.</p>
    <p>Largest one-sided p for a fall &nbsp; ${prob(z.lower_p)}. For a rise &nbsp; ${prob(z.upper_p)}. The panel takes the largest p across samples in each direction and adjusts for both directions and all comparisons.</p>
    ${z.break_rate?`<p>In this sample the first potentially failing allowance is ${rate(z.break_rate)}. Up to ${z.wt_errors} and ${z.alt_errors} wrong records in the two versions could suffice. One possible filled and altered table in the order 00, 01, 10, 11 is shown below.</p>
      <div class="duo">${grid('Original example',z.wt_witness)}${grid('Alternative example',z.alt_witness)}</div>`:''}`;
}
overview();
if(rows.length) window.addEventListener('resize',network);
