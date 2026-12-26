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
const status = r => ({inc:doc.baseline?'Larger DNA contrast':'Odds ratio rose', dec:doc.baseline?'Smaller DNA contrast':'Odds ratio fell', none:'Inconclusive', blank:'Unresolved'})[type(r)];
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
  if(doc.baseline){
    document.title='Measured pairs with baseline · Footprint Atlas';
    el('title').textContent='Did the DNA contrast change from baseline?';
    el('baseline').hidden=false;
    el('upKey').textContent='Larger contrast';
    el('downKey').textContent='Smaller contrast';
  }
  el('context').textContent = doc.context || 'Each sample compares two DNA versions. A 1 is the event being counted, such as protection. A missing call stays unknown.';
  el('totals').innerHTML = `<b>${fmt(passes.length)} of ${fmt(rows.length)} pairs</b> passed across all ${labels.length} sample${labels.length!==1?'s':''}. ${fmt(summary)} unresolved. Allowance for incorrect records per version &nbsp; ${rate(doc.rate)}.`;
  el('model').textContent = doc.assumption + ' The correction covers '+fmt(doc.family)+' comparisons.';
  if (doc.omitted.length)
    el('excluded').innerHTML = `<details><summary>${doc.omitted.length} comparisons without a pair ledger</summary>${doc.omitted.map(z=>`<div>${safe(z.edit)} · ${safe(z.sample)} · ${z.condition?safe(z.condition)+' · ':''}${safe(z.reason)}</div>`).join('')}</details>`;
  if(!rows.length){
    for (const k of ['explore','results','readout']) el(k).hidden=true;
    el('noPairs').hidden=false;
    return;
  }
  for(const k of byEdit.keys()) el('edit').add(new Option(k,k));
  for(const id of labels) el('sample').add(new Option(id,id));
  overviewGrid();
  el('first').disabled=!passes.length;
  el('first').hidden=!passes.length;
  el('first').textContent=passes.length===1?'Show passing pair':'Next passing pair';
  el('edit').onchange=()=>{
    const menu=byEdit.get(el('edit').value);
    choose(menu.find(i=>rows[i].status==='passed')??menu[0]);
  };
  el('pair').onchange=()=>choose(+el('pair').value);
  el('sample').onchange=counts;
  el('outcome').onchange=counts;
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
  el('overviewGrid').querySelector('[aria-current]')?.removeAttribute('aria-current');
  el('overviewGrid').querySelector(`[data-key="${i}"]`)?.setAttribute('aria-current','true');
  network();matrix();result();counts();
}

function overviewGrid(){
  if(byEdit.size<2||byEdit.size>36||rows.length>500)return;
  const groups=[...new Map(rows.map(r=>[r.left+'-'+r.right,r])).values()].sort((a,b)=>a.left-b.left||a.right-b.right);
  if(groups.length>20||groups.length*byEdit.size>500)return;
  const blocks=rows.every(r=>r.block);
  const labels=groups.map(r=>blocks?'Block '+r.target:r.left+' / '+r.right);
  const lines=[];
  for(const [edit,items] of byEdit){
    const byPair=new Map(items.map(i=>[rows[i].left+'-'+rows[i].right,i]));
    const cells=groups.map(t=>{
      const i=byPair.get(t.left+'-'+t.right);
      if(i===undefined)return '<td aria-label="Pair absent">–</td>';
      const z=rows[i],flag=['−','·','+'][z.sign===null?-1:z.sign+1]||'?';
      const label=`${safe(edit)} · ${t.left} / ${t.right} · ${status(z)}`;
      return `<td><button class="${type(z)}" data-key="${i}" aria-label="${label}" title="${label}">${flag}</button></td>`;
    });
    lines.push(`<th scope="row">${safe(edit)}</th>`+cells.join(''));
  }
  const div=el('overviewGrid');
  div.hidden=false;
  div.innerHTML=`<p class="fine">Rows are DNA comparisons. Columns identify ${blocks?'the block containing the two probes':'position pairs'}. Select a cell to see its counts. Plus and minus indicate the direction of a passing contrast. A dot is inconclusive and a question mark is unresolved.</p>
    <div class="scroll">${table(['DNA',...labels],lines)}</div>`;
  div.querySelectorAll('button').forEach(btn=>btn.onclick=()=>{choose(+btn.dataset.key);el('results').focus();});
}

function network(){
  const r=rows[selected];
  const choices=byEdit.get(r.edit);
  const limit=r.block?9:el('map').clientWidth<490?6:14;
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
  const marker=el('location');
  marker.hidden=r.changed_first==null;
  if(!marker.hidden){
    const info=r.block?`<strong>Block ${r.block} changed.</strong> ${r.target===r.block?'Both probes flank the replacement.':`Both probes are in unchanged block ${r.target}, ${r.distance} bases away from block ${r.block} (center to center).`} `:'';
    marker.innerHTML=info+`${fmt(r.changed_bases)} changed ${r.changed_bases===1?'base at '+fmt(r.changed_first):'bases between '+fmt(r.changed_first)+' and '+fmt(r.changed_last)+' inclusive'}.`;
    const mid=(r.changed_first+r.changed_last)/2;
    const hi=positions.findIndex(p=>p>=mid);
    const x=hi===-1?width-9:hi===0?mid<positions[0]?9:center(mid):
      center(positions[hi-1])+(mid-positions[hi-1])/(positions[hi]-positions[hi-1])*(center(positions[hi])-center(positions[hi-1]));
    const labelX=Math.max(47,Math.min(width-47,x));
    svg+=`<path fill="none" stroke="#945900" stroke-width="2" d="M${labelX} 26L${x} 40V52"/>
      <path d="M${x-5} 49h10l-5 9z" fill="#945900"/><text x="${labelX}" y="21" text-anchor="middle" font-size="13" font-weight="700" fill="#844500">Edit${r.block?' · '+r.block:''}</text>`;
  }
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
    if(doc.baseline){
      description=`For the fraction with two 1s, the DNA contrast was higher than at baseline in ${more} and lower in ${less} of ${valid.length} samples.`;
    }else if(more===valid.length||less===valid.length)
      description=`The fraction with two 1s ${more?'increased':'decreased'} in ${valid.length===1?'this sample':'all '+valid.length+' samples'}.`;
    else description=`The fraction with two 1s increased in ${more} and decreased in ${less} of ${valid.length} samples.`;
    if(doc.baseline)
      description+=r.sign===0?' There is insufficient evidence of a consistent change in the log odds contrast.':
        ` The log odds contrast was ${r.sign===1?'larger':'smaller'} across samples.`;
    else if (r.sign===0) description+=' The data do not establish a consistent change in the odds ratio under this rule.';
    else description+=` After accounting for both site totals, the odds ratio ${r.sign===1?'rose':'fell'} across samples.`;
  }
  const body=samples.map(z=>{
    let name=`<th scope="row">${safe(z.sample)}</th>`;
    if (z.status!=='recorded') return name+`<td colspan="6">${z.status==='absent'?'Pair absent':'No joint reading'}</td>`;
    return name+shift(z.left_shift)+shift(z.right_shift)+shift(z.joint)+shift(z.within)+shift(z.reverse)+shift(z.log_odds,1,2);
  });
  let baseline='';
  if(doc.baseline){
    const lines=samples.map(z=>`<th scope="row">${safe(z.sample)}</th>`+
      ['base_joint','later_joint','joint','base_log_odds','later_log_odds','log_odds']
      .map((key,i)=>shift(z[key],i<3?100:1,i<3?1:2)).join(''));
    baseline=`<div class="scroll">${table(['Sample','Both · base','Both · later','Net points','Log · base','Log · later','Net log'],lines)}</div>
    <p class="fine">Each entry compares alternative with original DNA. Net subtracts the baseline change from the later one. The first three columns of numbers show both 1s in percentage points. The last three show the log odds contrast.</p>
    <h3>Net changes at each position and inside groups</h3>`;
  }
  const noBound=!r.exclude_high&&!r.exclude_low;
  const limits=`<p class="fine">Under the read model, we tested factors of 2, 4 and 8 in each direction, with simultaneous limits across all ${fmt(doc.family)} comparisons and ${labels.length} samples.
    ${noBound?'None could be excluded in every sample.':`In every sample, the data exclude ${[r.exclude_high?'an increase by a factor of '+r.exclude_high+' or more':'',r.exclude_low?'a decrease by a factor of '+r.exclude_low+' or more':''].filter(Boolean).join(' and ')}.`}
    These factors apply to the ${doc.baseline?'ratio of DNA odds contrasts between conditions':'ratio of odds ratios between DNA versions'}.</p>`;
  el('results').innerHTML=`<div class="row"><h2>${safe(r.edit)} · ${r.left} / ${r.right}</h2>
    <span class="tag ${type(r)}">${status(r)}</span></div><p>${description}</p>${baseline}
    <div class="scroll">${table(['Sample','Left','Right','Both','Right given left','Left given right','Log odds ratio'],body)}</div>
    <p class="fine">${doc.baseline?'Changes relative to baseline':'Changes from original to alternative'} among records read at both positions. The first five columns of numbers are percentage points. “Right given left” restricts the group to rows with a 1 on the left. The final column shows the change in log odds ratio.</p>
    ${r.sign===null?'':`<div class="box">Adjusted p &nbsp; <strong>${prob(r.p_adjusted)}</strong>
    ${r.break_rate?` &nbsp; · &nbsp; First failing allowance &nbsp; <strong>${rate(r.break_rate)}</strong> in ${safe(r.weakest)}. This is a worst case. The true assay error rate is unknown.`:''}</div>${limits}`}`;
}
function grid(label,v) {
  const indices=[[0,1,4],[2,3,5],[6,7,8]];
  const a=indices.map((line,y)=>`<th scope="row">${['0','1','?'][y]}</th>`+line.map((j,x)=>
    `<td class="${j===3?'strong':x===2||y===2?'gap':''}">${fmt(v[j] ?? 0)}</td>`).join(''));
  const n=v.slice(0,4).reduce((t,z)=>t+z,0),total=v.reduce((t,z)=>t+z,0);
  const mean=n?(100*v[3]/n).toFixed(1)+'% with two 1s':'No joint readings';
  return `<div><h3>${label}</h3><div class="scroll">${table(['L / R','0','1','?'],a)}</div><p class="fine">${fmt(n)} of ${fmt(total)} read at both sites · ${mean}</p></div>`;
}
function tables(z,suffix=''){
  function line(prefix,label){
    const x=z[prefix+'wt'+suffix], y=z[prefix+'alt'+suffix];
    return (doc.baseline?`<h3>${label}</h3>`:'')+(x?
      `<div class="duo">${grid('Original',x)}${grid('Alternative',y)}</div>`:
      '<p>No counts available for this pair.</p>');
  }
  return (doc.baseline?line('base_','Baseline'):'')+line('','Comparison');
}
function ranges(z){
  const key=el('outcome').value;
  el('evidence').hidden=z.status!=='recorded'||!(key+'_sites' in z);
  if(el('evidence').hidden){el('ranges').textContent='';return;}
  const options=[['sites','Site totals only'],['original','With original pairs'],['alternative','With alternative pairs'],['both','With both sets of pairs'],['quota','Fixed totals*']];
  const values=options.map(([k])=>z[key+'_'+k]);
  const abs=Math.max(1,...values.filter(Boolean).flat().map(x=>Math.abs(100*x)));
  const cap=abs<=5?Math.ceil(abs):Math.ceil(abs/5)*5;
  const sign=v=>!v?null:v[0]>0?1:v[1]<0?-1:0;
  const [totals,orig,alt,both]=values.map(sign);
  let verdict='Even both pair tables leave the direction unresolved.';
  if(!values[3]) verdict='The group could be empty. Its frequency is unresolved.';
  else if(values[3].every(v=>v===0)) verdict='The paired data fix the change at zero.';
  else if(both){
    const direction=both>0?'increase':'decrease';
    const who=totals?'Site totals alone':orig&&alt?'The pairs from either version plus site totals':orig?'Original pairs plus site totals':alt?'Alternative pairs plus site totals':null;
    verdict=who?`${who} establish the ${direction}.`:`Both versions’ pair counts are needed here to establish the ${direction}.`;
  }
  function point(v){
    if(v==null)return 'unresolved';
    if(v!==0&&Math.abs(v)<.00005)return v<0?'between −0.005 and 0':'between 0 and +0.005';
    return change(v,100,2);
  }
  const lines=options.map(([k,label],i)=>{
    const v=values[i];
    if(!v)return `<div class="barrow ${k}"><span>${label}</span><span></span><b>Unresolved</b></div>`;
    const [a,b]=v, bound=x=>50+50*100*x/cap;
    const limits=a===b?point(a):change(a,100,2)+' to '+change(b,100,2);
    const shade=sign(v)===1?'plus':sign(v)===-1?'minus':'';
    return `<div class="barrow ${k}"><span>${label}</span><div class="scale" aria-hidden="true"><i style="left:${bound(a)}%;width:${bound(b)-bound(a)}%"></i></div><b class="${shade}">${limits}</b></div>`;
  }).join('');
  el('ranges').innerHTML=`<p class="note">${doc.baseline?'Net change relative to baseline':'Change between DNA versions'} in percentage points on jointly readable rows
    &nbsp; <strong>${point(z[key])}</strong> observed &nbsp; · &nbsp; <strong>${point(z[key+'_independent'])}</strong> if sites were independent.</p>
    <p class="conclusion">${verdict}</p>
    <p class="fine">Ranges for all retained records in this sample. The center marks zero. The scale runs from −${cap} to +${cap} points.</p>
    ${lines}
    <p class="fine">Each range starts with site totals. The middle rows restore pairs on one or both versions. Every filling of unknown calls is allowed.</p>
    <p class="fine">* A separate check keeps both pair tables and assigns each site’s observed percentage to its blanks, rounding to whole records. Only their allocation varies.</p>
    <p class="fine">All ranges take known calls as given. They exclude sampling error and miscalls. An association test asks a separate question.</p>`;
}
function counts(){
  const r=rows[selected],z=r.samples.find(q=>q.sample===el('sample').value);
  el('audit').hidden=z.status!=='recorded';
  ranges(z);
  el('numbers').innerHTML=tables(z);
  if(el('audit').hidden)return;
  const amounts=suffix=>(doc.baseline?['base_wt','base_alt','wt','alt']:['wt','alt']).map(k=>fmt(z[k+suffix])).join(' / ');
  const order=doc.baseline?'baseline original / baseline alternative / comparison original / comparison alternative':'original / alternative';
  el('limits').innerHTML=`<p>Allowed wrong records in table order (${order}) &nbsp; ${amounts('_budget')}. We already allow every assignment of missing calls.</p>
    <p>Largest one-sided p for a fall &nbsp; ${prob(z.lower_p)}. For a rise &nbsp; ${prob(z.upper_p)}. The panel takes the largest p across samples in each direction and adjusts for both directions and all comparisons.</p>
    ${z.break_rate?`<p>In this sample the first potentially failing allowance is ${rate(z.break_rate)}. Budgets of ${amounts('_errors')} records could suffice. Below is one possible completion and reassignment that breaks this sample's cutoff.</p>
      ${tables(z,'_witness')}`:''}`;
}
overview();
if(rows.length) window.addEventListener('resize',network);
