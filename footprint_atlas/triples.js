'use strict';
const $ = id => document.getElementById(id);
const doc = JSON.parse($('payload').textContent);
const demo = doc.source === 'demo';
const win = new Map(doc.windows.map(w => [w.window, w]));
// The downloaded gallery stores only counts and scores. Expand its table
// into the same fields used by the full, per-user reports.
if(doc.gallery){
  doc.panels=doc.panels.map(row=>{
    const [window,edit,base,band,triples,tied,sites,rank,direction,repeat,minimum,
      support,tails,original,edited,table,complete]=row;
    const observed={table,complete,n:win.get(window).recorded};
    const example={sites,rank,direction,repeat,minimum,support,tails,original,edited,
      observed,bound:Math.max(...tails)};
    return {window,edit,base,band,triples,tied,example};
  });
}
let selected, current, target=1;
function orient(row) {
  if(!row)return null;
  const roles=['Left','Middle','Right'];
  for (let i=0;i<3;i++) $('response').options[i].textContent=roles[i]+' · '+row.sites[i];
  const other=[0,1,2].filter(i=>i!==target);
  const indices=[other[0],target,other[1]];
  const sites=indices.map(i=>row.sites[i]);
  const bins=Array.from({length:4},()=>({n:0,marked:0}));
  function digit(x,i,radix){return Math.floor(x/(radix**(2-i)))%radix;}
  function read(values){
    const r=bins.map(()=>({n:0,marked:0}));
    values.forEach((n,x)=>{
      const [a,y,b]=indices.map(i=>digit(x,i,2));
      r[a*2+b].n+=n;
      r[a*2+b].marked+=n*y;
    });
    return r;
  }
  const groups_before=read(sum(row.original)), groups_after=read(sum(row.edited));
  const counts=sum(row.edited);
  groups_after[3].low=counts[7]-Math.min(...[1,2,4,7].map(i=>counts[i]));
  groups_after[3].high=counts[7]+Math.min(...[0,3,5,6].map(i=>counts[i]));
  let observed=row.observed;
  if(observed){
    const groups=bins.map((g,id)=>{
      const fixed=[0,0,0],optional=[0,0,0];
      observed.table.forEach((n,x)=>{
        const [a,y,b]=indices.map(i=>digit(x,i,3));
        if ((a===2||a===(id>>1)) && (b===2||b===(id%2))){
          (a===2||b===2?optional:fixed)[y]+=n;
        }
      });
      const n=fixed[0]+fixed[1], k=n+fixed[2];
      const lo=k+optional[0]+optional[2], hi=k+optional[1]+optional[2];
      const possible=lo+optional[1];
      return {n,marked:fixed[1],low:lo?fixed[1]/lo:possible?1:null,high:hi?1-fixed[0]/hi:possible?0:null};
    });
    observed={...observed,groups};
  }
  return {...row,sites,groups_before,groups_after,observed};
}
const percent = (n,d) => d ? (100*n/d).toFixed(1)+'%' : 'unknown';
const count = (n,d) => d ? n+'/'+d+' ('+percent(n,d)+')' : 'unknown';
const size = n => n.toLocaleString('en-US');
const prob = n => n === null ? 'undefined' : Number(n.toPrecision(3)).toString();
const sign = n => (n > 0 ? '+' : n < 0 ? '−' : '') + Math.abs(n).toFixed(2);
const code = (i,len=2) => i.toString(2).padStart(len,'0');
const sum = a => a[1].map((n,i) => n+a[2][i]);
function put(el,tag,value,cls='') {
  const e = document.createElement(tag);
  if (cls) e.className = cls;
  if (value !== null) e.textContent = value;
  el.append(e);
  return e;
}
function gridRow(parent,items) {
  const tr = put(parent,'tr',null);
  for (const value of items) put(tr,'td',value);
  return tr;
}
function status(r) {
  const e = r.example;
  if (!e) return 'No selection';
  if (r.band === 'manual') return 'Manually chosen sites';
  if (!e.direction) return 'Tied pilot estimates';
  if (r.band === 'spaced' && e.bound <= 0.05/doc.tests) return 'Row test passed';
  return e.repeat ? 'Direction repeated' : 'Direction did not repeat';
}
function selectRow(r) {
  selected = r;
  current = orient(r.example);
  for (const el of $('list').children) {
    el.setAttribute('aria-current',String(el.dataset.edit === r.edit));
  }
  $('edit').textContent = r.edit;
  $('outcome').textContent = status(r);
  $('selection').textContent = doc.manual ? 'These coordinates were supplied manually. No screening test applies.'
    : size(r.triples)+' triples checked in this spacing group. '+size(r.tied)+' with a tied early score.';
  if (!current) $('selection').textContent += r.triples ? ' No nonzero score was available.' : ' No sites met this spacing rule.';
  for (const id of ['checking','examples','measured']) $(id).hidden = !current;
  if (current) {
    stages();
    groups();
    original();
  }
  sites(r);
}
function stages() {
  const root = $('stages');
  root.replaceChildren();
  const scores = current.rank;
  const names = ['First 64','Next 64','Last 64'];
  const cap = Math.max(0.1,...scores.map(Math.abs));
  scores.forEach((v,i) => {
    const el = put(root,'div',null,'stage');
    put(el,'span', names[i]);
    put(el,'b',sign(v));
    const axis = put(el,'div',null,'track');
    axis.setAttribute('aria-hidden','true');
    const bar = put(axis,'i',null,v<0 ? 'negative' : '');
    const length = 50*Math.abs(v)/cap;
    bar.style.left = (v<0?50-length:50)+'%';
    bar.style.width = length+'%';
    const text = i===0 ? (doc.manual?'Reference':'Selection') :
      !v || !scores[0] ? 'Tied' : v*scores[0]>0 ? 'Same sign' : 'Reversed';
    put(el,'span',text,'minor');
  });
  const e = current;
  const cutoff = .05/doc.tests;
  const primary = selected.band==='spaced';
  $('decision').textContent = demo ? 'This artificial example changes the three-site pattern while every pair stays fixed.'
    : !primary ? 'These sites have descriptive scores only.'
    : !e.direction ? 'The pilot did not specify a direction.'
    : e.bound <= cutoff ? 'The link passed under the independent-draw assumption. It still needs biological testing.'
    : Math.min(...e.support)===1 ? 'At least one check has only one possible answer once the pairs and combined total are fixed. It cannot test this difference.'
    : e.minimum > cutoff ? 'Even the best possible counts with these pair tables and combined total could not pass both tests.'
    : 'The link did not pass both tests. Repeating a sign alone gives little evidence.';
  $('tails').textContent = e.direction ?
    'Compare edited and original draws from opposite later batches. The one-sided p values are '+prob(e.tails[0])+' and '+prob(e.tails[1])+'. '+
    'At fixed pairs and pooled total, the checks allow '+e.support[0]+' and '+e.support[1]+' possible counts. '+
    (primary ? 'Each must reach '+prob(cutoff)+' or lower across '+size(doc.tests)+' eligible edits. ' : '')+
    'These checks reuse batches and assume independent individual draws within each sample.' :
    'There was no pilot direction to test.';
}
function original() {
  const obs = current.observed;
  const root = $('observed');
  root.replaceChildren();
  $('limits').textContent = '';
  if (!obs) {
    $('coverage').textContent = 'No measurements for the original DNA were supplied. All coverage estimates are unresolved.';
    return;
  }
  $('coverage').textContent = count(obs.complete,obs.n)+' of the '+(demo?'artificial':'original')+' molecules have readings at all three sites.'+
    (obs.complete<20 ? ' Very few complete readings are available.' : '');
  const table = put(root,'table',null);
  const head = put(put(table,'thead',null),'tr',null);
  for (const col of ['Group','Protected at '+current.sites[1],'Allowing gaps']) put(head,'th',col);
  const body = put(table,'tbody',null);
  obs.groups.forEach((g,i) => {
    const range = g.low === null ? 'unresolved' : percent(g.low,1)+' – '+percent(g.high,1);
    gridRow(body,[code(i),count(g.marked,g.n),range]);
  });
  $('limits').textContent = '1 means protected and 0 means accessible. Each range lets missing calls take either value. These are separate limits on the original sample. The edited calls remain predictions.';
}
function molecule(node,i) {
  const diagram = put(node,'div',null,'helix');
  const dot = b => put(diagram,'i',null,b?'mark filled':'mark');
  let n=0;
  for(let h=0;h<3;h++) {
    if(h===target)put(diagram,'b','?');
    else dot(n++===0?i>=2:i%2);
  }
  diagram.setAttribute('aria-label','Site '+current.sites[0]+' '+(i>=2?'protected':'accessible')+', site '+current.sites[2]+' '+(i%2?'protected':'accessible'));
}
function groups() {
  const [a,b,c] = current.sites;
  $('question').textContent = 'How often is site '+b+' protected?';
  $('labels').textContent = 'Group molecules by the calls at '+a+' and '+c+'. Compare the 128 later draws for each sequence.';
  $('root').textContent = 'Original → edited DNA';
  const hub = $('groups');
  hub.replaceChildren();
  current.groups_before.forEach((g,i) => {
    const h = current.groups_after[i];
    const node = put(hub,'div',null,'branch');
    molecule(node,i);
    put(node,'div','Group '+code(i)+' · group size','minor');
    put(node,'strong',g.n+' → '+h.n);
    put(node,'div','Site '+b+' protected','minor');
    put(node,'strong',percent(g.marked,g.n)+' → '+percent(h.marked,h.n));
    put(node,'div',g.marked+'/'+g.n+' → '+h.marked+'/'+h.n,'minor');
    put(node,'div',null,'trial').id = 'trial'+i;
  });
  const last = current.groups_after[3];
  const slider = $('joint');
  slider.min = last.low;
  slider.max = last.high;
  slider.disabled = last.high===last.low;
  $('low').textContent='Min '+last.low;
  $('high').textContent='Max '+last.high;
  $('actual').textContent='Saved '+last.marked;
  for (const id of ['low','high','reset']) $(id).disabled = slider.disabled;
  move(last.marked);
}
function move(n) {
  const slider=$('joint');
  slider.value=n;
  n=Number(slider.value);
  const before=sum(current.original);
  const after=sum(current.edited);
  const change=n-after[7];
  const trial=after.map((v,i)=>v+([1,2,4,7].includes(i)?change:-change));
  $('value').textContent=n+' / 128';
  let flips=0;
  [1,-1,-1,1].forEach((direction,i) => {
    const x=current.groups_before[i], y=current.groups_after[i];
    const el=$('trial'+i);
    el.textContent=(change?'Trial ':'Saved ')+percent((y.marked+direction*change),y.n);
    el.classList.toggle('changed',Boolean(change));
    const old=y.marked*x.n-x.marked*y.n;
    const alt=(y.marked+direction*change)*x.n-x.marked*y.n;
    if (x.n && y.n && old*alt<0) flips++;
  });
  $('reason').textContent=slider.disabled ? 'These three local pair counts force a unique table.' :
    change ? flips ? flips+' of 4 groups reverse direction relative to the original prediction.' :
    'The counts changed. No group crossed its original rate.' :
    'The four groups show the saved prediction. Move the slider to explore compatible tables.';
  $('cells').replaceChildren();
  for(let i=0;i<8;i++) {
    const row=gridRow($('cells'),[code(i,3),before[i],after[i],trial[i]]);
    if(change) row.lastChild.classList.add('changed');
  }
}
function sites(r) {
  const w=win.get(r.window);
  const list=w.positions;
  const coords=current ? current.sites : [];
  $('grid').textContent=w.retained+' of '+list.length+' candidate positions retained. The guard excludes sites up to '+doc.guard+' bases from any single edit in the window.';
  const svg=$('strip');
  svg.replaceChildren();
  const lo=Math.min(r.base,list[0]?.site??r.base),hi=Math.max(r.base,list.at(-1)?.site??r.base);
  const px=t=>28+(t-lo)/Math.max(1,hi-lo)*844;
  function add(kind,values,text) {
    const x=document.createElementNS('http://www.w3.org/2000/svg',kind);
    for(const [k,v] of Object.entries(values)) x.setAttribute(k,v);
    if(text!==undefined)x.textContent=text;
    svg.append(x);
    return x;
  }
  add('line',{x1:28,x2:872,y1:46,y2:46,stroke:'#7d929f','stroke-width':2});
  $('inventory').replaceChildren();
  for(const p of list) {
    const keep=coords.includes(p.site);
    const color=keep?'#315c86':p.why==='retained'?'#00806d':'#9eabb4';
    add('line',{x1:px(p.site),x2:px(p.site),y1:keep?7:26,y2:keep?61:48,stroke:color,'stroke-width':keep?6:3});
    const row=gridRow($('inventory'),[p.site,keep?'Shown here':p.why,p.calls===null?'unknown':p.calls+' / '+w.recorded]);
    if(keep)row.firstChild.classList.add('changed');
  }
  const x=px(r.base);
  add('path',{d:'M'+(x-9)+' 4h18l-9 14z',fill:'#ad5321'});
  const endLabels=lo===hi?[[lo,'start']]:[[lo,'start'],[hi,'end']];
  for(const [v,anchor] of endLabels)add('text',{x:px(v),y:84,'text-anchor':anchor,fill:'#526875','font-size':21},v);
}
function update() {
  const term=$('find').value.trim().toLowerCase();
  const primary=$('band').value==='spaced';
  for(const name of ['limited','room','both']){
    $('filter').querySelector('option[value="'+name+'"]').disabled=!primary;
  }
  if($('filter').selectedOptions[0].disabled)$('filter').value='all';
  const filter=$('filter').value;
  const list=doc.panels.filter(r=>{
    if(r.band!==$('band').value||!r.edit.toLowerCase().includes(term))return false;
    const e=r.example;
    if(filter==='yes')return e?.repeat;
    if(filter==='no')return e && !e.repeat;
    if(filter==='blank')return !e;
    if(filter==='weak')return e && (!e.observed||e.observed.complete<20);
    if(filter==='fixed')return e?.support.includes(1);
    if(filter==='limited')return e?.minimum>.05/doc.tests && !e.support.includes(1);
    if(filter==='room')return e?.direction && e.minimum<=.05/doc.tests;
    if(filter==='both')return e?.repeat && e.minimum<=.05/doc.tests;
    return true;
  });
  $('n').textContent=list.length+(list.length===1?' edit':' edits');
  $('list').replaceChildren();
  $('empty').hidden=Boolean(list.length);
  $('result').hidden=!list.length;
  if(!list.length)return;
  for(const r of list){
    const b=put($('list'),'button',r.edit);
    b.type='button';b.dataset.edit=r.edit;
    put(b,'span',status(r));
    b.addEventListener('click',()=>selectRow(r));
  }
  const keep=list.find(r=>r.edit===selected?.edit);
  selectRow(keep||list[0]);
  if(!keep)$('list').scrollTop=0;
}
$('source').textContent=demo?'Constructed example':doc.gallery?'Mouse · '+doc.tests+' simulated edits':doc.source==='archive'?'Mouse · SMFNet predictions':'Supplied predictions';
$('listnote').textContent=doc.manual?'Manual choice. No automated ranking.':'First 64 draws select one triple per edit and spacing group. The next two batches check that choice.';
$('caution').textContent=demo?'Artificial counts test the viewer. They provide no experimental evidence.':
  'Protection is an assay-style call. It cannot identify a protein. This comparison uses different draws and gives no binding order or elapsed time.';
for(const group of [...new Set(doc.panels.map(r=>r.band))]){
  const label=group==='manual'?'Chosen sites':group==='nearby'?'One gap below '+doc.separation:'Gaps of '+doc.separation+'+ bases';
  put($('band'),'option',label).value=group;
}
target=Math.max(0,['left','middle','right'].indexOf(doc.response||'middle'));
$('response').value=target;
$('response').addEventListener('change',()=>{
  target=Number($('response').value);
  const trial=$('joint').value;
  current=orient(selected.example);
  groups();original();move(trial);
});
$('band').disabled=doc.manual;
$('band').addEventListener('change',update);
$('filter').addEventListener('change',update);
$('find').addEventListener('input',update);
$('joint').addEventListener('input',event=>move(event.target.value));
$('low').addEventListener('click',()=>move($('joint').min));
$('high').addEventListener('click',()=>move($('joint').max));
$('reset').addEventListener('click',()=>move(current.groups_after[3].marked));
update();
