"use strict";
const $ = id => document.getElementById(id);
const make = (tag, text, cls) => {
  const n = document.createElement(tag);
  if (text !== undefined) n.textContent = text;
  if (cls) n.className = cls;
  return n;
};
const set = (id, text) => { $(id).textContent = text; };
const sum = a => a.reduce((u,v)=>u+v,0);
const rate = (a,b) => b ? (100*a/b).toFixed(1)+'%' : 'unresolved';
const pp = v => (v>0?'+':'')+(100*v).toFixed(1);
const pValue = x => x===0 ? 'below numerical precision' : Number(x.toPrecision(3)).toString();
const amount = (r,s) => (r[s+'_alt']-r[s+'_ref'])/64;
const final = r => (amount(r,'first')+amount(r,'second'))/2;
const pooled = states => states.slice(-2).reduce((a,b)=>a.map((x,i)=>x+b[i]));
const names = {site:'One site',count:'Total count',pair:'Up to two sites',full:'Any increasing rule'};
const byFamily = Object.keys(names);
let doc, active, direction='more', family='pair';
const passing = e => e.rules.some(r=>r.passed);
const additional = e => e.rules.some(r=>r.pair?.reserve);
const opposing = e => byFamily.some(k=>e.rules.filter(r=>r.family===k && r.joint_ok).length===2);
const picked = (key) => active.rules.find(r=>r.direction===direction && r.family===key);

function table(id,head,data) {
  const grid=make("table");
  for (const [i,row] of [head,...data].entries()){
    const tr=make("tr");
    for (const val of row)tr.append(make(i===0?"th":"td",val));
    grid.append(tr);
  }
  $(id).append(grid);
}

function branch(parent,label,values){
  const box=make("div",undefined,"leaf");
  box.append(make("strong",label));
  for (const [a,b] of values) {
    const line=make("div",undefined,"metric");
    const bar=make("div",undefined,"track"), fill=make("div",undefined,"fill");
    fill.style.width=(b?100*a/b:0)+'%';
    bar.append(fill);
    const text=make("b");
    text.append(make("small",a+'/'+b+'  '),document.createTextNode(rate(a,b)));
    line.append(bar,text);
    box.append(line);
  }
  parent.append(box);
}

function drawPair(){
  const r=picked('pair'), pair=r.pair, ext=pair?.reserve;
  $('cohortBox').hidden=!ext;
  const extra=ext && $('cohort').value==='extra';
  $('tree').replaceChildren();
  $('counts').replaceChildren();
  $('evidence').replaceChildren();
  const root=make("div",undefined,"root"), leaves=make("div",undefined,"leaves");
  $('tree').append(root,leaves);
  if(!pair){
    set('question','How often did this rule hold?');
    set('lead',r.label==='never'?'No early improvement in this direction. The constant rule wins the tie.':'A single position was enough for the best rule using up to two sites.');
    root.textContent='Later predictions';
    branch(leaves,r.label,[[r.first_ref+r.second_ref,128],[r.first_alt+r.second_alt,128]]);
    set('evidence','No two-site rule was selected for this direction.');
    $('raw').hidden=true;
    return;
  }
  $('raw').hidden=false;
  const data=extra?ext:pair, [x,y]=pair.sites;
  const vals=[pooled(data.ref),pooled(data.alt)], size=sum(vals[0]);
  const prob=vals.map(([a,b,c,d])=>[b/(a+b),d/(c+d)]);
  const fractions=vals.map(t=>pair.kind==='and'?t[3]:size-t[0]);
  set("question",`How often is ${y} protected?`);
  const what=pair.kind==='or'?'At least one of the two sites was protected':'Both sites were protected';
  set('lead',`${what} in ${rate(fractions[0],size)} of original draws and ${rate(fractions[1],size)} of edited draws. Group those same draws by the call at ${x}.`);
  root.textContent=`${size} draws per version`;
  branch(leaves,`${x} open`,vals.map(t=>[t[1],t[0]+t[1]]));
  branch(leaves,`${x} protected`,vals.map(t=>[t[3],t[2]+t[3]]));
  const diff=prob.map(([p,q])=>q-p);
  const headline=diff.every(Number.isFinite)?
    `Gap between groups   ${pp(diff[0])} points on original DNA, ${pp(diff[1])} after the edit.`:
    'At least one group is empty. Its conditional percentage is unresolved.';
  $('evidence').append(make('strong',headline));
  const text=data.adjusted<=.05?'The change in association passed the selected-pair check.':'The change in association did not pass the selected-pair check.';
  const broad=extra?` Across ${ext.family.toLocaleString('en-US')} pairs in either direction, the adjusted p value was ${pValue(ext.all_pairs)}. This ${ext.all_pairs<=.05?'passed':'missed'} the 0.05 cutoff.`:'';
  $('evidence').append(make('p',text+broad));
  table('counts',['DNA','00','01','10','11'],vals.map((v,i)=>[i?'Edited':'Original',...v]));
  $('counts').append(make('p',`1 means protected. The first digit is ${x} and the second is ${y}. Each version has ${size} draws from ${extra?'an additional prediction batch':'the two checks after selection'}.`));
  $('counts').append(make('p',`The gap is the percentage protected at ${y} when ${x} is protected minus the percentage when it is open. The test asks whether the odds ratio changed after fixing both single-site rates. It uses two separate comparisons. Adjusted p = ${pValue(data.adjusted)} for the chosen direction across ${2*doc.tests} choices.`));
  if(extra)$('counts').append(make('p',`For either direction across ${ext.family.toLocaleString('en-US')} edit–pair combinations, adjusted p = ${pValue(ext.all_pairs)}. The same original draws can appear in several comparisons.`));
}

function ruler(label,a,b=null,marker=null){
  const line=make("div",undefined,"ruler"), scale=make('div',undefined,'scale');
  const end=b===null?0:b;
  const bar=make('div',undefined,'line');
  bar.style.left=(50+Math.min(a,end)*50)+'%';
  bar.style.width=(Math.abs(a-end)*50)+'%';
  scale.append(bar);
  if(marker!==null){
    const dot=make('em');
    dot.style.left=(50+marker*50)+'%';
    scale.append(dot);
  }
  line.append(make('span',label),scale,make('b',b===null?pp(a):pp(a)+' to '+pp(b)));
  $('chart').append(line);
}

// Place the opposing incomplete rows. The extremum at a fixed split of
// off-diagonal counts is attained at an endpoint of the diagonal split.
function adverse(table,k){
  let [a,b,u,c,d,v,e,f,w]=table, sign=1;
  if(a*d===b*c)return null;
  if(a*d<b*c){[a,b,c,d,e,f]=[b,a,d,c,f,e];sign=-1;}
  const m=u+v+e+f+w;
  let smallest=Infinity;
  for(let s=Math.max(0,k-v-e-w);s<=Math.min(k,u+f+w);s++){
    const t=k-s;
    if(Math.max(0,s-u-f)+Math.max(0,t-v-e)>w)continue;
    const lo=Math.max(0,u-s)+Math.max(0,e-t);
    const hi=m-k-Math.max(0,f-s)-Math.max(0,v-t);
    for(const h of [lo,hi]){
      const z=d+m-k-h;
      smallest=Math.min(smallest,z/(c+t+z)-(b+s)/(a+h+b+s));
    }
  }
  return sign*smallest;
}
function sensitivity(pair){
  const c=pair.coverage;
  if(!c?.sign || c.complete===c.total)return;
  const n=c.total-c.complete, cells=pair.recorded, type=c.sign>0?'opposite':'matching';
  const observed=c.sign>0?cells[1]+cells[3]:cells[0]+cells[4];
  const box=make('div',undefined,'budget');
  const label=make('label','How many incomplete molecules could have '+type+' calls?');
  label.htmlFor='limit';
  const input=make('input');
  input.type='range';input.id='limit';input.min=0;input.max=n;input.step=1;input.value=n;
  const output=make('output');output.id="answer";output.setAttribute('for','limit');
  const info=make('p',`Among complete molecules, ${observed} of ${c.complete} have ${type} calls. Move the limit to test an assumption about the others. The result uses the most adverse allowed filling.`);
  const controls=make('div',undefined,'row');
  function update(){
    const k=Number(input.value);
    const x=adverse(cells,k);
    output.textContent=`At most ${k} of ${n}    ·    ${c.sign>0?'Lowest':'Highest'} possible gap   ${pp(x)} points`;
    output.classList.toggle('warn',c.sign*x<=0);
  }
  const options=[['Half',Math.floor(n/2)],['All',n]];
  if(c.required!==null)options.splice(1,0,['First sign change',c.required]);
  for(const [name,val]of options){
    const b=make('button',name);
    b.onclick=()=>{input.value=val;update();};controls.append(b);
  }
  input.oninput=update;
  box.append(label,info,input,output,controls);
  $('coverage').append(box);
  update();
}

function coverage(r){
  const inv=doc.inventory.find(v=>v.window===active.window);
  const retained=inv.positions.filter(p=>p.why==='retained');
  const yes=r.original_yes, no=r.original_no, unknown=r.original_unknown, total=yes+no+unknown;
  $('coverage').replaceChildren();
  const c=r.pair?.coverage;
  if(total){
    set('group',`Measured original DNA only. Of ${total} molecules, ${unknown} have an unresolved answer under the selected rule.`);
    const stack=make('div',undefined,'stack');
    for(const count of [yes,no,unknown]){
      const segment=make('span');
      segment.style.width=100*count/total+'%';
      stack.append(segment);
    }
    $('coverage').append(stack,make('small',`${yes} yes   ·   ${no} no   ·   ${unknown} unresolved`));
    if(c){
      let text=`${c.complete} molecules have both calls.`;
      if(c.low!==null)text+=` Filling the gaps can give a conditional difference of ${pp(c.low)} to ${pp(c.high)} points.`;
      if(!c.guaranteed)text+=' One group can be empty.';
      if(c.required!==null)text+=` Erasing the observed sign requires ${c.sign===1?'opposite':'matching'} calls on at least ${c.required} of the ${c.total-c.complete} incomplete molecules.`;
      else if(c.sign)text+=' No filling erases the observed sign.';
      $('coverage').append(make('p',text));
      sensitivity(r.pair);
    }
  }else set('group','No measurements of original DNA were supplied for this region.');
  set('sites',`${retained.length} of ${inv.positions.length} listed positions retained. The comparison excludes uncertain sites, sites unique to one grid and positions within ${doc.guard} bases of any single edit in this window.`);
  $('positions').replaceChildren();
  table('positions',['Offset','Decision','Readings'],inv.positions.map(p=>[p.site,p.why,p.calls===null?'—':p.calls+'/'+inv.recorded]));
  $('exact').replaceChildren();
  if(r.family!=='full'||!r.masks.length)$('exact').append(make('p',r.label));
  else{
    $('exact').append(make('p','A molecule qualifies if every position in any one group is protected. Each line gives one group.'));
    for(const hex of r.masks){
      const mask=BigInt('0x'+hex);
      const list=retained.filter((p,k)=>(mask>>BigInt(retained.length-1-k))&1n);
      $('exact').append(make('p',list.map(p=>p.site).join(', ')||'Always'));
    }
  }
}

function ruleCard(){
  const r=picked(family);
  $('families').replaceChildren();
  for(const id of byFamily){
    const label=picked(id);
    const button=make('button');
    button.setAttribute('aria-pressed',id===family);
    button.append(make('span',names[id]),make('b',pp(final(label))),make('small',label.passed?'Passed':label.repeated?'Repeated only':'Exploratory'));
    button.onclick=()=>{family=id;ruleCard();$('families').children[byFamily.indexOf(id)].focus({preventScroll:true});};
    $('families').append(button);
  }
  set('rule',names[family]+'  ·  '+r.label);
  $('chart').replaceChildren();
  const sign=direction==='more'?1:-1;
  const ends=[sign*r.low,sign*r.high].sort((a,b)=>a-b);
  for(const [tag,name] of [['early','First 64'],['first','Check 1'],['second','Check 2']]) ruler(name,amount(r,tag));
  ruler('Tied rules',ends[0],ends[1],final(r));
  const z=Number(r.p);
  const cutoff=.05/(8*doc.tests);
  set('meaning',`All values are percentage points. The dot shows the selected rule on both later checks pooled. The gold range shows how other equally good early rules could have scored there. Passing requires at least five points in the chosen direction every time and both one-sided p values at or below ${pValue(cutoff)}. The larger p value is ${pValue(z)}.`);
  coverage(r);
}

function display(){
  if(!active)return;
  set('name',active.edit);
  for(const id of ['more','less'])$(id).setAttribute('aria-pressed',direction===id);
  const ok=active.rules.length>0;
  $('results').hidden=!ok;
  $('more').parentElement.hidden=!ok;
  set('intro', ok?`Edit at offset ${active.change}   ·   ${active.positions} eligible positions   ·   Protection can come from more than one type of protein.`:'No usable positions remain on the common measurement grid. This comparison is unresolved.');
  if(ok){drawPair();ruleCard();}
}

function select(e,reset=true){
  active=e;
  if(reset){
    family='pair';
    direction='more';
    $('cohort').value=picked('pair')?.pair?.reserve?'extra':'main';
    for(const id of ['raw','exact','positions'])$(id).closest('details').open=false;
  }
  const previous=$('list').querySelector('[aria-current="true"]');
  if(previous)previous.setAttribute('aria-current','false');
  const found=[...$('list').children].find(b=>b.dataset.edit===active.edit);
  if(found){
    found.setAttribute('aria-current','true');
    const container=$('list');
    const base=container.getBoundingClientRect(), b=found.getBoundingClientRect();
    if(b.bottom>base.bottom || b.top<base.top)container.scrollTop+=b.top-base.top;
    if(b.left<base.left || b.right>base.right)container.scrollLeft+=b.left-base.left;
  }
  display();
}

function listing(){
  const key=$('find').value.trim().toLowerCase();
  const filter={all:e=>true,yes:passing,both:opposing,weak:e=>e.rules.length&&!passing(e),extra:additional,empty:e=>!e.rules.length}[$('filter').value];
  const choices=doc.edits.filter(e=>filter(e)&&e.edit.toLowerCase().includes(key));
  set('count',choices.length+' of '+doc.edits.length+' shown');
  $('selection').hidden=!choices.length;
  $('nothing').hidden=!!choices.length;
  $('list').replaceChildren();
  for(const e of choices){
    const b=make('button',e.edit);
    b.dataset.edit=e.edit;
    if(passing(e))b.append(make('span','Pass','pass'));
    b.onclick=()=>select(e);
    $('list').append(b);
  }
  if(choices.length){
    if(choices.includes(active))select(active,false);
    else select(choices[0]);
  }
}

async function main(){
  const raw=atob($('payload').textContent);
  const bytes=Uint8Array.from(raw,s=>s.charCodeAt(0));
  const stream=new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'));
  doc=JSON.parse(await new Response(stream).text());
  if(doc.format!=='footprint-atlas/labels/1')throw Error("format");
  set('source',{archive:'Saved mouse predictions',input:'Supplied predictions',demo:'Constructed example'}[doc.source]);
  set('note',`${doc.edits.filter(passing).length} edits shown in this report passed with at least one definition. Checks use the original family of ${doc.tests} single edits.`);
  set('foot','Each early label used the first 64 draws. The two later checks use opposite batches of 64 for each version to avoid reusing a seed inside a comparison. The checks can depend on each other. All predicted changes concern the model. This report cannot confirm an effect in cells or identify a protein.');
  for(const key of ['more','less']) $(key).onclick=()=>{direction=key;display();};
  $('find').oninput=listing;
  $('filter').onchange=listing;
  $('cohort').onchange=drawPair;
  $('reset').onclick=()=>{$('filter').value='all';$('find').value='';listing();};
  $('load').hidden=true;
  $('app').hidden=false;
  listing();
  const initial=doc.edits.find(e=>e.edit==='R01-G922C') || doc.edits.find(passing) || doc.edits[0];
  select(initial);
  window.addEventListener('resize',()=>{if(!$('selection').hidden)select(active,false);});
  document.body.dataset.ready='true';
}
main().catch(e=>{
  $('app').hidden=true;
  $('load').hidden=false;
  set('load','This offline report needs a modern browser with JavaScript and gzip support. The terminal command footprint-atlas show also reads its source folder.');
  console.error(e);
});
