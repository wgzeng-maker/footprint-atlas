"use strict";
const el=id=>document.getElementById(id);
const set=(id,s)=>{el(id).textContent=s;};
const make=(tag,text,cls)=>{
  const n=document.createElement(tag);
  if(text!==null)n.textContent=text;
  if(cls)n.className=cls;
  return n;
};
const number=v=>v.toLocaleString("en-US");
const percent=(v,n=128)=>n?(v<0?"−":"")+(100*Math.abs(v)/n).toFixed(1)+"%":"unresolved";
const columns=["Original","First","Second","Sum","Double"];
const patterns=[
  ["Accessible","Protected"],
  ["Both accessible","Accessible / protected","Protected / accessible","Both protected"],
  ["Below threshold","At least the threshold"],
  ["Below threshold","At least the threshold"],
  ["All equal","Last differs","Middle differs","First differs"]
];
const priority=["passed","repeated","weakened","no warning","unresolved"];
const stateColor={"passed":"#08756b","repeated":"#785d9c","weakened":"#92aabe","no warning":"#d4dfdd","unresolved":"#f3f5f1"};
let doc,windowNow,active,family=1,visible=[],percentages=false,reverse=false,filters="all";
const selected=c=>c.rules[family];
const matches=(c,f=filters)=>{
  const s=selected(c).status;
  return f==="all" || (f==="passed"&&s==="passed") || (f==="repeat"&&["passed","repeated"].includes(s)) ||
    (f==="available"&&c.double&&!c.unavailable) || (f==="ctcf"&&c.motif);
};
const rank=(a,b)=>priority.indexOf(selected(a).status)-priority.indexOf(selected(b).status)||
  Math.min(...(selected(b).change||[0]))-Math.min(...(selected(a).change||[0]))||a.key.localeCompare(b.key);
const option=(key,text)=>{const n=make("option",text);n.value=key;return n;};

function controls(prefer,requested){
  for(const o of el("filter").options)o.disabled=!doc.windows.some(w=>w.combinations.some(c=>matches(c,o.value)));
  if(el("filter").selectedOptions[0]?.disabled){filters="all";el("filter").value=filters;}
  const windows=doc.windows.filter(w=>w.combinations.some(c=>matches(c)));
  windowNow=windows.find(w=>w.window===prefer)||windows[0];
  el("region").replaceChildren(...windows.map(w=>option(w.window,w.window+" · "+number(w.combinations.filter(c=>matches(c)).length))));
  el("region").value=windowNow.window;
  visible=windowNow.combinations.filter(c=>matches(c)).sort(rank);
  el("choice").replaceChildren(...visible.map(c=>option(c.key,c.first+" + "+c.second+" · "+selected(c).status)));
  for(const k of ["prev","next"])el(k).disabled=visible.length<2;
  for(const [i,btn] of Array.from(el("families").children).entries())btn.setAttribute("aria-pressed",String(i===family));
  const count=windows.reduce((sum,w)=>sum+w.combinations.filter(c=>matches(c)).length,0);
  const passing=doc.windows.reduce((sum,w)=>sum+w.combinations.filter(c=>selected(c).status==="passed").length,0);
  set("scope",number(passing)+" passed across this report  ·  "+number(count)+" match this filter  ·  "+
    windowNow.retained+" retained readouts in "+windowNow.window+"  ·  Exclusion radius "+doc.guard+" bases");
  choose(visible.find(c=>c.key===requested)||visible[0]);
}

function counts(r){
  const data=[0,1,2].map(i=>r.tables[1][i].map((x,j)=>x+r.tables[2][i][j]));
  data.push(data[0].map((v,i)=>data[1][i]+data[2][i]-v));
  data.push(r.double_tables?r.double_tables[0].map((v,i)=>v+r.double_tables[1][i]):null);
  return data;
}

function plot(r,data){
  const target=el("bars");
  target.replaceChildren();
  const v=data.map(row=>row?r.event.reduce((s,i)=>s+row[i],0):null);
  const names=["Original",active.first,active.second,"Added","Double"];
  for(const [i,n] of v.entries()){
    const line=make("div",null,"barrow");
    line.dataset.kind=["base","edit","edit","sum","double"][i];
    const name=make("b",names[i]);name.title=names[i];
    const track=make("div",null,"track"),bar=make("span",null),output=make("output",n===null?"Unavailable":percent(n));
    if(n!==null){
      // The summed frequency can be as high as 200% on later rows.
      const width=50*Math.abs(n)/Math.max(128,Math.abs(v[3]));
      bar.style.left=(n<0?50-width:50)+"%";bar.style.width=width+"%";
      track.append(bar);
      output.append(make("small"," ("+n+")"));
    }
    line.append(name,track,output);target.append(line);
  }
  const axis=make("div",null,"axis"),extent=percent(Math.max(128,Math.abs(v[3])));
  axis.append(make("span","−"+extent),make("span","0"),make("span",extent));
  target.append(axis);
  const double=v[4]===null?"No double prediction is available for this check.":"The saved double gave "+v[4]+" of 128 ("+percent(v[4])+").";
  const verdict=v[3]<0?"Adding the changes predicts "+v[3]+" molecules out of 128. A count cannot fall below zero. ":
    v[3]>128?"Adding the changes puts the count above 128. ":"The early negative sum returns to "+percent(v[3])+" in the pooled checks. ";
  set("decision",verdict+double);
  const bound=Number(r.adjusted.toPrecision(3));
  set("technical","Shortfall out of 64 in the pilot and two checks   "+r.change.join(" / ")+
     ". Positive in "+r.positive+" of 8 later blocks. Adjusted bound "+bound+" assuming independent rows."+
     (r.valid_pairs?" All three pair tables valid in the two checks — "+r.valid_pairs.slice(1).map(t=>t.every(Boolean)?"yes":"no").join(", ")+".":""));
}

function coverage(r){
  const box=el("observed");box.replaceChildren();
  const x=r.coverage;
  if(!x){
    const text=windowNow.recorded?"There is no selected group to count here.":"No calls on the original DNA were supplied.";
    box.append(make("p",text));
    return;
  }
  box.append(make("p",x.complete+" of "+x.n+" original molecules have a call at every selected position."));
  if(x.unknown!==undefined){
    const bar=make("div",null,"meter");bar.setAttribute("aria-hidden","true");box.append(bar);
    for(const [key,what] of [["inside","In the group"],["outside","Outside"],["unknown","Unresolved"]]){
      const part=make("span",null,key);
      part.style.width=(100*x[key]/x.n)+"%";bar.append(part);
      const line=make("div",null,"item"),title=make("span",what);
      title.prepend(make("i",null,key));
      line.append(title,make("b",x[key]+"   ·   "+percent(x[key],x.n)));box.append(line);
    }
    box.append(make("p","A partial read can still settle the answer. A gap alone cannot rule out a footprint. Only the original sequence is shown here."));
  }else box.append(make("p","No early negative group was selected. Coverage describes the first eligible location."));
}

function table(head){
  const tbl=make("table",null),tr=make("tr",null);
  const thead=make("thead",null);
  for(const value of head){const cell=make("th",value);cell.scope="col";tr.append(cell);}
  thead.append(tr);tbl.append(thead);
  return tbl;
}

function annotate(tbl){
  const headings=Array.from(tbl.querySelectorAll("th"),h=>h.textContent);
  for(const row of tbl.querySelectorAll("tr")){
    Array.from(row.querySelectorAll("td")).forEach((v,i)=>v.dataset.label=headings[i]);
  }
  return tbl;
}

function cellView(r,data){
  const area=el("within");
  area.replaceChildren();
  if(!data){
    set("cells","There is no selected pattern to inspect.");
    set("cellsnote","");el("units").hidden=true;return;
  }
  el("units").hidden=false;
  set("cellsnote","Later predictions out of 128 per sequence. Sum adds the two effects."+
     (r.event.length?" The highlighted rows define the group.":" The first eligible location is shown."));
  const grid=table(["Pattern",...columns]);
  for(const [i,name] of patterns[family].entries()){
    const row=make("tr",null,r.event.includes(i)?"flagged":"");
    row.append(make("td",name));
    for(const x of data){
      const n=x?x[i]:null;
      row.append(make("td",n===null?"—":percentages?percent(n):n,n<0||n>128?"invalid":""));
    }
    grid.append(row);
  }
  el("cells").replaceChildren(annotate(grid));
  if(family!==1)return;
  const [first,second]=reverse?r.sites.slice().reverse():r.sites;
  const title=make("div",null,"labelrow pivot"),swap=make("button","Swap positions");
  swap.id="reverse";
  swap.addEventListener("click",()=>{reverse=!reverse;cellView(r,data);el("reverse").focus({preventScroll:true});});
  title.append(make("h3","Inside each group"),swap);
  area.append(title,make("p","How often is "+second+" protected, given the call at "+first+"? Each denominator is the size of that group."));
  const part=table(["At "+first,"Original","First","Second","Double"]);
  for(const i of [0,2]){
    const line=make("tr",null);line.append(make("td",i?"Protected":"Accessible"));
    for(const k of [0,1,2,4]){
      let x=data[k];
      if(!x){line.append(make("td","—"));continue;}
      if(reverse)x=[x[0],x[2],x[1],x[3]];
      const n=x[i]+x[i+1],y=x[i+1];
      const cell=make("td",n?percent(y,n):"Empty");
      cell.append(make("small",n?y+" / "+n:"0 rows"));
      line.append(cell);
    }
    part.append(line);
  }
  const panel=make("div",null,"scroll");panel.append(annotate(part));area.append(panel);
}

function svg(tag,attrs,text){
  const n=document.createElementNS("http://www.w3.org/2000/svg",tag);
  for(const [k,v] of Object.entries(attrs))n.setAttribute(k,String(v));
  if(text!==undefined)n.textContent=text;
  return n;
}
function link(c,n){
  n.style.cursor="pointer";
  n.append(svg("title",{},c.first+" + "+c.second+" · "+selected(c).status));
  n.addEventListener("click",()=>choose(c));
  return n;
}
function network(){
  const canvas=el("map");
  canvas.replaceChildren();
  const tags=Object.keys(windowNow.singles).sort((a,b)=>windowNow.singles[a]-windowNow.singles[b]||a.localeCompare(b));
  const ids=new Map(tags.map((k,i)=>[k,i]));
  const large=tags.length>7;
  canvas.setAttribute("viewBox",large?"0 0 350 280":"0 0 350 218");
  const desc=large?"Each square links two edits. Rows and columns follow DNA position.":
    "Each line connects two substitutions that were screened together.";
  set("maptitle",windowNow.window);
  set("mapnote",desc+" Orange marks your selection. Select another link or use the menu. "+visible.length+" of "+windowNow.combinations.length+" shown.");
  const names=[active.first,active.second];
  const legend=el("legend");legend.replaceChildren();
  for(const state of priority){
    const n=visible.filter(c=>selected(c).status===state).length;
    if(!n)continue;
    const label=make("span",number(n)+" "+state),chip=make("i",null);
    chip.style.background=stateColor[state];label.prepend(chip);legend.append(label);
  }
  if(large){
    const side=240,scale=side/tags.length;
    const pos=i=>[59+scale*i,10+scale*i];
    canvas.append(svg("rect",{x:59,y:10,width:side,height:side,fill:"#f1f5f4"}));
    for(const c of visible){
      const [a,b]=[ids.get(c.first),ids.get(c.second)];
      for(const [i,j] of [[a,b],[b,a]]){
        canvas.append(link(c,svg("rect",{x:pos(i)[0],y:pos(j)[1],width:scale,height:scale,
          stroke:"#fff","stroke-width":.3,fill:stateColor[selected(c).status]})));
      }
    }
    const a=ids.get(active.first),b=ids.get(active.second);
    for(const [i,j] of [[a,b],[b,a]]){
      canvas.append(link(active,svg("rect",{x:pos(i)[0],y:pos(j)[1],width:scale,height:scale,
        stroke:"#8f350f","stroke-width":1.1,fill:"#ed7c38"})));
    }
    const X=pos(b)[0]+scale/2,Y=pos(a)[1]+scale/2;
    canvas.append(svg("text",{x:53,y:Y+3.5,"text-anchor":"end",fill:"#913711","font-size":10},active.first.slice(0,9)));
    canvas.append(svg("text",{x:X,y:268,"text-anchor":"middle",fill:"#913711","font-size":10},active.second.slice(0,9)));
    canvas.append(svg("path",{d:"M56 "+Y+"H"+X+"V253",fill:"none",stroke:"#a84a1d","stroke-width":.8,"stroke-dasharray":"2,2","pointer-events":"none"}));
  }else{
    const centers=tags.map((t,i)=>{
      if(tags.length===2)return [82+i*186,108];
      const q=i*2*Math.PI/tags.length-Math.PI/2;
      return [175+120*Math.cos(q),108+83*Math.sin(q)];
    });
    for(const c of [...visible.filter(z=>z!==active),active]){
      const [x1,y1]=centers[ids.get(c.first)],[x2,y2]=centers[ids.get(c.second)];
      const color=c===active?"#ce512a":stateColor[selected(c).status];
      canvas.append(svg("line",{x1,x2,y1,y2,stroke:color,"stroke-width":c===active?4.5:2.8}));
      canvas.append(link(c,svg("line",{x1,x2,y1,y2,stroke:"transparent","stroke-width":12})));
    }
    for(const [i,t] of tags.entries()){
      const [x,y]=centers[i],on=names.includes(t);
      const g=svg("g",{});
      g.append(svg("rect",{x:x-42,y:y-15,width:84,height:30,rx:14,
        fill:on?"#123947":"#f0f4f3",stroke:on?"#123947":"#a0b8b6"}));
      g.append(svg("text",{x,y:y+4.5,"text-anchor":"middle","font-weight":600,"font-size":12.4,
        "font-family":"monospace",fill:on?"white":"#3d5f69"},t.length>9?t.slice(0,8)+"…":t));
      g.append(svg("title",{},t+" at "+windowNow.singles[t]));canvas.append(g);
    }
  }
  const motif=active.motif;
  const msg=motif===null?"The CTCF score is incomplete.":
    motif?"Both edits weaken the same predicted CTCF match, starting at "+windowNow.motifs[active.first].start+".":
    "The two edits did not meet the shared CTCF score rule.";
  set("motif",motif===undefined?"The links describe comparisons of predictions. Protein identity is unknown.":msg+" This sequence score cannot confirm binding.");
}

function choose(c){
  active=c;
  el("choice").value=c.key;
  const r=selected(c);
  set("name",c.key);
  set("status",r.status==="passed"?"Warning passed":r.status);el("status").dataset.state=r.status;
  if(r.event?.length){
    set("event",r.event.map(i=>patterns[family][i]).join(" or "));
    const label=r.span.length?"Threshold of "+r.span[2]+" of "+r.sites.length+" protected between "+r.span[0]+" and "+r.span[1]:
      "Readouts at "+r.sites.join(", ");
    set("where",label+" · "+number(r.eligible)+" eligible · "+(r.tied>1?number(r.tied)+" tied in the pilot":"unique pilot choice"));
    plot(r,counts(r));
  }else{
    const blocked=r.status==="unresolved";
    set("event",blocked?"No eligible choice":"No negative group in the pilot");
    set("where",number(r.eligible)+" eligible choices");
    el("bars").replaceChildren();
    set("decision",blocked?"No comparison was possible with these settings. Keep this case unresolved.":
      "Adding the changes stayed within the probability limits in this search. That still leaves the actual double prediction open.");
    set("technical",c.unavailable?"Double unavailable for the check · "+c.unavailable:
        r.tables?"First eligible location at "+r.sites.join(", ")+".":"No group was chosen for a later test.");
  }
  coverage(r);
  cellView(r,r.tables?counts(r):null);
  network();
}

async function mount(){
  const bytes=Uint8Array.from(atob(el("saved").textContent.trim()),c=>c.charCodeAt(0));
  const stream=new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"));
  doc=await new Response(stream).json();
  if(doc.format!=="footprint-atlas/combinations/1")throw Error("Unknown format");
  const names=["One position","Two positions",doc.short.width+" bases · short",doc.long.width+" bases · long","Three-way check"];
  family=doc.source==="demo"?4:1;
  names.forEach((f,i)=>{
    const button=make("button",f);
    button.addEventListener("click",()=>{family=i;controls(windowNow.window,active.key);});
    el("families").append(button);
  });
  const all=doc.windows.flatMap(w=>w.combinations);
  set("source",{demo:"Synthetic example · repeated rows",archive:"Mouse · saved SMFNet predictions",input:"Supplied model predictions"}[doc.source]);
  set("total",number(all.length));set("doubles",number(all.filter(c=>c.double&&!c.unavailable).length)+" with saved double predictions");
  if(doc.source!=="archive")el("filter").querySelector('[value="ctcf"]').hidden=true;
  if(doc.source==="demo")set("coverage-title","Constructed original");
  const rule=x=>x.width+" bases require at least "+x.minimum+" readouts and "+x.fraction.join("/")+" protected";
  set("settings","Measured positions must be shared by the original and all singles in that region and farther than "+doc.guard+" bases from any single edit. Short spans of "+rule(doc.short)+". Long spans of "+rule(doc.long)+". The correction includes "+number(doc.tests)+" tests.");
  el("region").addEventListener("change",e=>controls(e.target.value));
  el("filter").addEventListener("change",e=>{filters=e.target.value;controls(windowNow.window,active.key);});
  el("choice").addEventListener("change",e=>choose(visible.find(c=>c.key===e.target.value)));
  for(const [k,v] of [["prev",-1],["next",1]]){
    el(k).addEventListener("click",()=>choose(visible[(visible.indexOf(active)+visible.length+v)%visible.length]));
  }
  el("units").addEventListener("click",()=>{
    percentages=!percentages;
    set("units",percentages?"Show counts":"Show percentages");
    const r=selected(active);
    cellView(r,r.tables?counts(r):null);
  });
  controls(doc.source==="archive"?"W04":null);
  el("loading").hidden=true;el("app").hidden=false;
  document.body.dataset.ready="true";
}
mount().catch(e=>{
  set("loading","Could not read this file. Use a current browser with gzip support, or read the exported tables in the terminal.");
  console.error(e);
});
