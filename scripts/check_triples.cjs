// Local reports only. Exercise the actual markup and controls without a server.
const fs = require('node:fs');
const assert = require('node:assert/strict');
const { chromium } = require('playwright');

async function verify(browser,file) {
  const page = await browser.newPage();
  const errors = [];
  page.on('pageerror',e=>errors.push(e.message));
  page.on('console',e=>{if(e.type()==='error')errors.push(e.text());});
  page.on('request',r=>errors.push('Unexpected request '+r.resourceType()));
  await page.setContent(fs.readFileSync(file,'utf8'),{waitUntil:'load'});
  assert.deepEqual(errors,[]);
  const size = await page.evaluate(()=>doc.panels.length);
  const text = id=>page.locator('#'+id).innerText();
  const first = await text('edit');
  for (const width of [320,390,480,720,768,960,980,1160,1350]) {
    await page.setViewportSize({width,height:910});
    const clipped=await page.evaluate(()=>{
      document.querySelectorAll('details').forEach(v=>v.open=true);
      const boxes=[document.documentElement,...document.querySelectorAll('main,aside,.panel,.branch,.stage,.experiment,table,nav,nav button,details')];
      return boxes.filter(v=>v.clientWidth && v.scrollWidth>v.clientWidth+1).map(v=>v.id||v.className||v.tagName);
    });
    assert.deepEqual(clipped,[],'Overflow at '+width+': '+clipped);
  }
  await page.locator('#find').fill('NO-MATCH-PROBE-777894');
  assert(await page.locator('#empty').isVisible());
  assert(!(await page.locator('#result').isVisible()));
  await page.locator('#find').fill(first.toLowerCase());
  assert.equal(await text('edit'),first);
  await page.locator('#find').fill('');
  const info=await page.evaluate(()=>{
    const check=(x,m)=>{if(!x)throw Error(m);};
    const choose=(id,x)=>{$(id).value=x;$(id).dispatchEvent(new Event('change'));};
    let tested=0, rotations=0, settings=0;
    const pairs = a=>[0,1,2].map(drop=>{
      const out=[0,0,0,0];
      a.forEach((n,i)=>{ const k=parseInt(code(i,3).split('').filter((v,j)=>j!==drop).join(''),2); out[k]+=n; });
      return out.join('/');
    }).join('|');
    for (const option of $('band').options) {
      choose('band',option.value);
      const part=doc.panels.filter(v=>v.band===option.value);
      for(const f of ['all','weak','blank','yes','no']){
        choose('filter',f);
        const matches=part.filter(({example:e})=>f==='all'||(f==='weak'&&e&&(!e.observed||e.observed.complete<20))||
          (f==='blank'&&!e)||(f==='yes'&&e?.repeat)||(f==='no'&&e&&!e.repeat));
        check($('list').children.length===matches.length,'Edit filter failed');
        check($('result').hidden===!matches.length,'Wrong empty state');
      }
      choose('filter','all');
      const nodes=Array.from($('list').children);
      const ids=new Set([0,Math.floor(nodes.length/2),nodes.length-1]);
      if(nodes.length<=25) nodes.forEach((_,i)=>ids.add(i));
      for(const j of ids){
        nodes[j].click();
        const {edit,example:e}=part[j];
        check($('edit').textContent===edit,'Incorrect selection');
        check($('examples').hidden===!e,'Unexpected group panel');
        tested++;
        if(!e)continue;
        const saved=sum(e.edited);
        const same=pairs(saved);
        for(const which of [0,1,2]){
          choose('response',String(which));
          check($('question').innerText.includes(e.sites[which]),'Wrong response');
          const options=[0,1,2].filter(v=>v!==which);
          if(e.observed){
            const recorded=Array.from({length:4},()=>[0,0]);
            e.observed.table.forEach((n,k)=>{
              const w=k.toString(3).padStart(3,'0');
              if(!w.includes('2'))recorded[parseInt(options.map(t=>w[t]).join(''),2)][Number(w[which])]+=n;
            });
            check(recorded.every(([a,b],k)=>current.observed.groups[k].n===a+b&&current.observed.groups[k].marked===b),'Recorded groups changed');
          }
          for(const btn of ['low','high','reset']){
            $(btn).click();
            const rows=[...$('cells').children];
            check(rows.length===8,'Missing words');
            const v=rows.map(u=>Number(u.lastElementChild.textContent));
            check(v.every(n=>Number.isInteger(n)&&n>=0)&&pairs(v)===same,'A pair table changed');
            check(v[7]===Number($('joint').value),'Incorrect final count');
            if(btn==='reset')check(saved.join('/')===v.join('/'),'Did not restore edited table');
            for(let k=0;k<4;k++){
              const vals=[0,0];
              v.forEach((n,z)=>{
                const w=code(z,3);
                if(options.map(x=>w[x]).join('')===code(k))vals[Number(w[which])]+=n;
              });
              const expected=percent(vals[1],vals[0]+vals[1]);
              check($('trial'+k).textContent.endsWith(expected),'Wrong conditional in trial');
            }
            settings++;
          }
          rotations++;
        }
      }
    }
    return {tested,rotations,settings};
  });
  assert.deepEqual(errors,[]);
  console.log(size,'entries, nine sizes,',info);
  await page.close();
}

(async()=>{
  const files=process.argv.slice(2);
  assert(files.length,'Provide a report file');
  const browser=await chromium.launch({headless:true,executablePath:process.env.ATLAS_CHROMIUM||undefined});
  try{for(const file of files)await verify(browser,file);}
  finally{await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
