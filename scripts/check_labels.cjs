// Offline smoke and full-table checks in the production HTML.
const fs=require('node:fs');
const assert=require('node:assert/strict');
const {chromium}=require('playwright');

async function verify(browser,file) {
  const page=await browser.newPage({viewport:{width:1220,height:970}});
  const errors=[];
  page.on('request',r=>errors.push('Unexpected request '+r.resourceType()));
  page.on('console',x=>{if(x.type()==='error')errors.push(x.text());});
  page.on('pageerror',x=>errors.push(x.message));
  await page.setContent(fs.readFileSync(file,'utf8'));
  await page.waitForSelector('body[data-ready="true"]',{timeout:5000});
  assert.deepEqual(errors,[]);
  const [size,links,bounds]=await page.evaluate(()=>{
    let pairs=0,observed=0;
    for(const e of doc.edits)for(const r of e.rules){
      if(final(r)!==r.later*(r.direction==='more'?1:-1))throw Error('Direction failed');
      if(!r.pair)continue;
      pairs++;
      const pair=r.pair,c=pair.coverage;
      for(const key of ['ref','alt']){
        const values=pooled(pair[key]), hits=pair.kind==='or'?128-values[0]:values[3];
        if(hits!==r['first_'+key]+r['second_'+key])throw Error('Lost pair counts');
      }
      if(!c?.sign)continue;
      observed++;
      const zero=adverse(pair.recorded,c.total-c.complete);
      if(Math.abs(zero-(c.sign>0?c.low:c.high))>1e-10)throw Error('Full missing budget');
      if(c.required!==null){
        const before=adverse(pair.recorded,c.required-1);
        const after=adverse(pair.recorded,c.required);
        if(c.sign*before<=0 || c.sign*after>1e-12)throw Error('Tipping point');
      }else if(c.sign*zero<=0)throw Error('Unrecognized sign change');
    }
    return [doc.edits.length,pairs,observed];
  });
  if(size===742){
    assert.equal(links,1360);
    assert.equal(await page.textContent('#name'),'R01-G922C');
    assert.match(await page.textContent('#evidence'),/0\.0682/);
    assert.match(await page.textContent('#coverage'),/42 of the 44/);
    await page.getByRole('button',{name:'Half',exact:true}).click();
    assert.match(await page.textContent('#answer'),/\+20\.0/);
    await page.getByRole('button',{name:'First sign change'}).click();
    assert.match(await page.textContent('#answer'),/-0\.4/);
    await page.selectOption('#cohort','main');
    assert.match(await page.textContent('#tree'),/128 draws/);
    await page.click('#less');
    assert.match(await page.textContent('#question'),/1086/);
    await page.click('#more');
    await page.locator('#families button').last().click();
    assert.match(await page.textContent('#chart'),/-35\.2 to \+72\.7/);
    await page.fill('#find','w29-c918g');
    assert.equal(await page.textContent('#name'),'W29-C918G');
    await page.click('#reset');
    await page.selectOption('#filter','yes');
    assert.equal(await page.locator('#list button').count(),19);
    await page.selectOption('#filter','both');
    assert.ok(await page.isVisible('#nothing'));
    await page.click('#reset');
    await page.fill('#find','R01-G922C');
    await page.click('#reset');
    assert.equal(await page.locator('#list button').count(),742);
  }
  for(const width of [320,390,561,790,791,951,1250]){
    await page.setViewportSize({width,height:810});
    await page.evaluate(async()=>{
      for(const e of document.querySelectorAll('details'))e.open=true;
      await new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(resolve)));
    });
    const overflow=await page.evaluate(()=>['body','main','#tree','#coverage','#families','#chart'].filter(k=>{
      const x=document.querySelector(k);
      return x.clientWidth && x.scrollWidth>x.clientWidth+1;
    }));
    assert.deepEqual(overflow,[],'Overflow at '+width+' '+overflow);
    await page.evaluate(()=>{for(const e of document.querySelectorAll('details'))e.open=false;});
  }
  assert.deepEqual(errors,[]);
  console.log(size,'edits',links,'pairs',bounds,'measured limits, all widths and zero requests.');
  await page.close();
}

(async()=>{
  assert.ok(process.argv.length>2,'Give one or more HTML reports');
  const b=await chromium.launch({executablePath:process.env.ATLAS_CHROMIUM||undefined});
  try{
    for(const file of process.argv.slice(2)) await verify(b,file);
  }finally{await b.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
