// Check interactions locally from the bundled data, without opening a public page.
const { chromium } = require('playwright');
const assert = require('node:assert/strict');
const fs = require('node:fs');

async function check(browser, file) {
  const page = await browser.newPage({viewport:{width:1180,height:900}});
  const errors = [];
  page.on('pageerror', (e) => errors.push(e.message));
  page.on('console', (m) => { if(m.type()==='error')errors.push(m.text()); });
  page.on('request', (r) => errors.push(r.url()));
  await page.setContent(fs.readFileSync(file,'utf8'));
  assert.deepEqual(errors,[]);
  const loc = (id) => page.locator('#'+id);
  const size = async (width) => {
    await page.setViewportSize({width,height:1000});
    await page.evaluate(()=>new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(resolve))));
    const drift=await page.evaluate(()=>document.documentElement.scrollWidth-innerWidth);
    assert.equal(drift,0,'Horizontal overflow at '+width);
  };
  const n=await page.evaluate(()=>rows.length);
  if(!n){
    assert(await loc('noPairs').isVisible());
  }else{
    const changed=await page.evaluate(()=>{
      let checked=0;
      for(const j of rows.keys()){
        if(rows.length>300 && ![0,Math.floor(rows.length/2),rows.length-1].includes(j))continue;
        choose(j);
        const r=rows[j];
        const title=document.querySelector('#results h2').textContent;
        if(!title.includes(r.edit)||!title.includes(r.left+' / '+r.right))throw Error('Lost pair title');
        if(+el('pair').value!==j||el('edit').value!==r.edit)throw Error('Bad choice');
        if(el('map').querySelector('[aria-pressed="true"]').dataset.key!==String(j))throw Error('Arc mismatch');
        for(const s of r.samples){
          el('sample').value=s.sample;
          counts();
          if(s.status==='absent'){
            if(el('numbers').querySelector('table'))throw Error('Invented table');
            continue;
          }
          const cells=[...el('numbers').querySelectorAll('td')].map(q=>Number(q.textContent.replaceAll(',','')));
          const expected=[s.wt,s.alt].flatMap(v=>[0,1,4,2,3,5,6,7,8].map(i=>v[i]));
          if(JSON.stringify(cells)!==JSON.stringify(expected))throw Error('Cells changed');
          checked++;
        }
      }
      el('sample').value=labels[0];
      choose(passes[0]??0);
      return checked;
    });
    assert.equal(n>0,true);
    if(n===162 && (await loc('context').innerText()).includes('Doughty')){
      assert.equal(changed,648);
      assert.equal(await loc('edit').inputValue(),'B1-8to9');
      assert((await loc('results').innerText()).includes('1.210%'));
      assert((await loc('results').innerText()).includes('570 / 591'));
      if(process.env.ATLAS_PAIR_SHOT){
        assert(!fs.existsSync(process.env.ATLAS_PAIR_SHOT));
        await page.screenshot({path:process.env.ATLAS_PAIR_SHOT,fullPage:true});
      }
    }
    await page.locator('#method summary').click();
    if (await loc('audit').isVisible())await page.locator('#audit summary').click();
    await page.locator('#matrix summary').click();
    for(const width of [320,390,520,768,1000,1440])await size(width);
    if(n>12){
      await loc('prev').evaluate(b=>{if(!b.disabled)b.click()});
      await loc('next').evaluate(b=>{if(!b.disabled)b.click()});
    }
    await loc('matrixBody').locator('button').first().click();
    if(await loc('map').locator('[role="button"]').count()>1){
      const first=loc('map').locator('[role="button"]').first();
      const id=await first.getAttribute("data-key");
      await first.press('Enter');
      assert.equal(await loc('pair').inputValue(),id);
    }
    await loc('edit').selectOption({index:0});
    await loc('pair').selectOption({index:0});
    await loc('sample').selectOption({index:0});
    if(await loc('first').isEnabled())await loc('first').click();
  }
  assert.deepEqual(errors,[]);
  console.log(n,'tested pairs. Local data, count tables, keys, menus and widths agree.');
  await page.close();
}
(async()=>{
  assert(process.argv.length>2,'Supply at least one output HTML file');
  const browser=await chromium.launch({headless:true,executablePath:process.env.ATLAS_CHROMIUM||undefined});
  try{
    for(const f of process.argv.slice(2))await check(browser,f);
  }finally{await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1});
