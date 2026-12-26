// Exercise the static exports without a server or any network requests.
const fs=require("node:fs");
const assert=require("node:assert/strict");
const {chromium}=require("playwright");

async function verify(browser,file){
  const page=await browser.newPage({viewport:{width:1200,height:960}});
  const errors=[];
  page.on("request",r=>errors.push("Unexpected request "+r.resourceType()));
  page.on("pageerror",e=>errors.push(e.message));
  page.on("console",e=>{if(e.type()==="error")errors.push(e.text());});
  await page.setContent(fs.readFileSync(file,"utf8"));
  await page.waitForSelector("body[data-ready=true]",{timeout:6000});
  const [source,size,plotted]=await page.evaluate(()=>{
    let size=0,plotted=0;
    for(const w of doc.windows){
      for(const c of w.combinations){
        size++;
        for(const r of c.rules){
          if(!r.tables)continue;
          const stages=counts(r);
          if(stages.some(v=>v&&v.reduce((a,b)=>a+b,0)!==128))throw Error("Bad pooled count");
          if(r.event.length){
            plotted++;
            if(r.event.reduce((a,i)=>a+stages[3][i],0)!==-(r.change[1]+r.change[2]))throw Error("Bad sum");
            if(r.coverage){
              const v=r.coverage;
              if(v.inside+v.outside+v.unknown!==v.n)throw Error("Partial observations lost");
            }
          }
        }
      }
    }
    return [doc.source,size,plotted];
  });
  const content=id=>page.textContent("#"+id);
  if(size===9745){
    assert.equal(plotted,14669);
    assert.equal(await content("name"),"W04-C1211G+G1216A");
    assert.match(await content("decision"),/[-−]83 molecules out of 128/);
    assert.match(await content("within"),/21 \/ 105/);
    assert.match(await content("observed"),/28 +· +23\.9/);
    await page.click("#reverse");
    assert.match(await content("within"),/10 \/ 94/);
    await page.click("#reverse");
    await page.click("#units");
    assert.match(await content("cells"),/65\.6%/);
    await page.click("#units");
    await page.locator("#map line[stroke=transparent]").first().evaluate(e=>e.dispatchEvent(new MouseEvent("click")));
    assert.notEqual(await content("name"),"W04-C1211G+G1216A");
    await page.click("#next");
    await page.selectOption("#filter","passed");
    assert.equal(await page.locator("#region option").count(),5);
    await page.selectOption("#region","W22");
    assert.match(await content("where"),/950, 960/);
    await page.selectOption("#filter","available");
    assert.equal(await page.locator("#region option").count(),18);
    await page.selectOption("#filter","ctcf");
    assert.match(await content("scope"),/263 match/);
    await page.selectOption("#region","R01");
    assert.equal(await page.locator("#choice option").count(),111);
    await page.selectOption("#filter","all");
    assert.equal(await page.locator("#map rect title").count(),1007*2+2);
    await page.locator("#map rect:has(title)").nth(8).evaluate(e=>e.dispatchEvent(new MouseEvent("click")));
    assert.match(await content("name"),/^R01/);
    await page.selectOption("#filter","repeat");
    assert.equal(await page.locator("#choice option").count(),32);
    await page.getByRole("button",{name:"Three-way check"}).click();
    assert.equal(await page.inputValue("#filter"),"all");
    assert.match(await content("scope"),/^0 passed/);
    await page.selectOption("#region","W04");
    await page.getByRole("button",{name:"Two positions"}).click();
  }else if(source==="demo"){
    assert.equal(size,1);
    assert.match(await content("event"),/All equal/);
    assert.match(await content("decision"),/64 molecules/);
    await page.getByRole("button",{name:"Two positions"}).click();
    assert.match(await content("event"),/No negative/);
    await page.getByRole("button",{name:/long/}).click();
    assert.match(await content("event"),/No eligible/);
  }
  for(const width of [320,370,600,601,768,780,940,1280]){
    await page.setViewportSize({width,height:980});
    await page.evaluate(()=>{document.querySelector("details").open=true;});
    const issues=await page.evaluate(()=>{
      const errors=[];
      if(document.documentElement.scrollWidth>window.innerWidth+1)errors.push("document");
      for(const n of document.querySelectorAll("nav,section,.sheet,#map,#decision,#scope,.item,details")){
        if(n.scrollWidth>n.clientWidth+2)errors.push(n.id||n.className);
      }
      if(window.innerWidth<=600)for(const n of document.querySelectorAll(".scroll"))if(n.scrollWidth>n.clientWidth+2)errors.push("mobile cells");
      return errors;
    });
    assert.deepEqual(issues,[],String(width)+" px "+issues.join(","));
  }
  for(const i of [0,1,2,3,4])await page.locator("#families button").nth(i).click();
  assert.deepEqual(errors,[]);
  console.log(size+" combinations, "+plotted+" group counts. Eight widths. Zero network requests.");
  await page.close();
}
(async()=>{
  assert.ok(process.argv.length>2);
  const browser=await chromium.launch({executablePath:process.env.ATLAS_CHROMIUM});
  try{for(const file of process.argv.slice(2))await verify(browser,file);}
  finally{await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
