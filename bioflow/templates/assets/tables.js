async function tablesView(project,root){
  const files=await studioApi("/api/tables",project);
  const ctr=root.querySelector(".studio-controls"), panel=root.querySelector(".studio-results");
  ctr.innerHTML=`<label>结果表 <select>${studioOptions(files)}</select></label><label>搜索 <input type="search"></label>
    <label><input data-p type="checkbox">padj &lt; 0.05</label><label><input data-f type="checkbox">|log2FC| &gt; 1</label>
    <a class="btn ghost sm" data-download download>下载原始表</a>`;
  if(!files.length){panel.textContent="尚无结果表";return;}
  let page=1,sort="",dir="asc",request=0;
  async function refresh(){
    const id=++request, path=ctr.querySelector("select").value;
    const pCb=ctr.querySelector("[data-p]"), fCb=ctr.querySelector("[data-f]");
    const args={path,page,dir,q:ctr.querySelector("[type=search]").value};
    if(sort)args.sort=sort;
    if(pCb.checked && !pCb.disabled)args.padj_max=.05;
    if(fCb.checked && !fCb.disabled)args.lfc_min=1;
    const d=await studioApi("/api/table",project,args);
    if(id!==request)return;
    pCb.disabled=d.has_padj===false; if(pCb.disabled)pCb.checked=false;
    fCb.disabled=d.has_lfc===false; if(fCb.disabled)fCb.checked=false;
    ctr.querySelector("a").href="/api/table?"+new URLSearchParams({project,path,download:1});
    const renderCell=(c,val)=>{
      const s=val===null||val===undefined?"":String(val);
      return c==="gene"&&s.trim()!==""?`<button class="lnk" data-gene="${esc(s)}">${esc(s)}</button>`:esc(s);
    };
    panel.innerHTML=`<div class="studio-scroll"><table class="tbl"><thead><tr>${d.columns.map(c=>`<th><button class="lnk th" data-sort="${esc(c)}">${esc(c)}${sort===c?(dir==="asc"?" ↑":" ↓"):""}</button></th>`).join("")}</tr></thead>
      <tbody>${d.rows.map(r=>"<tr>"+d.columns.map(c=>"<td>"+renderCell(c,r[c])+"</td>").join("")+"</tr>").join("")}</tbody></table></div>
      <div class="pager"><button class="btn ghost sm" data-back ${page<=1?"disabled":""}>上一页</button><span class="sub">${page} / ${Math.max(1,Math.ceil(d.total/d.limit))} · 共 ${d.total} 行</span>
      <button class="btn ghost sm" data-next ${page*d.limit>=d.total?"disabled":""}>下一页</button></div><aside hidden></aside>`;
  }
  studioEvent(root,ctr,"input",async e=>{
    page=1;
    if(e.target.tagName==="SELECT"){
      sort="";
      ctr.querySelector("[data-p]").disabled=false; ctr.querySelector("[data-p]").checked=false;
      ctr.querySelector("[data-f]").disabled=false; ctr.querySelector("[data-f]").checked=false;
    }
    await refresh();
  });
  studioEvent(root,panel,"click",async e=>{
    const b=e.target.closest("button");if(!b)return;
    if(b.hasAttribute("data-gene")){
      if(!b.dataset.gene)return;
      const rows=await studioApi("/api/gene",project,{symbol:b.dataset.gene});
      const aside=panel.querySelector("aside");aside.hidden=false;
      aside.innerHTML=`<button class="btn ghost sm" data-close>关闭</button><h2>${esc(b.dataset.gene)}</h2>`+
        rows.map(r=>`<p>${esc(r.table)} · log2FC ${esc(r.log2FoldChange??r.log2FC??"—")} · padj ${esc(r.padj??r.FDR??"—")}</p>`).join("");return;
    }
    if(b.hasAttribute("data-close")){panel.querySelector("aside").hidden=true;return;}
    if(b.dataset.sort){dir=sort===b.dataset.sort&&dir==="asc"?"desc":"asc";sort=b.dataset.sort;page=1;await refresh();return;}
    if(b.hasAttribute("data-next")){page+=1;await refresh();return;}
    if(b.hasAttribute("data-back") && page>1){page-=1;await refresh();}
  });
  await refresh();
}
load(); if (!STATIC){ setInterval(poll, 3000); loadColab(); setInterval(loadColab, 15000); }
