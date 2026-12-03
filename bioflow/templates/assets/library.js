/* ---------------- resource library (#/lib) ---------------- */
const LIB_KINDS = [
  ["", "全部"],
  ["gene_sets", "基因集"],
  ["markers", "Marker"],
  ["literature", "文献资料"],
  ["protocols", "实验规程"],
  ["reference", "参考资料"],
  ["other", "其他"],
];
const LIB_KIND_ZH = Object.fromEntries(LIB_KINDS.filter(([k])=>k));
const LIB_KIND_STYLE = {
  gene_sets: "background:var(--ok)",
  markers: "background:var(--accent)",
  literature: "background:var(--lav);color:var(--ink-deep)",
  protocols: "background:var(--info);color:var(--ink-deep)",
  reference: "background:var(--ink)",
  other: "background:var(--na);color:var(--ink-deep)",
};
const LIB_ROLE_ZH = {
  geneset_table: "基因集主表",
  gmt: "GMT",
  table: "表格",
  literature_pdf: "文献 PDF",
  supplement_doc: "补充文档",
  script: "脚本",
  image: "图片",
  doc: "文档",
  other: "其他",
};
const LIB_MATCH_ZH = {
  gene_exact: "基因精确匹配",
  set_name: "基因集名称",
  gene_partial: "基因模糊匹配",
  resource_meta: "资料/文件名",
};
const LIB_PREVIEW_RE = /^\.(pdf|png|jpe?g)$/i;
let LIB = {
  list: null,
  kinds: null,
  base: "",
  item: {},
  sets: {},
  expanded: {},
  editing: null,
  appendOpen: false,
  usageOpen: {},
  kind: "",
  q: "",
  hits: [],
  searching: false,
  uploading: false,
  searchReq: 0,
};
let libSearchTimer = null;

function libRoute(){
  const m = location.hash.match(/^#\/lib(?:\/([^/?#]+))?\/?$/);
  if (!m || !m[1]) return { view: "list", id: null, badId: false };
  try{
    return { view: "detail", id: decodeURIComponent(m[1]), badId: false };
  }catch(_){
    return { view: "list", id: null, badId: true };
  }
}
function libKindBadge(kind){
  const st = LIB_KIND_STYLE[kind] || LIB_KIND_STYLE.other;
  return `<span class="badge" style="margin:0;${st}">${esc(LIB_KIND_ZH[kind] || kind || "其他")}</span>`;
}
function libSearchResultsHtml(){
  if (!LIB.q) return `<div class="sub s125">输入基因符号（如 <code>YAP1</code>）、基因集名、标签或文件名，即时跨所有资料检索。</div>`;
  if (LIB.searching && !LIB.hits.length) return `<div class="sub s125">检索中…</div>`;
  if (!LIB.hits.length) return `<div class="empty">没有找到匹配「${esc(LIB.q)}」的基因、基因集或资料</div>`;
  return `<table class="ptab"><thead><tr><th>匹配类型</th><th>资料 / 基因集</th><th>命中内容</th></tr></thead><tbody>
    ${LIB.hits.map(h => {
      const mtype = LIB_MATCH_ZH[h.match_type] || h.match_type;
      const pills = (h.matched_genes || []).map(g => `<span class="lib-pill">${esc(g)}</span>`).join("");
      const href = `#/lib/${esc(encodeURIComponent(h.resource_id))}`;
      return `<tr>
        <td style="white-space:nowrap"><span class="chip">${esc(mtype)}</span></td>
        <td><a href="${href}"><b>${esc(h.resource_title || h.resource_id)}</b></a>
          <div class="sub xs">${h.set_name ? `基因集：<b>${esc(h.set_name)}</b> · ${Number(h.n_genes || 0)} 基因` : `${esc(h.resource_id)}${h.n_genes ? ` · ${Number(h.n_genes)} 个去重基因` : ""}`}</div></td>
        <td>${pills ? `<div class="lib-pills" style="margin-top:0">${pills}</div>` : `<span class="sub">—</span>`}</td>
      </tr>`;
    }).join("")}
  </tbody></table>`;
}
async function runLibSearch(){
  const q = (LIB.q || "").trim();
  const reqId = ++LIB.searchReq;
  if (!q){
    LIB.hits = []; LIB.searching = false;
    const el = $("#libSearchResults"); if (el) el.innerHTML = libSearchResultsHtml();
    return;
  }
  LIB.searching = true;
  const el = $("#libSearchResults"); if (el && !LIB.hits.length) el.innerHTML = libSearchResultsHtml();
  try{
    const resp = await fetch(`/api/library/search?q=${encodeURIComponent(q)}`);
    const j = await resp.json();
    if (reqId !== LIB.searchReq) return;
    LIB.hits = resp.ok ? (j.hits || []) : [];
  }catch(_){
    if (reqId !== LIB.searchReq) return;
    LIB.hits = [];
  }finally{
    if (reqId === LIB.searchReq){
      LIB.searching = false;
      const box = $("#libSearchResults"); if (box) box.innerHTML = libSearchResultsHtml();
    }
  }
}
async function libPage(){
  const rt = libRoute();
  if (rt.badId){
    $("#crumb").innerHTML = `/ <a href="#/kb">知识库</a> / <a href="#/lib">资料库</a>`;
    document.title = "资料库 · BioFlow";
    $("#app").innerHTML = `<section class="phead"><a class="back" href="#/lib">← 资料库</a><h1 style="margin-top:12px">无效的资料链接</h1></section>
      <div class="card sec empty">链接编码无效，请返回资料库列表重新选择。</div>`;
    return;
  }
  if (rt.id) return libDetailPage(rt.id);
  $("#crumb").innerHTML = `/ <a href="#/kb">知识库</a> / <a href="#/lib">资料库</a>`;
  document.title = "资料库 · BioFlow";
  if (STATIC){
    $("#app").innerHTML = `<section class="hero"><div class="eyebrow">Resource Library</div><h1>资料库</h1></section>
      <div class="card sec empty">只读快照不包含资料库，请用 <code>python -m bioflow notebook</code> 打开。</div>`;
    return;
  }
  if (LIB.list === null){
    $("#app").innerHTML = `<section class="hero"><div class="eyebrow">Resource Library</div><h1>资料库</h1><p>加载中…</p></section>`;
    try{
      const resp = await fetch("/api/library");
      if (!resp.ok) throw new Error(resp.status);
      const j = await resp.json();
      LIB.list = j.resources || [];
      LIB.kinds = j.kinds || LIB_KINDS.filter(([k])=>k).map(([k])=>k);
      LIB.base = j.base || "";
    }catch(e){
      LIB.list = null;
      $("#app").innerHTML = `<section class="hero"><div class="eyebrow">Resource Library</div><h1>资料库</h1></section>
        <div class="card sec empty">读取资料库失败（${esc(String(e.message || e))}）。</div>`;
      return;
    }
    const nowRt = libRoute();
    if (!/^#\/lib/.test(location.hash) || nowRt.id) return;
  }
  const all = LIB.list || [];
  const totalSets = all.reduce((a, r) => a + Number((r.genesets || {}).n_sets || 0), 0);
  const totalFiles = all.reduce((a, r) => a + Number(r.n_files || 0), 0);
  const totalBytes = all.reduce((a, r) => a + Number(r.total_bytes || 0), 0);
  const readonly = !!(STATIC || (S && S.readonly));
  const filtered = LIB.kind ? all.filter(r => r.kind === LIB.kind) : all;

  let h = `<section class="hero"><div class="eyebrow">Knowledge Base</div><h1>知识库</h1>
    <p>资料库放你自己上传的基因集、marker、文献和规程文件，分析里用 <code>library:&lt;id&gt;</code> 引用。</p></section>
    ${kbTabs("lib")}<div class="sub" style="margin:-4px 0 14px">${all.length} 份资料 · ${totalSets} 个基因集 · ${totalFiles} 个文件（${fsize(totalBytes)}）${LIB.base ? ` · 目录 <code>${esc(LIB.base)}/_library</code>` : ""}</div>`;

  h += `<section class="card sec"><div class="hd"><h2>即时基因与资料检索</h2></div>
    <div class="row" style="gap:8px;flex-wrap:wrap;margin-bottom:10px">
      <input id="libSearchQ" value="${esc(LIB.q)}" placeholder="搜索基因符号（如 YAP1）、基因集名、标签或文件名…" autocomplete="off"
        style="flex:1;min-width:220px;border:1px solid var(--line);background:var(--card);border-radius:9px;padding:7px 12px">
      <button class="btn ghost" id="libSearchClear" style="height:34px;${LIB.q ? "" : "display:none"}">清空</button>
    </div>
    <div id="libSearchResults">${libSearchResultsHtml()}</div></section>`;

  if (!readonly){
    h += `<section class="card sec"><div class="hd"><h2>上传资料 <small>支持 .zip（自动解压并识别基因集）、.xlsx / .gmt / .csv / .tsv、PDF、文档</small></h2></div>
      <form id="libUploadForm" class="libform">
        <label>选择文件 *<input type="file" id="libUpFile" accept=".zip,.xlsx,.gmt,.csv,.tsv,.pdf,.md,.txt,.docx" required></label>
        <label>标题（可选）<input type="text" id="libUpTitle" placeholder="留空则从文件名推导"></label>
        <label>分类<select id="libUpKind"><option value="">自动识别</option>${LIB_KINDS.filter(([k])=>k).map(([k,v])=>`<option value="${esc(k)}">${esc(v)}</option>`).join("")}</select></label>
        <label>物种（可选）<input type="text" id="libUpOrg" placeholder="如 Homo sapiens"></label>
        <label>标签（逗号分隔）<input type="text" id="libUpTags" placeholder="如 mechano,yap,stiffness"></label>
        <label>简介（可选）<input type="text" id="libUpDesc" placeholder="一句话说明资料内容"></label>
        <label style="flex-direction:row;align-items:center;gap:6px;align-self:center;padding-top:14px"><input type="checkbox" id="libUpOverwrite"> 同名覆盖</label>
        <button class="btn" id="libUpBtn" type="submit" style="height:36px" ${LIB.uploading ? "disabled" : ""}>${LIB.uploading ? "上传解析中…" : "上传并解析"}</button>
      </form></section>`;
  }

  h += `<div class="kbbar" style="margin:6px 0 14px"><span class="sub">分类</span>${LIB_KINDS.map(([k, label]) => {
    const cnt = k ? all.filter(r => r.kind === k).length : all.length;
    return `<button class="fchip ${LIB.kind === k ? "on" : ""}" data-libkind="${esc(k)}">${esc(label)}${cnt ? ` ${cnt}` : ""}</button>`;
  }).join("")}</div>`;

  if (!filtered.length){
    h += `<div class="card sec empty">${all.length ? "当前分类下没有资料" : "资料库还是空的。上方上传 .zip / .xlsx / .gmt / .pdf 等文件即可开始整理，或运行 <code>python -m bioflow library add …</code>。"}</div>`;
  } else {
    h += `<div class="mgrid">${filtered.map(r => {
      const gs = r.genesets || {};
      const sets = gs.sets || [];
      const pills = sets.slice(0, 5).map(s => `<span class="lib-pill">${esc(s.name)} (${Number(s.n_genes || 0)})</span>`).join("")
        + (sets.length > 5 ? `<span class="lib-pill">+${sets.length - 5}</span>` : "");
      return `<a class="card mtile" href="#/lib/${esc(encodeURIComponent(r.id))}">
        <div class="row" style="gap:6px;flex-wrap:wrap">${libKindBadge(r.kind)}${r.organism ? `<span class="chip" style="font-style:italic">${esc(r.organism)}</span>` : ""}${gs.n_sets ? `<span class="chip">${Number(gs.n_sets)} 基因集 · ${Number(gs.n_unique_genes || 0)} 基因</span>` : ""}</div>
        <h3>${esc(r.title || r.id)}</h3><div class="idl">${esc(r.id)}</div>
        <p>${esc(r.description || "暂无说明")}</p>
        ${pills ? `<div class="lib-pills">${pills}</div>` : ""}
        <div class="meta" style="margin-top:auto"><span><b>${Number(r.n_files || 0)}</b> 文件 · ${fsize(Number(r.total_bytes || 0))}</span><span style="margin-left:auto">${esc(r.updated || "")}</span></div>
      </a>`;
    }).join("")}</div>`;
  }
  $("#app").innerHTML = h;
}

async function libDetailPage(id){
  $("#crumb").innerHTML = `/ <a href="#/lib">资料库</a> / ${esc(id)}`;
  document.title = `${id} · 资料库 · BioFlow`;
  if (STATIC){
    $("#app").innerHTML = `<section class="phead"><a class="back" href="#/lib">← 资料库</a><h1 style="margin-top:12px">${esc(id)}</h1></section>
      <div class="card sec empty">只读快照不包含资料库详情，请用 <code>python -m bioflow notebook</code> 打开。</div>`;
    return;
  }
  if (!LIB.item[id]){
    $("#app").innerHTML = `<section class="phead"><a class="back" href="#/lib">← 资料库</a><h1 style="margin-top:12px">加载中…</h1></section>`;
    try{
      const resp = await fetch(`/api/library/item?id=${encodeURIComponent(id)}`);
      const j = await resp.json();
      if (!resp.ok) throw new Error(j.error || resp.status);
      LIB.item[id] = j;
    }catch(e){
      const nowRt = libRoute();
      if (!/^#\/lib/.test(location.hash) || nowRt.id !== id) return;
      $("#app").innerHTML = `<section class="phead"><a class="back" href="#/lib">← 资料库</a><h1 style="margin-top:12px">${esc(id)}</h1></section>
        <div class="card sec empty">没有找到该资料（${esc(String(e.message || e))}）。</div>`;
      return;
    }
    const nowRt = libRoute();
    if (!/^#\/lib/.test(location.hash) || nowRt.id !== id) return;
  }
  const r = LIB.item[id];
  document.title = `${r.title || r.id} · 资料库`;
  const readonly = !!(STATIC || (S && S.readonly));
  const gs = r.genesets || {};
  const sets = gs.sets || [];
  const files = r.files || [];
  const usage = r.usage || {};

  let h = `<section class="phead"><div style="flex:1;min-width:300px">
    <a class="back" href="#/lib">← 资料库</a>
    <div class="eyebrow" style="margin-top:14px">资料库 · ${esc(r.id)}</div>
    <h1>${esc(r.title || r.id)}</h1>
    <div class="links" style="margin-bottom:10px">
      ${libKindBadge(r.kind)}
      ${r.organism ? `<span class="chip" style="font-style:italic">${esc(r.organism)}</span>` : ""}
      ${(r.tags || []).map(t => `<span class="chip">${esc(t)}</span>`).join("")}
    </div>
    <div class="meta">
      ${r.source ? `<span>来源 <b>${esc(r.source)}</b></span>` : ""}
      <span><b>${Number(r.n_files || files.length || 0)}</b> 文件 · ${fsize(Number(r.total_bytes || 0))}</span>
      ${gs.n_sets ? `<span><b>${Number(gs.n_sets)}</b> 基因集 · <b>${Number(gs.n_unique_genes || 0)}</b> 去重基因</span>` : ""}
      ${r.updated ? `<span>更新 <b>${esc(r.updated)}</b></span>` : ""}
    </div>
    ${r.description ? `<p class="sub" style="margin:10px 0 0;font-size:13.5px;max-width:780px">${esc(r.description)}</p>` : ""}
    <div class="ractions">
      ${r.has_gmt ? `<a class="btn sm" href="/api/library/gmt?id=${esc(encodeURIComponent(r.id))}" download="${esc(r.id)}.gmt">下载 GMT</a>` : ""}
      ${!readonly ? `<button class="btn sm ghost" data-lib-edit="${esc(r.id)}">${LIB.editing === r.id ? "取消编辑" : "编辑说明"}</button>
        <button class="btn sm ghost" id="libAppendToggle">${LIB.appendOpen ? "收起补充上传" : "补充上传文件"}</button>
        <button class="stopbtn" style="margin-top:0" data-lib-del="${esc(r.id)}">删除资料</button>` : ""}
    </div>
  </div></section>`;

  if (!readonly && LIB.editing === r.id){
    h += `<form id="libEditForm" class="card sec" data-id="${esc(r.id)}">
      <div class="hd"><h2>编辑元数据与 README.md</h2></div>
      <div class="libform" style="margin-bottom:10px">
        <label>标题<input type="text" id="libEdTitle" value="${esc(r.title || "")}" required></label>
        <label>分类<select id="libEdKind">${LIB_KINDS.filter(([k])=>k).map(([k,v])=>`<option value="${esc(k)}" ${r.kind===k?"selected":""}>${esc(v)}</option>`).join("")}</select></label>
        <label>物种<input type="text" id="libEdOrg" value="${esc(r.organism || "")}"></label>
        <label>标签（逗号分隔）<input type="text" id="libEdTags" value="${esc((r.tags || []).join(", "))}"></label>
      </div>
      <div class="libform" style="grid-template-columns:1fr;margin-bottom:10px">
        <label>简介<textarea id="libEdDesc" rows="2">${esc(r.description || "")}</textarea></label>
        <label>README.md（Markdown）<textarea id="libEdReadme" rows="12" style="font-family:ui-monospace,Menlo,monospace">${esc(r.readme || "")}</textarea></label>
      </div>
      <div class="row" style="gap:8px">
        <button class="btn" id="libEdSave" type="submit" style="height:34px">保存修改</button>
        <button class="btn ghost" type="button" data-lib-edit="${esc(r.id)}" style="height:34px">取消</button>
      </div>
    </form>`;
  }

  if (!readonly && LIB.appendOpen){
    h += `<form id="libAppendForm" class="card sec" data-id="${esc(r.id)}">
      <div class="hd"><h2>补充上传文件 <small>追加到 files/ 并重新扫描基因集</small></h2></div>
      <div class="libform">
        <label>选择文件（支持单文件或 .zip）*<input type="file" id="libAppFile" accept=".zip,.xlsx,.gmt,.csv,.tsv,.pdf,.md,.txt,.docx" required></label>
        <label>子目录（可选）<input type="text" id="libAppSubdir" placeholder="如 supplements"></label>
        <button class="btn" id="libAppBtn" type="submit" style="height:36px" ${LIB.uploading ? "disabled" : ""}>${LIB.uploading ? "上传解析中…" : "补充上传"}</button>
      </div>
    </form>`;
  }

  if (gs.n_sets){
    const usageBlocks = [
      ["plan.yaml", usage.plan_yaml],
      ["GSEA 卡片调用", usage.gsea],
      ["Python 读取", usage.python],
    ].filter(([, v]) => v);
    h += `<section class="card sec">
      <div class="hd"><h2>基因集 <small>${Number(gs.n_sets)} 个集合 · ${Number(gs.n_unique_genes || 0)} 个去重基因 · ${Number(gs.total_entries || 0)} 条目${gs.source_file ? ` · 解析自 ${esc(gs.source_file)}` : ""}</small></h2></div>
      ${usageBlocks.length ? `<details class="lib-usage" data-lib-usage="${esc(r.id)}" ${LIB.usageOpen[r.id] ? "open" : ""} style="margin-bottom:14px">
        <summary style="cursor:pointer;font-size:13px;color:var(--ink);font-weight:600">在分析中直接使用</summary>
        <div style="margin-top:10px;display:grid;gap:10px">
          ${usageBlocks.map(([lbl, code]) => `<div>
            <div class="row" style="justify-content:space-between;margin-bottom:4px">
              <span class="sub xs">${esc(lbl)}</span>
              <button class="mini" type="button" data-lib-copycode="${esc(code)}">复制</button>
            </div>
            <div class="code" style="max-height:none">${hl(code)}</div>
          </div>`).join("")}
          ${usage.single_set ? `<div class="sub xs">指定单个基因集：<code>${esc(usage.single_set)}</code></div>` : ""}
        </div>
      </details>` : ""}
      <div class="hscroll"><table class="ptab"><thead><tr><th>基因集名称</th><th style="white-space:nowrap">基因数</th><th>基因预览与操作</th></tr></thead><tbody>
        ${sets.map(s => {
          const sk = `${r.id}\0${s.name}`;
          const isExp = !!LIB.expanded[sk];
          const loaded = LIB.sets[sk];
          const pills = (s.preview || []).map(g => `<span class="lib-pill">${esc(g)}</span>`).join("");
          return `<tr>
            <td class="k">${esc(s.name)}</td>
            <td class="v" style="white-space:nowrap">${Number(s.n_genes || 0)}</td>
            <td>
              <div class="row" style="gap:6px;flex-wrap:wrap;align-items:center">
                ${pills ? `<div class="lib-pills" style="margin-top:0;flex:1">${pills}${Number(s.n_genes || 0) > (s.preview || []).length ? `<span class="lib-pill">…</span>` : ""}</div>` : ""}
                <button class="mini" type="button" data-lib-expand="${esc(s.name)}" data-lib-id="${esc(r.id)}">${isExp ? "收起" : "展开全部"}</button>
                <button class="mini" type="button" data-lib-copygenes="${esc(s.name)}" data-lib-id="${esc(r.id)}">复制基因</button>
              </div>
              ${isExp ? `<div class="lib-genes">${loaded ? loaded.map(esc).join(", ") : "加载中…"}</div>` : ""}
            </td>
          </tr>`;
        }).join("")}
      </tbody></table></div>
    </section>`;
  }

  h += `<section class="card sec"><div class="hd"><h2>说明文档 <small>README.md</small></h2></div>
    ${r.readme ? md(r.readme) : `<div class="empty">暂无 README.md</div>`}
  </section>`;

  h += `<section class="card sec"><div class="hd"><h2>文件清单 <small>${files.length} 个文件 · ${fsize(Number(r.total_bytes || 0))}</small></h2></div>
    ${files.length ? `<div class="hscroll"><table class="ptab"><thead><tr><th>路径</th><th>类型</th><th style="white-space:nowrap">大小</th><th>操作</th></tr></thead><tbody>
      ${files.map(f => {
        const canPreview = LIB_PREVIEW_RE.test(f.ext || "");
        const fUrl = `/api/library/file?id=${encodeURIComponent(r.id)}&path=${encodeURIComponent(f.path)}`;
        return `<tr>
          <td class="k">${esc(f.path)}</td>
          <td><span class="chip">${esc(LIB_ROLE_ZH[f.role] || f.role || "文件")}</span></td>
          <td class="v" style="white-space:nowrap">${fsize(Number(f.bytes || 0))}</td>
          <td style="white-space:nowrap">
            ${canPreview ? `<a class="btn sm ghost" href="${esc(fUrl)}&inline=1" target="_blank" rel="noopener noreferrer">在线预览</a> ` : ""}
            <a class="btn sm ghost" href="${esc(fUrl)}" download>下载</a>
          </td>
        </tr>`;
      }).join("")}
    </tbody></table></div>` : `<div class="empty">files/ 目录为空</div>`}
  </section>`;

  $("#app").innerHTML = h;
}

document.addEventListener("input", e => {
  if (e.target && e.target.id === "libSearchQ"){
    LIB.q = e.target.value;
    const clr = $("#libSearchClear"); if (clr) clr.style.display = LIB.q ? "" : "none";
    clearTimeout(libSearchTimer);
    libSearchTimer = setTimeout(runLibSearch, 180);
  }
});
document.addEventListener("keydown", e => {
  if (e.key === "Enter" && e.target && e.target.id === "libSearchQ"){
    e.preventDefault(); clearTimeout(libSearchTimer); runLibSearch();
  }
});
document.addEventListener("toggle", e => {
  const d = e.target;
  if (d && d.matches && d.matches("details[data-lib-usage]")){
    LIB.usageOpen[d.dataset.libUsage] = d.open;
  }
}, true);
document.addEventListener("click", async e => {
  const k = e.target.closest("[data-libkind]");
  if (k){ LIB.kind = k.dataset.libkind; render(); return; }
  if (e.target && e.target.id === "libSearchClear"){
    LIB.q = ""; LIB.hits = []; LIB.searching = false; LIB.searchReq++;
    const inp = $("#libSearchQ"); if (inp){ inp.value = ""; inp.focus(); }
    e.target.style.display = "none";
    const box = $("#libSearchResults"); if (box) box.innerHTML = libSearchResultsHtml();
    return;
  }
  const ed = e.target.closest("[data-lib-edit]");
  if (ed){
    if (STATIC || (S && S.readonly)){ toast("只读模式，不能修改"); return; }
    const id = ed.dataset.libEdit;
    LIB.editing = (LIB.editing === id) ? null : id;
    if (LIB.editing) LIB.appendOpen = false;
    render(); return;
  }
  if (e.target && e.target.id === "libAppendToggle"){
    if (STATIC || (S && S.readonly)){ toast("只读模式，不能修改"); return; }
    LIB.appendOpen = !LIB.appendOpen;
    if (LIB.appendOpen) LIB.editing = null;
    render(); return;
  }
  const del = e.target.closest("[data-lib-del]");
  if (del){
    if (STATIC || (S && S.readonly)){ toast("只读模式，不能删除"); return; }
    const id = del.dataset.libDel;
    const title = (LIB.item[id] && LIB.item[id].title) || id;
    if (!confirm(`确定删除资料「${title}」（${id}）？\n将永久移除其全部文件与索引，不可恢复。`)) return;
    del.disabled = true;
    try{
      const resp = await fetch("/api/library/delete", {
        method: "POST",
        headers: {"Content-Type": "application/json"},
        body: JSON.stringify({id}),
      });
      const j = await resp.json();
      if (!resp.ok || !j.ok){ toast("删除失败：" + (j.error || resp.status)); return; }
      delete LIB.item[id];
      LIB.list = j.resources || null;
      LIB.editing = null; LIB.appendOpen = false;
      toast("已删除资料");
      if (LIB.q) runLibSearch();
      location.hash = "#/lib";
    }catch(err){
      toast("删除失败：" + (err.message || "网络错误"));
    }finally{
      del.disabled = false;
    }
    return;
  }
  const exp = e.target.closest("[data-lib-expand]");
  if (exp){
    const id = exp.dataset.libId, sname = exp.dataset.libExpand, sk = `${id}\0${sname}`;
    if (LIB.expanded[sk]){ LIB.expanded[sk] = false; render(); return; }
    LIB.expanded[sk] = true;
    if (!LIB.sets[sk]){
      exp.disabled = true; exp.textContent = "加载中…";
      try{
        const resp = await fetch(`/api/library/geneset?id=${encodeURIComponent(id)}&set=${encodeURIComponent(sname)}`);
        const j = await resp.json();
        if (!resp.ok) throw new Error(j.error || resp.status);
        LIB.sets[sk] = j.genes || [];
      }catch(err){
        LIB.expanded[sk] = false;
        toast("加载基因集失败：" + (err.message || err));
      }finally{
        exp.disabled = false;
      }
    }
    render(); return;
  }
  const cp = e.target.closest("[data-lib-copygenes]");
  if (cp){
    const id = cp.dataset.libId, sname = cp.dataset.libCopygenes, sk = `${id}\0${sname}`;
    let genes = LIB.sets[sk];
    if (!genes){
      cp.disabled = true;
      try{
        const resp = await fetch(`/api/library/geneset?id=${encodeURIComponent(id)}&set=${encodeURIComponent(sname)}`);
        const j = await resp.json();
        if (!resp.ok) throw new Error(j.error || resp.status);
        genes = LIB.sets[sk] = j.genes || [];
      }catch(err){
        toast("获取基因失败：" + (err.message || err));
        cp.disabled = false; return;
      }
      cp.disabled = false;
    }
    try{ await navigator.clipboard.writeText(genes.join("\n")); toast(`已复制 ${genes.length} 个基因`); }
    catch(_){ toast("复制失败，请展开后手动复制"); }
    return;
  }
  const cpc = e.target.closest("[data-lib-copycode]");
  if (cpc){
    try{ await navigator.clipboard.writeText(cpc.dataset.libCopycode); toast("已复制"); }
    catch(_){ toast("复制失败，请手动选中"); }
  }
});
document.addEventListener("submit", async e => {
  if (e.target && e.target.id === "libUploadForm"){
    e.preventDefault();
    if (STATIC || (S && S.readonly)){ toast("只读模式，不能上传"); return; }
    const file = ($("#libUpFile") || {}).files && $("#libUpFile").files[0];
    if (!file){ toast("请先选择要上传的文件"); return; }
    const params = new URLSearchParams({filename: file.name});
    const title = ($("#libUpTitle") || {}).value?.trim(); if (title) params.set("title", title);
    const kind = ($("#libUpKind") || {}).value?.trim(); if (kind) params.set("kind", kind);
    const org = ($("#libUpOrg") || {}).value?.trim(); if (org) params.set("organism", org);
    const tags = ($("#libUpTags") || {}).value?.trim(); if (tags) params.set("tags", tags);
    const desc = ($("#libUpDesc") || {}).value?.trim(); if (desc) params.set("description", desc);
    if (($("#libUpOverwrite") || {}).checked) params.set("overwrite", "1");
    const btn = $("#libUpBtn");
    LIB.uploading = true;
    if (btn){ btn.disabled = true; btn.textContent = "上传解析中…"; }
    try{
      const resp = await fetch(`/api/library/upload?${params.toString()}`, {
        method: "POST",
        headers: {"Content-Type": "application/octet-stream"},
        body: file,
      });
      const j = await resp.json();
      if (!resp.ok || !j.ok){ toast("上传失败：" + (j.error || resp.status)); return; }
      LIB.list = j.resources || LIB.list;
      if (j.resource && j.resource.id) delete LIB.item[j.resource.id];
      toast("上传并解析成功");
      if (LIB.q) runLibSearch();
      if (j.resource && j.resource.id) location.hash = `#/lib/${encodeURIComponent(j.resource.id)}`;
      else render();
    }catch(err){
      toast("上传失败：" + (err.message || "网络错误"));
    }finally{
      LIB.uploading = false;
      if (btn){ btn.disabled = false; btn.textContent = "上传并解析"; }
    }
    return;
  }
  if (e.target && e.target.id === "libEditForm"){
    e.preventDefault();
    if (STATIC || (S && S.readonly)){ toast("只读模式，不能修改"); return; }
    const id = e.target.dataset.id;
    const btn = $("#libEdSave");
    if (btn){ btn.disabled = true; btn.textContent = "保存中…"; }
    try{
      const resp = await fetch("/api/library/update", {
        method: "POST",
        headers: {"Content-Type": "application/json"},
        body: JSON.stringify({
          id,
          title: ($("#libEdTitle") || {}).value?.trim() || id,
          kind: ($("#libEdKind") || {}).value || "other",
          organism: ($("#libEdOrg") || {}).value?.trim() || "",
          tags: ($("#libEdTags") || {}).value || "",
          description: ($("#libEdDesc") || {}).value ?? "",
          readme: ($("#libEdReadme") || {}).value ?? "",
        }),
      });
      const j = await resp.json();
      if (!resp.ok || !j.ok){ toast("保存失败：" + (j.error || resp.status)); return; }
      if (j.resource) LIB.item[id] = j.resource;
      LIB.list = j.resources || LIB.list;
      LIB.editing = null;
      toast("已保存资料说明");
      if (LIB.q) runLibSearch();
      render();
    }catch(err){
      toast("保存失败：" + (err.message || "网络错误"));
    }finally{
      if (btn){ btn.disabled = false; btn.textContent = "保存修改"; }
    }
    return;
  }
  if (e.target && e.target.id === "libAppendForm"){
    e.preventDefault();
    if (STATIC || (S && S.readonly)){ toast("只读模式，不能上传"); return; }
    const id = e.target.dataset.id;
    const file = ($("#libAppFile") || {}).files && $("#libAppFile").files[0];
    if (!file){ toast("请先选择要补充上传的文件"); return; }
    const params = new URLSearchParams({id, filename: file.name, append: "1"});
    const subdir = ($("#libAppSubdir") || {}).value?.trim();
    if (subdir) params.set("subdir", subdir);
    const btn = $("#libAppBtn");
    LIB.uploading = true;
    if (btn){ btn.disabled = true; btn.textContent = "上传解析中…"; }
    try{
      const resp = await fetch(`/api/library/upload?${params.toString()}`, {
        method: "POST",
        headers: {"Content-Type": "application/octet-stream"},
        body: file,
      });
      const j = await resp.json();
      if (!resp.ok || !j.ok){ toast("补充上传失败：" + (j.error || resp.status)); return; }
      delete LIB.item[id];
      for (const key of Object.keys(LIB.sets)){ if (key.startsWith(id + "\0")) delete LIB.sets[key]; }
      for (const key of Object.keys(LIB.expanded)){ if (key.startsWith(id + "\0")) delete LIB.expanded[key]; }
      LIB.list = j.resources || LIB.list;
      LIB.appendOpen = false;
      toast("文件已补充并重新解析");
      if (LIB.q) runLibSearch();
      render();
    }catch(err){
      toast("补充上传失败：" + (err.message || "网络错误"));
    }finally{
      LIB.uploading = false;
      if (btn){ btn.disabled = false; btn.textContent = "补充上传"; }
    }
  }
});
