/* ---------------- paper: draft, comments, revisions ---------------- */
let PV = {key:"", v:null, cmp:null, sel:null, edit:null, closed:false}, PAPER = null;
function paperCard(p){
  const P = p.paper;
  if (!P) return `<section class="card sec"><div class="hd"><h2>论文 <small>paper/ · 分析完成后由报告起草</small></h2></div>
    <div class="row" style="justify-content:space-between"><span class="sub">${p.has_report?"报告已有，可以起草论文初稿；之后在页面上批注，让 AI 按批注改。":"先跑完分析并生成报告（bioflow run --report），再起草论文。"}</span>
    <a class="btn" style="height:34px;display:inline-flex;align-items:center;text-decoration:none" href="#/p/${encodeURIComponent(p.name)}/paper">打开论文</a></div></section>`;
  return `<section class="card sec"><div class="hd"><h2>论文 <small>paper/ · v${String(P.current).padStart(3,"0")} · 共 ${P.n_versions} 版</small></h2></div>
    <div class="row" style="justify-content:space-between;flex-wrap:wrap"><div><b style="font:600 16px var(--serif)">${esc(P.title)}</b>
      <div class="sub" style="margin-top:4px">${P.open?`<span style="color:var(--accent)">${P.open} 条批注待处理</span>`:"批注都已处理"} · 已处理 ${P.closed} 条 · 最新一版 ${esc((P.last.at||"").slice(5,16))} 由 ${P.last.by==="user"?"你":esc(P.last.by)} 保存${P.request?` · <b style="color:var(--accent)">已请 AI 按批注修改</b>`:""}</div></div>
    <a class="btn" style="height:34px;display:inline-flex;align-items:center;text-decoration:none" href="#/p/${encodeURIComponent(p.name)}/paper">打开论文、批注</a></div></section>`;
}
async function paperFetch(p){
  const q = new URLSearchParams({project:p.name}); if (PV.v) q.set("v", PV.v); if (PV.cmp) q.set("compare", PV.cmp);
  PAPER = await (await fetch("/api/paper?" + q)).json();
}
async function paperPost(p, act, body){
  if (STATIC || (S && S.readonly)){ toast("只读模式，不能修改"); return false; }
  const r = await fetch("/api/paper/" + act, {method:"POST", headers:{"Content-Type":"application/json"}, body:JSON.stringify({project:p.name, ...body})});
  const j = await r.json(); if (!r.ok){ toast("没保存：" + (j.error||r.status)); return false; }
  PAPER = j; PV.v = null; return true;
}
const V3 = v => "v" + String(v).padStart(3, "0");
const ST = {verified:"已核实", unchecked:"未核实", mismatch:"信息不符", not_found:"查无此文", missing:"不在文献库"};
function citeHtml(h, refsObj = PAPER && PAPER.refs){
  const R = (refsObj && refsObj.cited) || [], by = {}; R.forEach(r => by[r.key] = r);
  const rep = s => s.replace(/\[(@[^\[\]]+?)\]/g, (m, g) => {
    const ks = [...g.matchAll(/@([A-Za-z0-9_:\-.]+[A-Za-z0-9_])/g)].map(x => x[1]); if (!ks.length) return m;
    const rs = ks.map(k => by[k]).filter(Boolean), bad = rs.some(r => r.status !== "verified") || rs.length < ks.length;
    const tip = ks.map(k => by[k] ? `[${by[k].n}] ${by[k].text}` : `@${k}`).join("\n");
    return `<span class="cite ${bad?"bad":""}" title="${esc(tip)}">[${ks.map(k => by[k] ? by[k].n : "?").join(",")}]</span>`; });
  let out = "", i = 0, m;
  const tagRe = /<code\b[^>]*>[\s\S]*?<\/code>|<div\b[^>]*\bclass="[^"]*\bcode\b[^"]*"[^>]*>|<[^>]+>/gi;
  while ((m = tagRe.exec(h))){
    out += rep(h.slice(i, m.index));
    if (/^<div\b[^>]*\bclass="[^"]*\bcode\b/i.test(m[0])){
      let depth = 1, pos = tagRe.lastIndex, dm;
      const divRe = /<\/?div\b[^>]*>/gi; divRe.lastIndex = pos;
      while ((dm = divRe.exec(h))){
        depth += /^<\//.test(dm[0]) ? -1 : 1;
        pos = divRe.lastIndex;
        if (depth === 0) break;
      }
      out += h.slice(m.index, pos);
      tagRe.lastIndex = pos;
    } else {
      out += m[0];
    }
    i = tagRe.lastIndex;
  }
  return out + rep(h.slice(i));
}
function supportChip(r){
  const s = r.support || {}, n = Object.values(s).reduce((a,b)=>a+b,0);
  if (s.no) return `<span class="st no">${s.no} 处不支持</span>`;
  if (s.partial) return `<span class="st judge">${s.partial} 处部分支持</span>`;
  if (s.unjudged) return `<span class="st judge" title="AI 还没读摘要判断这篇是否支持引用它的句子">${s.unjudged}/${n} 处待判断</span>`;
  return n ? `<span class="st verified">支持原句</span>` : "";
}
function refListHtml(refsObj = PAPER && PAPER.refs){
  const R = (refsObj && refsObj.cited) || [];
  if (!R.length) return `<div class="agent">参考文献按正文里的 [@key] 引用自动编号。还没有引用：选中一句话点“＋ 引用”。</div>`;
  return `<ol class="reflist">${R.map(r => `<li>${esc(r.text.replace(/ UNVERIFIED.*$/,""))}<span class="st ${esc(r.status)}" title="${esc(r.notes||"")}">${esc(ST[r.status]||r.status)}</span>${supportChip(r)}</li>`).join("")}</ol>`;
}
function paraHtml(p, t, marks){
  const ag = t.match(/^<!-- AGENT: ([\s\S]*?) -->$/);
  if (ag) return `<div class="agent">待 AI 补写：${esc(ag[1])}</div>`;
  const img = t.match(/^!\[([^\]]*)\]\(([^)]+)\)$/);
  if (img){ const f = img[2].split("/").pop(); return `<img class="pfig" alt="${esc(img[1])}" src="/fig/${encodeURIComponent(p.name)}/${encodeURIComponent(f)}">`; }
  if (/^<!-- refs:/.test(t)) return refListHtml();
  let h = md(replaceAgent(t));
  for (const q of marks){ const e = esc(q); if (e && h.includes(e)) h = h.replace(e, `<mark>${e}</mark>`); }
  return citeHtml(h);
}
async function paperPage(p){
  const key = p.name;
  if (PV.key !== key){ PV = {key, v:null, cmp:null, sel:null, edit:null, cite:null, closed:false}; PAPER = null; }
  $("#crumb").innerHTML = `/ <a href="#/">全部项目</a> / <a href="#/g/${encodeURIComponent(p.program)}">${esc(p.program)}</a> / <a href="#/p/${encodeURIComponent(p.name)}">${esc(p.kind==="main"?"主课题":p.folder)}</a> / 论文`;
  if (STATIC){ $("#app").innerHTML = `<div class="card sec empty">只读快照没有论文页，请用 python -m bioflow notebook 打开。</div>`; return; }
  if (!PAPER) $("#app").innerHTML = `<section class="phead"><h1>加载中…</h1></section>`;
  await paperFetch(p);
  const back = `<a class="back" href="#/p/${encodeURIComponent(p.name)}">← ${esc(p.topic)}</a>`;
  if (!PAPER.exists){
    $("#app").innerHTML = `<section class="phead"><div>${back}<h1 style="margin-top:12px">论文</h1></div></section>
      <section class="card sec"><p>论文初稿从这个课题的报告起草：标题、摘要、引言、结果、讨论、方法、数据可用性、图注、参考文献。数据写不出的部分标成“待 AI 补写”，由 agent 补全；之后你在这里随时批注，再让 AI 按批注改，每一版都保留。</p>
      ${p.has_report?"":`<p class="sub">还没有 report/report.md，起草时会先自动生成报告草稿。</p>`}
      <button class="btn" style="height:36px" data-paper="draft">从报告起草论文</button></section>`;
    return;
  }
  const P = PAPER, M = P.meta, cur = P.v === M.current, paras = P.paragraphs;
  const C = P.comments, open = C.filter(c=>c.status==="open"), closed = C.filter(c=>c.status!=="open");
  const byPara = {}; open.forEach(c=>{ if (c.anchor!=null) (byPara[c.anchor] = byPara[c.anchor] || []).push(c); });
  let body;
  if (P.diff){
    body = P.diff.map(d => d.op==="=" ? `<div class="pp same">${paraHtml(p, d.text, [])}</div>`
      : d.op==="~" ? `<div class="pp chg"><p>${d.runs.map(([o,t])=>o==="="?esc(t):o==="-"?`<del>${esc(t)}</del>`:`<ins>${esc(t)}</ins>`).join("")}</p></div>`
      : `<div class="pp ${d.op==="-"?"gone":"added"}">${paraHtml(p, d.text, [])}</div>`).join("");
  } else body = paras.map((t, i) => {
    if (PV.edit === i && cur) return `<div class="pp editing" data-para="${i}"><textarea id="paraEdit" rows="${Math.min(18, Math.max(4, t.length/60|0))}">${esc(t)}</textarea>
      <div class="row" style="gap:8px;margin-top:6px"><button class="btn" style="height:30px" data-paper="savepara" data-i="${i}">保存为新一版</button><button class="btn ghost" style="height:30px" data-paper="canceledit">取消</button></div></div>`;
    const cs = byPara[i] || [];
    return `<div class="pp ${cs.length?"has":""}" data-para="${i}">${cs.length?`<span class="pin" data-cid="${cs[0].id}">${cs.length}</span>`:""}
      ${cur?`<span class="ptools"><button data-paper="cpara" data-i="${i}" title="批注整段">批注</button><button data-paper="edit" data-i="${i}" title="直接改这一段">改写</button><button data-paper="cite" data-i="${i}" title="在段末插入引用">引用</button></span>`:""}
      ${paraHtml(p, t, cs.map(c=>c.quote).filter(Boolean))}</div>`; }).join("");
  const vopts = M.versions.slice().reverse().map(v=>`<option value="${v.v}" ${v.v===P.v?"selected":""}>${V3(v.v)} · ${v.by==="user"?"你":esc(v.by)} · ${esc((v.at||"").slice(5,16))}</option>`).join("");
  const cmt = c => `<div class="cm ${c.status}" data-cid="${c.id}"><div class="row" style="gap:6px"><b>${c.id}</b><span class="sub">${esc((c.at||"").slice(5,16))} · 批在 ${V3(c.v)}</span>
      ${c.status==="open"?"":`<span class="chip">${c.status==="done"?"已处理":"不改"}${c.resolved_in?" · "+V3(c.resolved_in):""}</span>`}${c.anchor==null&&c.status==="open"?`<span class="chip" title="批注的原文在这一版里找不到了">原文已改</span>`:""}</div>
    ${c.quote?`<div class="q">“${esc(c.quote)}”</div>`:""}<div>${esc(c.text)}</div>
    ${c.reply?`<div class="reply"><b>AI：</b>${esc(c.reply)}</div>`:""}
    <div class="row" style="gap:6px;margin-top:6px">${c.status==="open"?`<button class="mini" data-cst="done" data-cid="${c.id}">标为已处理</button><button class="mini" data-cst="wontfix" data-cid="${c.id}">不改了</button>`:`<button class="mini" data-cst="open" data-cid="${c.id}">重新打开</button>`}</div></div>`;
  const lib = (P.refs && P.refs.entries) || [];
  const citeForm = PV.cite ? `<div class="card cform"><div class="sub" style="margin-bottom:6px">在第 ${PV.cite.para+1} 段${PV.cite.after?"这句后面":"末尾"}插入引用</div>
      ${PV.cite.after?`<div class="q">“${esc(PV.cite.after.slice(0,200))}”</div>`:""}
      <input id="citeIds" list="citeLib" placeholder="PMID、DOI，或文献库里的 key；多个用空格隔开">
      <datalist id="citeLib">${lib.map(e=>`<option value="${esc(e.key)}">${esc(((e.authors||[])[0]||"")+" "+e.year+" · "+(e.title||"").slice(0,80))}</option>`).join("")}</datalist>
      <div class="sub" style="font-size:12px;margin-top:6px">新的 PMID/DOI 会先到 PubMed 或 Crossref 查到原文再加进文献库，查不到就不插入。</div>
      <div class="row" style="gap:8px;margin-top:8px"><button class="btn" style="height:30px" data-paper="addcite">插入并存为新一版</button><button class="btn ghost" style="height:30px" data-paper="cancelcite">取消</button></div></div>` : "";
  const form = PV.sel ? `<div class="card cform"><div class="sub" style="margin-bottom:6px">批注第 ${PV.sel.para+1} 段${PV.sel.quote?"：":""}</div>
      ${PV.sel.quote?`<div class="q">“${esc(PV.sel.quote.slice(0,200))}”</div>`:""}
      <textarea id="cText" rows="3" placeholder="写下你的意见，例如：这里改成被动语态 / 补一句和某文献的比较 / 这个结论太强"></textarea>
      <div class="row" style="gap:8px;margin-top:8px"><button class="btn" style="height:30px" data-paper="addc">保存批注</button><button class="btn ghost" style="height:30px" data-paper="cancelc">取消</button></div></div>` : "";
  $("#app").innerHTML = `<section class="phead"><div style="flex:1;min-width:300px">${back}
      <div class="eyebrow" style="margin-top:12px">论文 · ${esc(p.topic)}</div><h1>${esc(P.title)}</h1>
      <div class="links"><span class="chip">当前 ${V3(M.current)} · 共 ${M.versions.length} 版</span><span class="chip" style="${open.length?"color:var(--accent)":""}">${open.length} 条批注待处理</span>
        ${P.agent_items?`<span class="chip">${P.agent_items} 处待 AI 补写</span>`:""}${M.request?`<span class="chip" style="background:var(--accent);color:#fff">已请 AI 按批注修改 · ${esc(M.request.at.slice(5,16))}</span>`:""}</div></div>
    <div class="row" style="gap:8px;flex-wrap:wrap"><select id="pVer" title="查看历史版本">${vopts}</select>
      <button class="btn ghost" style="height:34px" data-paper="cmp" ${P.v>1?"":"disabled"}>${PV.cmp?"退出对比":"对比上一版"}</button>
      <button class="btn" style="height:34px" data-paper="request" ${open.length&&cur?"":"disabled"}>让 AI 按批注修改</button></div></section>
    ${M.request?`<div class="card sec" style="padding:12px 18px;margin-bottom:16px;font-size:13px">已记下修改请求。对 Claude、Antigravity 等任意 agent 说“按批注改论文 ${esc(p.name)}”即可（规程见 skills/paper.md，它会运行 <code>python -m bioflow paper comments ${esc(p.name)}</code>）。改好的新版本会自动出现在这里，每条批注会标为已处理并附上 AI 的说明。</div>`:""}
    ${!cur?`<div class="card sec" style="padding:10px 18px;margin-bottom:16px;font-size:13px">正在看历史版本 ${V3(P.v)}${PV.cmp?`（与 ${V3(P.compare)} 对比）`:""}，只能看不能批注。<a href="#" data-paper="latest">回到最新版</a></div>`:PV.cmp?`<div class="card sec" style="padding:10px 18px;margin-bottom:16px;font-size:13px">${V3(P.compare)} → ${V3(P.v)} 的改动：<del>删掉的</del> · <ins>新加的</ins></div>`:""}
    <div class="paper"><article class="card ms" id="ms">${body}</article>
      <aside class="pside">${citeForm}${form}
        <section class="card sec"><div class="hd"><h2>批注 <small>${cur?"选中正文里的文字即可批注":""}</small></h2></div>
          ${open.length?open.sort((a,b)=>(a.anchor??1e9)-(b.anchor??1e9)).map(cmt).join(""):`<div class="empty">没有待处理的批注</div>`}
          ${closed.length?`<div class="fold" data-paper="closed">${PV.closed?"▾":"▸"} 已处理 ${closed.length} 条</div>${PV.closed?closed.map(cmt).join(""):""}`:""}</section>
        <section class="card sec"><div class="hd"><h2>参考文献 <small>文献库 ${(P.refs&&P.refs.n)||0} 篇</small></h2></div>
          ${refListHtml()}
          <div class="row" style="gap:8px;margin-top:8px">${((P.refs&&P.refs.cited)||[]).some(r=>r.status==="unchecked")?`<button class="mini" data-paper="verify">到 PubMed/Crossref 核对未核实的</button>`:""}</div>
          <div class="sub" style="font-size:12px;margin-top:8px">导出 BibTeX/RIS（可导入 Zotero）：<code>python -m bioflow refs export ${esc(p.name)} --cited --to bib</code></div></section>
        <section class="card sec"><div class="hd"><h2>版本历史</h2></div><ul class="ed">${M.versions.slice().reverse().map(v=>`<li><div class="h"><a href="#" data-pv="${v.v}"><b>${V3(v.v)}</b></a><time>${esc((v.at||"").slice(5,16))}</time><span>${v.by==="user"?"你":esc(v.by)}</span></div>
          ${v.note?`<div class="w">${esc(v.note)}</div>`:""}${(v.addressed||[]).length?`<div class="w">处理了 ${v.addressed.map(esc).join("、")}</div>`:""}</li>`).join("")}</ul>
          <div class="sub" style="font-size:12px;margin-top:8px">导出 Word：<code>python -m bioflow paper export ${esc(p.name)}</code></div></section></aside></div>`;
  document.title = `论文 · ${p.topic}`;
  if (PV.edit != null){ const t = $("#paraEdit"); if (t) t.focus(); }
  if (PV.sel){ const t = $("#cText"); if (t) t.focus(); }
  if (PV.cite){ const t = $("#citeIds"); if (t) t.focus(); }
}
let selBtn = null;
document.addEventListener("mouseup", e => {
  if (!route().paper || e.target.closest(".pside,.ptools,.selbtn,textarea")) return;
  if (selBtn){ selBtn.remove(); selBtn = null; }
  const s = getSelection(), q = s.toString().trim(); if (!q || !PAPER || PAPER.v !== PAPER.meta.current || PV.cmp) return;
  const a = s.anchorNode && s.anchorNode.parentElement && s.anchorNode.parentElement.closest(".pp[data-para]");
  const b = s.focusNode && s.focusNode.parentElement && s.focusNode.parentElement.closest(".pp[data-para]");
  if (!a || a !== b) return toast("一次批注选在同一段里");
  const i = +a.dataset.para; if (!PAPER.paragraphs[i].includes(q)) return toast("选中的文字含格式，换一段纯文字再试");
  const r = s.getRangeAt(0).getBoundingClientRect();
  selBtn = document.createElement("button"); selBtn.className = "selbtn"; selBtn.textContent = "＋ 批注";
  selBtn.style.left = (r.right + scrollX - 40) + "px"; selBtn.style.top = (r.top + scrollY - 38) + "px";
  selBtn.onclick = e2 => { const c = e2.target.dataset.act === "cite"; if (c) PV.cite = {para:i, after:q}; else PV.sel = {para:i, quote:q};
    selBtn.remove(); selBtn = null; paperPage(current()); };
  selBtn.innerHTML = `<span data-act="comment">＋ 批注</span> · <span data-act="cite">＋ 引用</span>`;
  document.body.appendChild(selBtn);
});
document.addEventListener("change", e => { if (e.target.id === "pVer"){ const v = +e.target.value; PV.v = v === PAPER.meta.current ? null : v; PV.cmp = null; paperPage(current()); } });
document.addEventListener("click", async e => {
  if (!route().paper) return;
  const p = current(); if (!p) return;
  const pv = e.target.closest("[data-pv]"); if (pv){ e.preventDefault(); const v = +pv.dataset.pv; PV.v = v === PAPER.meta.current ? null : v; PV.cmp = null; return paperPage(p); }
  const pin = e.target.closest("[data-cid]:not(button)");
  if (pin && pin.closest(".pside")){ const c = PAPER.comments.find(x=>x.id===pin.dataset.cid);
    const el = c && c.anchor!=null && document.querySelector(`.pp[data-para="${c.anchor}"]`);
    if (el){ el.scrollIntoView({behavior:"smooth", block:"center"}); el.classList.add("flashp"); setTimeout(()=>el.classList.remove("flashp"), 1400); } }
  const cs = e.target.closest("[data-cst]");
  if (cs){ if (await paperPost(p, "comment/status", {id:cs.dataset.cid, status:cs.dataset.cst})) paperPage(p); return; }
  const b = e.target.closest("[data-paper]"); if (!b) return;
  const a = b.dataset.paper; e.preventDefault();
  if (a === "draft"){ b.disabled = true; b.textContent = "起草中…"; if (await paperPost(p, "draft", {})){ toast("初稿 v001 已生成"); paperPage(p); } else b.disabled = false; }
  else if (a === "cpara"){ PV.sel = {para:+b.dataset.i, quote:""}; paperPage(p); }
  else if (a === "cite"){ PV.cite = {para:+b.dataset.i, after:""}; paperPage(p); }
  else if (a === "cancelcite"){ PV.cite = null; paperPage(p); }
  else if (a === "addcite"){ const ids = $("#citeIds").value.trim(); if (!ids) return toast("填 PMID、DOI 或 key");
    b.disabled = true; b.textContent = "查找并插入…";
    if (await paperPost(p, "cite", {para:PV.cite.para, after:PV.cite.after, ids, expect:PAPER.paragraphs[PV.cite.para]})){ PV.cite = null; toast("引用已插入，存为新一版"); paperPage(p); }
    else { b.disabled = false; b.textContent = "插入并存为新一版"; } }
  else if (a === "verify"){ b.disabled = true; b.textContent = "核对中…"; if (await paperPost(p, "verify", {})){ toast("核对完成"); paperPage(p); } }
  else if (a === "cancelc"){ PV.sel = null; paperPage(p); }
  else if (a === "addc"){ const t = $("#cText").value.trim(); if (!t) return toast("先写批注");
    if (await paperPost(p, "comment", {para:PV.sel.para, quote:PV.sel.quote, text:t})){ PV.sel = null; toast("批注已保存"); paperPage(p); } }
  else if (a === "edit"){ PV.edit = +b.dataset.i; PV.sel = null; paperPage(p); }
  else if (a === "canceledit"){ PV.edit = null; paperPage(p); }
  else if (a === "savepara"){ const i = +b.dataset.i;
    if (await paperPost(p, "para", {para:i, expect:PAPER.paragraphs[i], text:$("#paraEdit").value})){ PV.edit = null; toast("已存为新一版"); paperPage(p); } }
  else if (a === "request"){ if (await paperPost(p, "request", {})){ toast("已记下，告诉 agent 按批注改论文"); paperPage(p); } }
  else if (a === "cmp"){ PV.cmp = PV.cmp ? null : Math.max(1, (PV.v || PAPER.meta.current) - 1); paperPage(p); }
  else if (a === "latest"){ PV.v = null; PV.cmp = null; paperPage(p); }
  else if (a === "closed"){ PV.closed = !PV.closed; paperPage(p); }
});
