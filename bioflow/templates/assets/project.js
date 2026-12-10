/* ---------------- overview: big projects ---------------- */
const byId = id => S.projects.find(p=>p.name===id);
const prog = name => (S.programs||[]).find(g=>g.name===name);
const tLabel = p => p.kind === "main" ? "主课题" : "小课题";
function overview(){
  $("#crumb").innerHTML = "";
  const G = (S.programs || []).slice().sort((a,b)=>String(b.updated||"").localeCompare(String(a.updated||"")));   // most recently changed first
  const nt = G.reduce((a,g)=>a+g.stats.n_topics,0), nd = G.reduce((a,g)=>a+g.stats.n_datasets,0), no = G.reduce((a,g)=>a+g.stats.todo_open,0);
  let h = `<section class="hero"><div class="eyebrow">Research Notebook</div>
    <h1>全部项目</h1><p>${G.length} 个大项目 · ${nt} 个课题 · ${nd} 个数据集 · ${no} 条待办未完成</p></section>`;
  h += colabPanel(null, "home");
  if (!G.length) return h + `<div class="card sec empty">还没有项目。运行 <code>python -m bioflow intake …</code> 新建，再用 <code>python -m bioflow topic new &lt;项目&gt; "小课题问题"</code> 派生小课题。</div>`;
  h += `<div class="grid">` + G.map(g => {
    const T = g.topics.map(byId).filter(Boolean);
    const lines = T.slice(0,5).map(t => `<div class="tline"><span title="${esc(t.topic)}">${t.kind==="topic"?"↳ ":"● "}${esc(t.topic)}</span>
      <div class="pbar" style="justify-content:flex-start">${t.stats.pct}%<span class="tb" style="width:40px"><i style="width:${t.stats.pct}%"></i></span></div></div>`).join("")
      + (T.length > 5 ? `<div class="sub">还有 ${T.length-5} 个课题…</div>` : "");
    return `<a class="card pcard" href="#/g/${encodeURIComponent(g.name)}">
      <div class="row" style="align-items:flex-start">
        <div style="flex:1;min-width:0"><h3>${esc(g.topic)}</h3>
          <div class="sub" style="margin-top:4px">${esc(g.name)} · 更新于 ${esc(g.updated)}</div></div>
        ${ring(g.stats.pct, 62, 6)}</div>
      <div class="tlist">${lines || `<div class="sub">还没有课题</div>`}</div>
      <div class="meta"><span><b>${g.stats.n_topics}</b> 课题</span><span><b>${g.stats.n_datasets}</b> 数据集</span>
        <span><b>${g.shared.length}</b> 份共用数据</span><span><b>${g.stats.todo_open}</b> 待办</span>
        ${g.stats.failed?`<span class="c-bad"><b style="color:inherit">${g.stats.failed}</b> 失败</span>`:""}
        ${g.stats.waiting?`<span class="c-acc"><b style="color:inherit">${g.stats.waiting}</b> 待决策</span>`:""}</div>
    </a>`;}).join("") + `</div>`;
  return h;
}

/* ---------------- big project page ---------------- */
function topicTree(T){  // derived topics sit under the topic they came from
  const ids = new Set(T.map(t=>t.name)), kids = {}, roots = [];
  T.forEach(t => { const f = (t.derived_from||{}).topic; (f && ids.has(f) && f !== t.name ? (kids[f] = kids[f]||[]) : roots).push(t); });
  const out = [], walk = (t, d) => { out.push([t, d]); (kids[t.name]||[]).forEach(k => walk(k, d+1)); };
  roots.forEach(t => walk(t, 0));
  return out;
}
function programPage(g){
  $("#crumb").innerHTML = `/ <a href="#/">全部项目</a> / ${esc(g.name)}`;
  const T = g.topics.map(byId).filter(Boolean), st = g.stats;
  let h = `<section class="phead"><div style="flex:1;min-width:280px"><div class="eyebrow">大项目 · 数据与台账</div>
    <h1>${esc(g.topic)}</h1><div class="pmeta">${[
      `<b>${st.steps_done}</b>/${st.steps_total} 步完成`,
      st.running?`<span class="c-acc">${st.running} 进行中</span>`:"", st.failed?`<span class="c-bad">${st.failed} 失败</span>`:"",
      `${st.n_topics} 个课题（${T.filter(t=>t.kind==="topic").length} 个小课题）`, `${st.n_datasets} 个数据集`, `${g.shared.length} 份共用数据`,
      g.created?`创建 ${esc(g.created.slice(0,10))}`:"", `<span title="项目目录">📁 ${esc(g.name)}</span>`].filter(Boolean).join(" · ")}</div></div>
    ${ring(st.pct, 64, 6)}</section>`;
  h += `<div data-tid="${esc(g.name)}">` + decisionPanel({decisions: g.decisions}) + `</div>`;
  h += STATIC ? "" : `<section class="card sec"><div class="hd"><h2>新建小课题 <small>从大项目方案或某个课题派生；处理好的数据从这里拿</small></h2></div>
    <form class="newtopic" id="newTopic" data-prog="${esc(g.name)}">
      <input id="ntQ" placeholder="新小课题的问题，例如：中性粒细胞 THBS1 通讯" autocomplete="off">
      <select id="ntFrom"><option value="">从大项目方案开始</option>${T.map(t=>`<option value="${esc(t.name)}">派生自：${esc(t.topic)}</option>`).join("")}</select>
      <input id="ntNote" placeholder="为什么做（可选）" autocomplete="off"><button class="btn">新建小课题</button></form></section>`;
  h += programMatrix(T);
  h += sharedSection(g);
  h += `<div data-tid="${esc(g.name)}">` + ledgerSection({datasets: g.datasets}) + decisionLog({decisions: g.decisions}) + `</div>`;
  h += editsSection(g, "修改记录（全部课题）");
  return h;
}
function cellTd(tid, id, r){
  if (!r) return `<td><div class="cell none"></div></td>`;
  const tip = `${r.label} · ${STEP_STATUS_ZH[r.status]}${r.method?"\n方法："+r.method:""}${r.updated?"\n更新："+r.updated:""}${r.note?"\n"+r.note:""}\n（点击看阈值、说明和代码；按住 Option 点击可直接改状态）`;
  return `<td><div class="cell s-${r.status}" title="${esc(tip)}" data-tid="${esc(tid)}" data-ds="${esc(id)}" data-step="${r.step}" data-st="${r.status}">${ICON[r.status]||""}</div></td>`;
}
/* matrix columns: steps some dataset actually does, in pipeline order; steps every dataset skips are hidden */
function usedSteps(lists){ return S.steps.filter(([k]) => lists.some(rows => rows.some(r => r.step === k && r.status !== "skip"))); }
function hiddenNote(lists, used){
  const n = S.steps.filter(([k]) => !used.some(([u]) => u === k) && lists.some(rows => rows.some(r => r.step === k))).length;
  return n ? `${n} 个都不做的步骤已隐藏 · ` : "";
}
const stepTh = ([k,l]) => `<th title="${esc(k.slice(0,2))} · ${esc(l)}">${esc(SHORT[k]||l)}</th>`;
function programMatrix(T){
  const ent = T.flatMap(t => Object.entries(t.progress.datasets).map(([id, rows], i) => ({t, id, rows, first: i===0})));
  if (!ent.length) return `<section class="card sec"><div class="hd"><h2>进度 <small>按课题分行</small></h2></div><div class="empty">课题还没有登记分析步骤</div></section>`;
  const used = usedSteps(ent.map(e => e.rows)), hid = hiddenNote(ent.map(e => e.rows), used);
  return `<section class="card sec"><div class="hd"><h2>进度 <small>按课题分行 · 每行一个数据集</small></h2></div><div class="hscroll"><table class="mx"><thead><tr><th class="n" style="width:220px">课题 / 数据集</th>
    ${used.map(stepTh).join("")}<th class="p">完成度</th></tr></thead><tbody>
    ${ent.map(({t, id, rows, first}) => { const by = Object.fromEntries(rows.map(r=>[r.step, r]));
      const act = rows.filter(r=>r.status!=="skip"), d = act.filter(r=>r.status==="done").length, pct = act.length?Math.round(100*d/act.length):0;
      return `<tr class="${first?"tfirst":""}"><td class="n" title="${esc(t.topic)} · ${esc(id)}">${first?`<a href="#/p/${encodeURIComponent(t.name)}">${t.kind==="topic"?"↳ ":""}${esc(t.topic)}</a>`:`<span style="opacity:0">·</span>`}<small>${esc(id)}</small></td>
        ${used.map(([k])=>cellTd(t.name, id, by[k])).join("")}
        <td><div class="pbar">${d}/${act.length}<span><i style="width:${pct}%"></i></span></div></td></tr>`;}).join("")}
    </tbody></table></div>
    <div class="legend">${["done","running","waiting","todo","failed","skip"].map(s=>`<span><i class="cell s-${s}" style="display:inline-block;height:11px;width:11px;border-radius:3px;cursor:default"></i>${STEP_STATUS_ZH[s]}</span>`).join("")}<span style="margin-left:auto">${hid}备注里写“复用共用数据”的步骤没有重算</span></div></section>`;
}
function sharedSection(g){
  const M = g.shared||[];
  const body = !M.length ? `<div class="empty">还没有共用数据。任一课题跑完质控到注释，就会存一份在 <code>data/processed/</code>，设置相同的课题直接拿来用。</div>` :
    `<div class="hscroll"><table class="tbl"><thead><tr><th>数据集</th><th>版本</th><th>规模</th><th>包含的步骤</th><th>谁算的</th><th>谁在用</th><th>时间</th></tr></thead><tbody>
    ${M.map(m=>`<tr><td><b>${esc(m.dataset)}</b></td><td><code>${esc(m.stage)}_${esc(m.sig)}</code>${m.size_mb!=null?`<div class="ttl">${m.size_mb} MB</div>`:""}</td>
      <td style="font-variant-numeric:tabular-nums;white-space:nowrap">${(m.n_obs||0).toLocaleString()} × ${(m.n_vars||0).toLocaleString()}</td>
      <td class="ttl" style="font-size:12px">${esc((m.steps||[]).join(" · "))}</td>
      <td>${esc((byId(m.producer)||{}).topic||m.producer)}</td><td class="ttl" style="font-size:12px">${(m.used_by||[]).map(u=>esc((byId(u)||{}).topic||u)).join("、")}</td>
      <td class="sub" style="white-space:nowrap">${esc(m.last_used||m.time||"")}</td></tr>`).join("")}</tbody></table></div>
    <div class="sub note">同一数据集有几个版本，是因为有课题改了前面步骤的方法或参数；它只用自己的版本，不影响别的课题。</div>`;
  return `<section class="card sec"><div class="hd"><h2>共用数据 <small>data/processed · 质控到注释只算一次</small></h2></div>${body}</section>`;
}

/* ---------------- topic page: header, a pipeline timeline in the middle, a rail on the right ---------------- */
function project(p){
  const g = prog(p.program), f = p.derived_from, inh = (p.plan||{}).inherits, pl = p.plan||{};
  $("#crumb").innerHTML = `/ <a href="#/">全部项目</a> / <a href="#/g/${encodeURIComponent(p.program)}">${esc(p.program)}</a> / ${esc(p.kind==="main"?"主课题":p.folder)}`;
  const st = p.stats, dsCount = p.datasets.length, R = p.runs || [];
  const last = p.progress.log[0] ? p.progress.log[0].split(" · ")[0] : p.updated;
  const where = R[0] ? (R[0].colab ? `在 Colab ${accel(R[0].accelerator)} 运行` : `在本机 ${accel(R[0].accelerator)} 运行`) : "还没运行";
  const planSt = !pl.status ? (p.has_plan ? "有 plan.md" : "未建方案") : pl.status === "approved" ? "方案已确认" : `<span class="c-acc">方案草稿，待确认</span>`;
  const meta = [
    f ? `<span title="${esc(f.note||"")}">↳ 派生自 <a href="#/p/${encodeURIComponent(f.topic)}">${esc((byId(f.topic)||{}).topic||f.topic)}</a></span>` : "",
    inh ? `方案起点：${esc((byId(inh.from)||{}).topic||inh.from)}` : "",
    planSt, `<b>${st.steps_done}</b>/${st.steps_total} 步`,
    st.running ? `<span class="c-acc">${st.running} 进行中</span>` : "", st.failed ? `<span class="c-bad">${st.failed} 失败</span>` : "",
    `${st.n_datasets} 个数据集${dsCount>st.n_datasets?`（${dsCount-st.n_datasets} 排除）`:""}`, esc(where),
    last ? `更新于 ${esc(last)}` : ""].filter(Boolean).join(" · ");
  const rp = `#/p/${encodeURIComponent(p.name)}`, pinned = PINS().includes(p.name);
  let h = `<section class="phead"><div style="flex:1;min-width:280px"><div class="eyebrow">${tLabel(p)} · <a href="#/g/${encodeURIComponent(p.program)}">${esc(g?g.topic:p.program)}</a></div>
    <h1>${esc(p.topic)}</h1><div class="pmeta">${meta}</div></div>
    <div class="pact"><button class="btn ghost sm" data-pin="${esc(p.name)}" title="置顶到左栏">${pinned?"★ 已置顶":"☆ 置顶"}</button>
      <a class="btn ghost sm" href="${rp}/info">方案与记录</a><a class="btn ghost sm" href="${rp}/report">${p.has_report?"报告":"起草报告"}</a><a class="btn ghost sm" href="${rp}/paper">${p.paper?"论文":"起草论文"}</a></div></section>`;
  h += colabPanel(p.name);
  const G = p.gate||[];
  if (G.some(x=>x.status==="block"||x.status==="warn")) h += gateSection(p);   // only when something was stopped or flagged
  const draft = pl.status && pl.status !== "approved";   // a draft plan is the first thing to look at: show it, with its approve button
  h += `<div class="pgrid"><div class="pmain">${draft ? planSection(p) : ""}${timeline(p)}</div><aside class="prail">${railFor(p)}</aside></div>`;
  return h;
}
/* one section per dataset: its steps in pipeline order, each step's outputs under it */
function timeline(p){
  const ds = Object.entries(p.progress.datasets), rp = `#/p/${encodeURIComponent(p.name)}`, R = p.runs || [];
  let h = "";
  if (R[0]){ const r = R[0];
    h += `<div class="runbar"><span class="sd ${r.status==="failed"?"bad":r.status==="running"?"run":"done"}"></span>最近一次运行
      <a href="${rp}/run/${encodeURIComponent(r.id)}"><b>${esc(tstr(r.started).slice(0,16))}</b></a> · ${esc({done:"完成",running:"进行中",failed:"失败"}[r.status]||r.status||"")}
      · ${esc(r.kind==="plan"?"bioflow run":"脚本")}${r.quick?" · 轻量":""} · ${r.n_outputs ?? 0} 个产出
      <a class="sm" href="${rp}/info">全部 ${R.length} 次运行 →</a></div>`; }
  if (!ds.length) return h + `<section class="card sec"><div class="empty">还没有登记分析步骤。方案确认后运行 <code>bioflow run</code>，每一步和它的产出会按顺序出现在这里。</div></section>`;
  const fMeta = Object.fromEntries((p.figure_meta || []).map(x => [x.name, x]));
  const used = new Set();
  const ro = Boolean(STATIC || (S && S.readonly));
  const figCard = f => { used.add(f); const stem = f.replace(/\.png$/i,""), fm = fMeta[f] || {};
    const u = STATIC ? "" : `/fig/${encodeURIComponent(p.name)}/${encodeURIComponent(f)}`;
    const ok = fm.check_ok === false ? `<span class="c-bad">${fm.n_issues||1} 项待修</span>` : fm.check_ok === true ? `<span class="c-ok">✓ 检查通过</span>` : "";
    return `<div class="ocard"><a class="oth" href="${STATIC?(u||"#"):`${rp}/fig/${encodeURIComponent(stem)}`}">${u?`<img loading="lazy" src="${u}">`:""}</a>
      <div><b>${esc(stem)}</b><div class="sub xxs">${ok}${fm.open?` · <span class="c-acc">${fm.open} 条批注</span>`:""}${(fm.n_versions||1)>1?` · ${V3(fm.current||1)}`:""}</div>
      ${STATIC?"":`<div class="olinks"><a href="${rp}/fig/${encodeURIComponent(stem)}">批注</a><a href="${rp}/trace/${encodeURIComponent("results/figures/"+f)}">溯源</a><a href="${u}" target="_blank" rel="noopener noreferrer">原图</a>${ro?"":`<button type="button" class="olnk" data-archive-fig="${esc(stem)}" data-proj="${esc(p.name)}">归档</button>`}</div>`}</div></div>`; };
  h += ds.map(([id, rows]) => {
    const meta = p.datasets.find(x=>String(x.id)===id) || {};
    const act = rows.filter(r=>r.status!=="skip"), d = act.filter(r=>r.status==="done").length;
    const skip = rows.filter(r=>r.status==="skip");
    const figs = p.figures.filter(f => f.includes(id));
    const order = S.steps.map(([k])=>k), by = r => order.indexOf(r.step);
    const evs = act.slice().sort((a,b)=>by(a)-by(b)).map(r => {
      const out = r.step.startsWith("09") && figs.length ? `<div class="outs">${figs.map(figCard).join("")}</div>` : "";
      return `<li class="ev s-${esc(r.status)}"><a class="evh" href="${rp}/s/${encodeURIComponent(id)}/${r.step}"><b>${esc(r.label)}</b><span class="est">${STEP_STATUS_ZH[r.status]||esc(r.status)}</span></a>
        ${r.method||r.note||r.updated?`<div class="sub xs">${[r.method?`<code>${esc(r.method)}</code>`:"", esc(r.note||""), esc((r.updated||"").slice(5,16))].filter(Boolean).join(" · ")}</div>`:""}${out}</li>`; }).join("");
    return `<section class="card sec tlc"><div class="hd"><h2>${esc(id)} <small>${esc(meta.modality||"")}${meta.samples?` · ${esc(meta.samples)} 样本`:""}${meta.design?` · ${esc(meta.design)}`:""}</small></h2>
        <div class="pbar" style="margin-left:auto">${d}/${act.length}<span><i style="width:${act.length?Math.round(100*d/act.length):0}%"></i></span></div></div>
      <ol class="tl2">${evs}</ol>${skip.length?`<div class="sub xs skipl">不做：${skip.map(r=>esc(r.label)).join("、")}</div>`:""}</section>`;
  }).join("");
  const rest = p.figures.filter(f => !used.has(f));
  if (rest.length) h += `<section class="card sec tlc"><div class="hd"><h2>其他图 <small>results/figures</small></h2></div><div class="outs">${rest.map(figCard).join("")}</div></section>`;
  const P = p.paper;
  h += `<section class="card sec tlc"><div class="hd"><h2>报告与论文</h2></div><ol class="tl2">
    <li class="ev s-${p.has_report?"done":"todo"}"><a class="evh" href="${rp}/report"><b>分析报告</b><span class="est">${p.has_report?"已生成":"未生成"}</span></a>
      <div class="sub xs">${p.has_report?"在线阅读、核验数字和统计单位、导出 DOCX":"进入报告页一键起草，或运行 <code>bioflow report draft</code>"}</div></li>
    <li class="ev s-${P?"done":"todo"}"><a class="evh" href="${rp}/paper"><b>论文</b><span class="est">${P?V3(P.current)+" · 共 "+P.n_versions+" 版":"未起草"}</span></a>
      <div class="sub xs">${P?`${esc(P.title)}${P.open?` · <span class="c-acc">${P.open} 条批注待处理</span>`:""}`:"报告完成后由报告起草"}</div></li></ol></section>`;
  h += archiveSection(p);
  return h;
}
function archiveSection(p){
  const A = p.archive;
  if (!A || !A.n_items) return "";
  const ro = Boolean(STATIC || (S && S.readonly));
  const parts = [];
  if (A.n_figures) parts.push(`${A.n_figures} 张图`);
  if (A.n_tables) parts.push(`${A.n_tables} 张表`);
  if (A.n_plot_data) parts.push(`${A.n_plot_data} 个绘图数据`);
  const fmtBytes = b => b >= 1048576 ? `${(b/1048576).toFixed(1)} MB` : b >= 1024 ? `${Math.round(b/1024)} KB` : `${b} B`;
  const kindZh = {figure:"图", table:"表", plot_data:"数据"};
  const blocks = (A.bundles || []).map(b => {
    const figs = (b.items || []).filter(it => it.kind === "figure");
    const others = (b.items || []).filter(it => it.kind !== "figure");
    const figHtml = figs.length ? `<div class="outs" style="margin-top:8px">${figs.map(it => {
      const thumb = (!STATIC && it.has_png)
        ? `<img loading="lazy" src="/api/archive/file?project=${encodeURIComponent(p.name)}&bundle=${encodeURIComponent(b.id)}&item=${encodeURIComponent(it.id)}">`
        : "";
      return `<div class="ocard"><div class="oth">${thumb}</div><div><b>${esc(it.name)}</b>
        <div class="sub xxs">${it.n_entries} 个文件 · ${fmtBytes(it.bytes||0)}${it.note?` · ${esc(it.note)}`:""}</div>
        ${ro?"":`<div class="olinks"><button type="button" class="olnk" data-archive-restore="${esc(b.id)}" data-item="${esc(it.id)}" data-proj="${esc(p.name)}">还原至主线</button></div>`}</div></div>`;
    }).join("")}</div>` : "";
    const otherHtml = others.length ? `<div class="arch-list">${others.map(it =>
      `<div class="arch-row"><span class="chip">${esc(kindZh[it.kind]||it.kind)}</span><code>${esc(it.name)}</code>
        <span class="sub xxs">${fmtBytes(it.bytes||0)}${it.note?` · ${esc(it.note)}`:""}</span>
        ${ro?"":`<button type="button" class="olnk" style="margin-left:auto" data-archive-restore="${esc(b.id)}" data-item="${esc(it.id)}" data-proj="${esc(p.name)}">还原</button>`}</div>`
    ).join("")}</div>` : "";
    return `<div class="arch-bundle"><div class="arch-bhd"><div><b>${esc(b.id)}</b>${b.title?` · ${esc(b.title)}`:""}
        <div class="sub xxs">${esc((b.updated||b.created||"").slice(0,16).replace("T"," "))}${b.note?` · ${esc(b.note)}`:""}</div></div>
      ${ro?"":`<button type="button" class="btn ghost sm" data-archive-restore="${esc(b.id)}" data-proj="${esc(p.name)}">全部还原</button>`}</div>
      ${figHtml}${otherHtml}</div>`;
  }).join("");
  return `<section class="card sec tlc"><details class="arch-box"><summary>已归档结果 <small>results/_archive · ${A.n_bundles} 组 · ${parts.join(" · ")}（不参与主线展示）</small></summary>${blocks}</details></section>`;
}
function railFor(p){
  const rp = `#/p/${encodeURIComponent(p.name)}`, G = p.gate||[], E = p.edits||[], nNew = E.filter(e=>e.unread).length;
  let h = decisionPanel(p);
  h += todoSection(p);
  h += envSection();
  const pl = p.plan||{};
  const links = [
    [`${rp}/info`, "方案与数据", !pl.status ? "未建" : pl.status==="approved" ? "已确认" : `<span class="c-acc">待确认</span>`],
    [`${rp}/info`, "运行记录", `${(p.runs||[]).length} 次`],
    [`${rp}/info`, "修改记录", `${E.length} 条${nNew?` · <span class="c-acc">${nNew} 新</span>`:""}`],
  ];
  if (!STATIC) links.push([`#/studio/${encodeURIComponent(p.name)}/palette`, "调色与重绘", ""], [`#/studio/${encodeURIComponent(p.name)}/tables`, "结果表浏览", ""]);
  h += `<section class="card sec"><div class="hd"><h2>课题资料</h2></div><div class="rl">${links.map(([u,l,r])=>`<a href="${u}">${l}<span class="sm">${r}</span></a>`).join("")}</div>
    ${G.length?`<div class="sub xs" style="margin-top:10px">结果把关：${G.filter(x=>x.status==="pass"||x.status==="info").length}/${G.length} 个数据集通过</div>`:""}
    ${p.archive&&p.archive.n_items?`<div class="sub xs" style="margin-top:6px">已归档：${p.archive.n_items} 项（折叠于页底，可随时还原）</div>`:""}</section>`;
  return h;
}
/* the secondary page: plan, datasets, decisions, runs, activity and edits */
function infoPage(p){
  const g = prog(p.program), shared = new Set(((g||{}).decisions||[]).map(d=>d.key));
  let h = `<section class="phead"><div style="flex:1;min-width:280px"><a class="back" href="#/p/${encodeURIComponent(p.name)}">← ${esc(p.topic)}</a>
    <h1 style="margin-top:12px">方案与记录</h1><div class="pmeta">分析方案、数据集、这个课题自己的决策、每次运行的环境和你在页面上的修改。</div></div></section>`;
  h += planSection(p) || `<section class="card sec"><div class="hd"><h2>分析方案</h2></div><div class="empty">还没有 plan.yaml。运行 <code>python -m bioflow plan ${esc(p.name)}</code> 起草，确认后才会开跑。</div></section>`;
  h += datasetBrief(p, g);
  h += decisionLog({decisions: (p.decisions||[]).filter(d=>!shared.has(d.key))},
    shared.size ? `样本、质控和设计的决策记在<a href="#/g/${encodeURIComponent(p.program)}">数据与台账</a>` : "");
  h += `<div id="runs"></div>` + runsSection(p);
  h += `<div class="cols"><div><div id="edits"></div>${editsSection(p)}</div><div>${logSection(p)}</div></div>`;
  return h;
}

/* the ledger itself lives on the big-project page; a topic lists its datasets and links there */
function datasetBrief(p, g){
  const rows = p.datasets;
  return `<section class="card sec"><div class="hd"><h2>数据集 <small>${rows.length} 个 · 状态、来源和备注在大项目台账里维护</small></h2>
      <div class="hact"><a class="btn ghost sm" href="#/g/${encodeURIComponent(p.program)}">打开台账 →</a></div></div>
    ${rows.length ? `<div class="dsl">${rows.map(d=>`<div class="dsi ${d.status==="excluded"?"ex":""}"><b>${d.url?`<a href="${esc(d.url)}" target="_blank" rel="noopener noreferrer">${esc(d.id)}</a>`:esc(d.id)}</b>
      ${d.modality?`<span class="mod ${modClass(d.modality)}">${esc(d.modality)}</span>`:""}
      <span class="sub">${d.samples!=null&&d.samples!==""?esc(d.samples)+" 样本 · ":""}${esc(DS_ZH[d.status]||d.status||"")}</span></div>`).join("")}</div>`
      : `<div class="empty">台账为空。<code>intake</code> 会把检索到的数据集写进大项目的 <code>datasets.yaml</code>。</div>`}</section>`;
}


/* ---------------- decisions + plan ---------------- */
function decOpts(p, d, done){
  return `<div class="opts">${(d.options||[]).map(o=>`<button data-dec="${esc(d.key)}" data-opt="${esc(o.id)}" class="${o.id===d.recommended?"rec":""}">
    ${esc(o.label)}${o.id===d.recommended?" · 推荐":""}${done&&o.id===d.chosen?" ✓":""}<small>${esc(o.consequence||"")}</small></button>`).join("")}
    ${done?`<button data-seen="${esc(d.key)}">知道了</button>`:""}</div>`;
}
function decisionPanel(p){
  const D = p.decisions||[];
  const ask = D.filter(d=>d.level==="ask"&&d.status==="pending"), note = D.filter(d=>d.level==="notify"&&!d.seen);
  if (!ask.length && !note.length) return "";
  let h = `<section class="card sec"><div class="hd"><h2>待决策 <small>${ask.length} 件等你定 · ${note.length} 件已按推荐处理</small></h2></div>`;
  h += ask.map(d=>`<div class="dec"><h4>${esc(d.title)}</h4><div class="sub">${esc(d.dataset||"")}${d.step?" · "+esc(d.step):""}　${esc(d.detail||"")}</div>
    <div class="sub" style="margin-top:4px">这个数据集已暂停，选好后重新运行 <code>bioflow run</code> 就会接着跑。</div>${decOpts(p,d,false)}</div>`).join("");
  h += note.map(d=>`<div class="dec n"><h4>${esc(d.title)}</h4><div class="sub">${esc(d.dataset||"")}${d.step?" · "+esc(d.step):""}　${esc(d.detail||"")}</div>
    ${(d.options||[]).length?decOpts(p,d,true):`<div class="opts"><button data-seen="${esc(d.key)}">知道了</button></div>`}</div>`).join("");
  return h + `</section>`;
}
function planSection(p){
  const P = p.plan; if (!P || !(P.datasets||[]).length) return "";
  const draft = P.status !== "approved";
  let h = `<section class="card sec"><div class="hd"><h2>分析方案 <small>plan.yaml · ${draft?"草稿，等你确认":"已确认"}</small></h2>
    <div class="hact">${STATIC?"":`<a class="btn ghost sm" href="#/studio/${encodeURIComponent(p.name)}/plan" title="对照组、协变量、纳入样本、marker 基因集">编辑分组与样本</a>`}
    ${draft?`<button class="btn sm" data-approve="1">确认方案</button>`:""}</div></div>`;
  h += P.datasets.map(d=>{ const f = d.features||{}, c = d.contrast||{};
    return `<div style="margin-top:10px"><b>${esc(d.id)}</b> <span class="sub">${esc(d.modality||"")} · ${esc(c.treated)} vs ${esc(c.reference)} · 每组 ${esc(Object.entries(f.groups||{}).map(([k,v])=>k+" "+v).join("，"))}${f.n_batches>1?` · ${f.n_batches} 个批次`:""}</span>
    ${!(d.steps||[]).length ? `<div class="sub" style="margin-top:6px">没有单独列出步骤：按 ${esc(d.recipe||"recipe")} 的默认方法运行，方法由 rules.py 按数据特征选。</div>` : `<table class="steps" style="width:100%;margin-top:6px"><thead><tr><th>步骤</th><th>方法</th><th>为什么</th></tr></thead><tbody>
    ${(d.steps||[]).map(st=>{ const opts = [st.card, ...(st.alternatives||[]).map(a=>a.card)];
      return `<tr><td>${esc(STEP_ZH[st.step]||st.step)}</td><td>${opts.length>1?`<select data-plan-ds="${esc(d.id)}" data-plan-step="${esc(st.step)}">
        ${opts.map((o,i)=>`<option value="${esc(o||"")}" ${i===0?"selected":""}>${esc(o||"不做")}${i?" · "+esc((st.alternatives[i-1]||{}).when||""):""}</option>`).join("")}</select>`:(st.card==="adhoc"?`<span class="badge pend" style="margin:0">临时代码·未验证</span>`:esc(st.card||"不做"))}</td>
        <td class="sub">${esc(st.why)}</td></tr>`;}).join("")}</tbody></table>`}</div>`;}).join("");
  return h + `</section>`;
}
function gateSection(p){
  const G = p.gate||[]; if (!G.length) return "";
  const col = {block:"var(--bad)", warn:"var(--gold)", pass:"var(--ok)", info:"var(--info)"};
  const zh = {block:"拦下", warn:"提醒", pass:"通过", info:"说明"};
  const nb = G.filter(g=>g.status==="block").length, nw = G.filter(g=>g.status==="warn").length;
  let h = `<section class="card sec"><div class="hd"><h2>结果把关 <small>出图前的统计检查 · ${nb} 个拦下 · ${nw} 个有提醒 · ${G.length-nb-nw} 个通过</small></h2></div>
    <div class="sub">每个数据集出图前自动检查：样本量、批次与处理是否混杂、是否做了多重检验校正、是否把细胞当成重复（伪重复）等。拦下的数据集不出图，要你在上面“待决策”里选；提醒会写进图注和报告。</div><div class="gate">`;
  h += G.map(g=>{ const I = (g.issues||[]);
    return `<div class="g ${esc(g.status)}"><div><span class="lt" style="background:${col[g.status]||"var(--na)"}"></span><b>${esc(g.dataset)}</b>
      <span class="sub"> · ${esc(zh[g.status]||g.status)} · ${esc((g.time||"").slice(5,16).replace("T"," "))}</span></div>
      ${I.length?`<ul>${I.map(i=>`<li><span class="lv" style="background:${col[i.level]}">${esc(zh[i.level]||i.level)}${i.accepted?" · 已同意":""}</span>${esc(i.zh)}
        ${i.fix?`<div class="sub" style="margin-top:2px">怎么办：${esc(i.fix)}</div>`:""}</li>`).join("")}</ul>`:`<div class="sub" style="margin-top:6px">全部检查通过</div>`}</div>`;}).join("");
  return h + `</div></section>`;
}
function decisionLog(p, note){
  const D = p.decisions||[];
  if (!D.length) return note ? `<section class="card sec"><div class="sub">决策日志：这个课题没有自己的决策。${note}。</div></section>` : "";
  return `<section class="card sec"><details><summary style="cursor:pointer"><b>决策日志</b> <span class="sub">${D.length} 条 · 报告里会附上${note?" · "+note:""}</span></summary>
    <table class="steps" style="width:100%;margin-top:8px"><thead><tr><th>时间</th><th>数据集</th><th>决策</th><th>级别</th><th>选择</th><th>由谁</th></tr></thead><tbody>
    ${D.slice().reverse().map(d=>{ const o = Object.fromEntries((d.options||[]).map(x=>[x.id,x.label]));
      return `<tr><td class="sub">${esc((d.resolved_at||d.time||"").slice(5,16).replace("T"," "))}</td><td>${esc(d.dataset||"")}</td><td>${esc(d.title)}</td>
      <td>${esc(LEVEL_ZH[d.level]||d.level)}</td><td>${esc(d.chosen?(o[d.chosen]||d.chosen):(d.status==="pending"?"等你决定":""))}</td><td class="sub">${esc(d.by==="user"?"你":d.by==="agent"?"agent":"")}</td></tr>`;}).join("")}
    </tbody></table></details></section>`;
}

function progressSection(p, pill){
  const ds = Object.entries(p.progress.datasets);
  const used = usedSteps(ds.map(([,rows]) => rows)), hid = hiddenNote(ds.map(([,rows]) => rows), used);
  let body;
  if (!ds.length) body = `<div class="empty">还没有登记分析步骤。<code>methods.run(…, dataset="GSE…")</code> 跑完一步会自动记在这里。</div>`;
  else if (view === "matrix"){
    body = `<div class="hscroll"><table class="mx"><thead><tr><th class="n">数据集</th>
      ${used.map(stepTh).join("")}<th class="p">完成度</th></tr></thead><tbody>
      ${ds.map(([id, rows]) => {
        const by = Object.fromEntries(rows.map(r=>[r.step, r]));
        const act = rows.filter(r=>r.status!=="skip"), d = act.filter(r=>r.status==="done").length, pct = act.length?Math.round(100*d/act.length):0;
        const meta = p.datasets.find(x=>String(x.id)===id);
        return `<tr><td class="n" title="${esc(id)}">${esc(id)}<small>${esc(meta?.modality||"")}${meta?.role?" · "+esc(meta.role):""}</small></td>
          ${used.map(([k])=>{ const r = by[k]; if(!r) return `<td><div class="cell none"></div></td>`;
            const tip = `${r.label} · ${STEP_STATUS_ZH[r.status]}${r.method?"\n方法："+r.method:""}${r.updated?"\n更新："+r.updated:""}${r.note?"\n"+r.note:""}\n（点击看阈值、说明和代码；按住 Option 点击可直接改状态）`;
            return `<td><div class="cell s-${r.status}" title="${esc(tip)}" data-ds="${esc(id)}" data-step="${k}" data-st="${r.status}">${ICON[r.status]||""}</div></td>`;}).join("")}
          <td><div class="pbar">${d}/${act.length}<span><i style="width:${pct}%"></i></span></div></td></tr>`;}).join("")}
      </tbody></table></div>
      <div class="legend">${["done","running","waiting","todo","failed","skip"].map(s=>`<span><i class="cell s-${s}" style="display:inline-block;height:11px;width:11px;border-radius:3px;cursor:default"></i>${STEP_STATUS_ZH[s]}</span>`).join("")}<span style="margin-left:auto">${hid}点击格子看阈值、技术说明和代码</span></div>`;
  } else {
    const cols = [["todo","待做"],["running","进行中"],["done","完成"],["failed","失败"]];
    const items = ds.flatMap(([id, rows]) => rows.map(r => ({...r, ds:id})));
    body = `<div class="kb">${cols.map(([s,l])=>{ const its = items.filter(i=>i.status===s);
      return `<div class="kcol"><h4 class="s-${s}"><i class="chip" style="padding:0;width:8px;height:8px;border:0;background:var(--c)"></i>${l}<em>${its.length}</em></h4>
        ${its.map(i=>`<div class="kitem s-${s}" data-ds="${esc(i.ds)}" data-step="${i.step}" style="cursor:pointer"><b>${esc(i.label)}</b><small>${esc(i.ds)}${i.method?" · "+esc(i.method):""}</small>${i.note?`<div class="sub" style="font-size:11.5px;margin-top:3px">${esc(i.note)}</div>`:""}</div>`).join("") || `<div class="sub xs">—</div>`}</div>`;}).join("")}</div>`;
  }
  return `<section class="card sec"><div class="hd"><h2>分析进度 <small>progress.md</small></h2>${pill||""}
    <div class="seg-btn"><button data-view="matrix" class="${view==="matrix"?"on":""}">矩阵</button><button data-view="kanban" class="${view==="kanban"?"on":""}">看板</button></div></div>${body}</section>`;
}

function ledgerSection(p){
  const rows = p.datasets;
  const body = !rows.length ? `<div class="empty">台账为空。<code>intake</code> 会把检索到的 GEO 数据集写进 <code>datasets.yaml</code>，也可以直接手写。</div>` :
    `<div class="hscroll"><table class="tbl"><thead><tr><th>数据集</th><th>类型</th><th>物种</th><th>样本 / 设计</th><th>用途</th><th>状态</th><th>备注</th></tr></thead><tbody>
    ${rows.map(d => `<tr style="${d.status==="excluded"?"opacity:.5":""}">
      <td><div class="acc">${d.url?`<a href="${esc(d.url)}" target="_blank">${esc(d.id)}</a>`:esc(d.id)}</div><div class="ttl">${esc(d.title)}</div></td>
      <td>${d.modality?`<span class="mod ${modClass(d.modality)}">${esc(d.modality)}</span>`:""}</td>
      <td style="white-space:nowrap;font-style:italic">${esc(d.organism)}</td>
      <td>${d.samples!=null&&d.samples!==""?`<b style="font-variant-numeric:tabular-nums">${esc(d.samples)}</b> 样本`:""}<div class="ttl">${esc(d.design)}</div></td>
      <td style="white-space:nowrap">${esc(d.role)}</td>
      <td><select class="st ds-${esc(d.status)}" data-id="${esc(d.id)}">${S.dataset_status.map(s=>`<option value="${s}" ${s===d.status?"selected":""}>${DS_ZH[s]}</option>`).join("")}</select></td>
      <td class="ttl" style="font-size:12.5px">${esc(d.notes)}</td></tr>`).join("")}</tbody></table></div>`;
  return `<section class="card sec"><div class="hd"><h2>数据集台账 <small>datasets.yaml · ${rows.length} 条</small></h2></div>${body}</section>`;
}

function todoSection(p){
  const today = new Date().toISOString().slice(0,10);
  const open = p.todos.filter(t=>!t.done).sort((a,b)=>(b.important-a.important)||((a.due||"9")<(b.due||"9")?-1:1));
  const done = p.todos.filter(t=>t.done);
  const item = t => `<div class="todo ${t.done?"done":""}" data-line="${t.line}">
    <div class="box" data-act="toggle"></div>
    <div class="tx">${esc(t.text)}${t.due?`<span class="due ${!t.done&&t.due<today?"late":""}">· ${t.due.slice(5)}</span>`:""}</div>
    <span class="star ${t.important?"on":""}" data-act="star" title="标为重要">★</span>
    <button class="del" data-act="delete" title="删除">✕</button></div>`;
  return `<section class="card sec"><div class="hd"><h2>待办 <small>todo.md</small></h2></div>
    <form class="add" id="addTodo"><input type="text" id="todoText" placeholder="新增待办，回车保存" autocomplete="off">
      <input type="date" id="todoDue" title="截止日期（可选）"><button class="btn">添加</button></form>
    ${open.map(item).join("") || `<div class="empty">没有未完成的待办 🎉</div>`}
    ${done.length?`<div class="fold" id="fold">${showDone?"▾":"▸"} 已完成 ${done.length} 条</div>${showDone?done.map(item).join(""):""}`:""}
  </section>`;
}

function editsSection(p, title){
  const E = p.edits || [], nNew = E.filter(e=>e.unread).length;
  const one = e => `<li><div class="h"><time>${esc((e.at||"").slice(5,16))}</time><b style="font-weight:600">${esc(e.item)}</b>
      <span>${esc(e.action)}</span>${e.topic!==p.name?`<span class="chip">${esc(e.topic)}</span>`:""}${e.unread?`<span class="new" title="agent 还没读到">新</span>`:""}</div>
      ${e.where?`<div class="w">${esc(e.where)}${e.note?" · "+esc(e.note):""}</div>`:""}
      ${e.before||e.after?`<div class="ba">${e.before?`<span>改前</span><del>${esc(e.before)}</del>`:""}${e.after?`<span>改后</span><ins>${esc(e.after)}</ins>`:""}</div>`:""}</li>`;
  return `<section class="card sec"><details ${nNew?"open":""}><summary style="cursor:pointer"><b>${title||"修改记录"}</b> <span class="sub">你在页面上的每次保存 · ${E.length} 条${nNew?` · <span class="c-acc">${nNew} 条 agent 还没读</span>`:""}</span></summary>
    ${E.length?`<ul class="ed" style="margin-top:8px">${E.map(one).join("")}</ul><div class="sub note">agent 开工前运行 <code>python -m bioflow edits ${esc(p.name)}</code> 读这些修改，读过的不再标“新”。</div>`:`<div class="empty">还没有修改</div>`}</details></section>`;
}
function logSection(p){
  const L = p.progress.log.slice(0, 8);
  const color = e => /→ done/.test(e)?"var(--ok)":/→ failed/.test(e)?"var(--bad)":/→ running/.test(e)?"var(--gold)":"var(--info)";
  return `<section class="card sec"><div class="hd"><h2>最近动态</h2></div>
    ${L.length?`<ul class="tl">${L.map(e=>{const i=e.indexOf(" · "), body=e.slice(i+3);
      const m = body.match(/^(.*?) · \d\d (.*?) → (\w+)(?:（(.*?)）)?(?:：(.*))?$/);
      const txt = m ? `<b style="font-weight:600">${esc(m[1])}</b> · ${esc(m[2])} <span style="color:${color(e)};font-weight:600">${STEP_STATUS_ZH[m[3]]||esc(m[3])}</span>${m[4]?`<div class="sub xxs">${esc(m[4])}${m[5]?" · "+esc(m[5]):""}</div>`:m[5]?`<div class="sub xxs">${esc(m[5])}</div>`:""}` : esc(body);
      return `<li style="--c:${color(e)}"><time>${esc(e.slice(0,i))}</time>${txt}</li>`;}).join("")}</ul>`:`<div class="empty">暂无记录</div>`}</section>`;
}

/* ---------------- render + events ---------------- */
function route(){ const g = location.hash.match(/^#\/g\/([^/]+)$/); if (g) return {prog: decodeURIComponent(g[1])};
  const m = location.hash.match(/^#\/p\/([^/]+)(?:\/s\/([^/]+)\/([^/]+)|\/(paper)|\/(report)|\/run\/([^/]+)|\/trace\/([^/]+)|\/fig\/([^/]+)|\/(info))?$/);
  return m ? {name: decodeURIComponent(m[1]), ds: m[2] && decodeURIComponent(m[2]), step: m[3], paper: !!m[4], report: !!m[5],
              run: m[6] && decodeURIComponent(m[6]), trace: m[7] && decodeURIComponent(m[7]), fig: m[8] && decodeURIComponent(m[8]), info: !!m[9]} : {}; }
function current(){ if (!S) return null; const r = route(); return r.name ? S.projects.find(p=>p.name===r.name) : null; }
/* ---------------- sidebar: the whole hierarchy, always visible ---------------- */
const PINS = () => { try { return JSON.parse(localStorage.getItem("bf.pins")||"[]"); } catch(_){ return []; } };
const SHUT = () => { try { return JSON.parse(localStorage.getItem("bf.shut")||"[]"); } catch(_){ return []; } };
let sideQ = "";
function topicDot(t){
  const s = t.stats||{}, pl = t.plan||{};
  if (s.failed || s.gate_block) return "bad"; if (s.waiting) return "acc";
  if (s.running) return "run"; if (!pl.status || pl.status !== "approved") return "draft";
  return s.steps_total && s.steps_done === s.steps_total ? "done" : "ok";
}
function topicRow(t, d, on, pinned){
  const s = t.stats||{}, pl = t.plan||{};
  const right = s.waiting ? `<span class="sm c-acc">${s.waiting} 待定</span>` : !pl.status ? `<span class="sm">未建方案</span>` : pl.status !== "approved" ? `<span class="sm">草稿</span>` : `<span class="sm">${s.steps_done}/${s.steps_total}</span>`;
  const label = pinned ? t.topic : (t.kind === "main" ? "主课题" : t.topic);
  return `<a class="sit t${d?" d"+Math.min(d,3):""} ${on?"on":""}" href="#/p/${encodeURIComponent(t.name)}" title="${esc(t.topic)}${pinned?" · "+esc(t.program):""}"><i class="sd ${topicDot(t)}"></i><span class="lbl">${esc(label)}</span>${right}</a>`;
}
function renderSide(){
  const box = $("#sideTree"); if (!box || !S) return;
  const r = route(), st = location.hash.match(/^#\/studio\/([^/]+)/), cur = r.name || (st ? decodeURIComponent(st[1]) : ""), gOn = r.prog || "";
  const G = (S.programs||[]).slice().sort((a,b)=>String(b.updated||"").localeCompare(String(a.updated||"")));
  const q = sideQ.trim().toLowerCase(), hit = t => !q || (t.topic+" "+t.name).toLowerCase().includes(q);
  const pins = PINS().map(byId).filter(Boolean).filter(hit), shut = new Set(SHUT());
  let h = "";
  if (pins.length) h += `<div class="sgrp">置顶</div>` + pins.map(t=>topicRow(t, 0, t.name===cur, true)).join("");
  h += `<div class="sgrp">项目</div>`;
  h += G.map(g => {
    const T = topicTree(g.topics.map(byId).filter(Boolean)).filter(([t])=>hit(t) || (q && g.topic.toLowerCase().includes(q)));
    if (q && !T.length) return "";
    const open = q || !shut.has(g.name) || (byId(cur)||{}).program === g.name || gOn === g.name;
    return `<div class="sfold ${open?"open":""}"><button class="sit f" data-fold="${esc(g.name)}" title="${esc(g.topic)}"><span class="car">${open?"▾":"▸"}</span><span class="lbl">${esc(g.topic)}</span><span class="sm">${g.topics.length} 课题</span></button>
      ${open ? T.map(([t,d])=>topicRow(t, d, t.name===cur, false)).join("") +
        `<a class="sit t sub2 ${gOn===g.name?"on":""}" href="#/g/${encodeURIComponent(g.name)}"><span class="ico">⚙</span><span class="lbl">数据与台账</span>${g.stats.waiting?`<span class="sm c-acc">${g.stats.waiting} 待定</span>`:""}</a>` : ""}</div>`;
  }).join("") || `<div class="sub xs" style="padding:6px 10px">${q?"没有匹配的课题":"还没有项目"}</div>`;
  box.innerHTML = h;
  const k = $("#navK"); if (k) k.classList.toggle("on", /^#\/(kb|lib)/.test(location.hash));
  const kc = $("#kbCount"); if (kc) kc.textContent = KB && KB.inbox_count ? `${KB.inbox_count} 待审核` : "";
  colabChip();
  syncLangBtn();
}
document.addEventListener("click", e => {
  const f = e.target.closest("[data-fold]"); if (!f) return;
  const sh = new Set(SHUT()), n = f.dataset.fold; sh.has(n) ? sh.delete(n) : sh.add(n);
  localStorage.setItem("bf.shut", JSON.stringify([...sh])); renderSide();
});
document.addEventListener("input", e => { if (e.target.id === "sideFind"){ sideQ = e.target.value; renderSide(); } });
document.addEventListener("click", e => {
  const b = e.target.closest("[data-pin]"); if (!b) return;
  const P = PINS(), n = b.dataset.pin, i = P.indexOf(n); i >= 0 ? P.splice(i,1) : P.unshift(n);
  localStorage.setItem("bf.pins", JSON.stringify(P)); render(); toast(i >= 0 ? "已取消置顶" : "已置顶");
});
/* the home page opens the topic you were last on, else the most recently changed one */
function homeTopic(){
  const last = localStorage.getItem("bf.last"); if (last && byId(last)) return last;
  const T = (S.projects||[]).slice().sort((a,b)=>String(b.updated||"").localeCompare(String(a.updated||"")));
  return T.length ? T[0].name : null;
}
function navOn(){ renderSide(); }
function render(){
  if (!S) return;
  navOn();
  if (/^#\/studio\/[^/]+\/bench$/.test(location.hash)){ location.replace("#/kb/methods"); return; }   // benchmarks live in the method library
  if (location.hash === "#/colab"){ colabPage(); return; }
  const toolRoute = location.hash.match(/^#\/studio\/([^/]+)\/(palette|tables|plan)$/);
  if (toolRoute && !STATIC){ showStudio(decodeURIComponent(toolRoute[1]),toolRoute[2]); return; }
  const p = current();
  const focus = document.activeElement && document.activeElement.id === "todoText" ? $("#todoText").value : null;
  if (/^#\/kb/.test(location.hash)){ kbPage(); return; }
  if (/^#\/lib/.test(location.hash)){ libPage(); return; }
  const rt = route();
  if (p && rt.step){ stepPage(p, rt.ds, rt.step); return; }
  if (p && rt.paper){ paperPage(p); return; }
  if (p && rt.report){ reportPage(p); return; }
  if (p && rt.run){ runPage(p, rt.run); return; }
  if (p && rt.trace){ tracePage(p, rt.trace); return; }
  if (p && rt.fig){ figPage(p, rt.fig); return; }
  if (p && rt.info){ $("#app").innerHTML = infoPage(p); document.title = `方案与记录 · ${p.topic}`; return; }
  const g = rt.prog ? prog(rt.prog) : null;
  if (!p && !g){   // home: open the last topic; with nothing yet, say how to start
    const h = homeTopic(); if (h){ location.replace(`#/p/${encodeURIComponent(h)}`); return; } }
  if (p) localStorage.setItem("bf.last", p.name);
  $("#app").innerHTML = (p ? project(p) : g ? programPage(g) : overview()) + `<div class="foot">数据来自 ${esc(S.base)} 下各项目和 topics/ 里各小课题的 datasets.yaml · progress.md · todo.md，任何 agent 或手动修改都会在几秒内显示。</div>`;
  if (focus !== null){ const el = $("#todoText"); el.value = focus; el.focus(); }
  document.title = p ? `${p.topic} · BioFlow 笔记本` : g ? `${g.topic} · BioFlow 笔记本` : "BioFlow · 项目笔记本";
}
const tidOf = (el, p) => (el && el.closest("[data-tid]") || {}).dataset?.tid || (p && p.name);
document.addEventListener("click", e => {
  const p = current();
  const v = e.target.closest("[data-view]");
  if (v){ view = v.dataset.view; localStorage.setItem("bf.view", view); return render(); }
  const mi = e.target.closest(".menu button");
  if (mi){ const m = mi.closest(".menu"); m.remove();
    if (mi.dataset.s !== m.dataset.st) post("/api/step", {project:m.dataset.tid, dataset:m.dataset.ds, step:m.dataset.step, status:mi.dataset.s});
    return; }
  document.querySelectorAll(".menu").forEach(m=>m.remove());
  const c = e.target.closest(".cell[data-step]");
  if (c && tidOf(c, p) && !e.altKey && !c.closest(".legend")){ location.hash = `#/p/${encodeURIComponent(tidOf(c, p))}/s/${encodeURIComponent(c.dataset.ds)}/${c.dataset.step}`; return; }
  const ki = e.target.closest(".kitem[data-step]");
  if (ki && p){ location.hash = `#/p/${encodeURIComponent(p.name)}/s/${encodeURIComponent(ki.dataset.ds)}/${ki.dataset.step}`; return; }
  const db = e.target.closest("[data-dec]");
  if (db && tidOf(db, p)){ post("/api/decision", {project:tidOf(db, p), key:db.dataset.dec, chosen:db.dataset.opt}).then(()=>toast("已记录你的选择")); return; }
  const sn = e.target.closest("[data-seen]");
  if (sn && tidOf(sn, p)){ post("/api/decision", {project:tidOf(sn, p), key:sn.dataset.seen, seen:true}); return; }
  const ap = e.target.closest("[data-approve]");
  if (ap && p){ post("/api/plan/approve", {project:p.name}).then(()=>toast("方案已确认")); return; }
  const sb = e.target.closest("[data-setstatus]");
  if (sb && p){ post("/api/step", {project:p.name, dataset:sb.dataset.ds, step:sb.dataset.step, status:sb.dataset.setstatus}).then(()=>render()); return; }
  if (c && tidOf(c, p)){ const r = c.getBoundingClientRect(), m = document.createElement("div");
    m.className = "menu"; Object.assign(m.dataset, {tid:tidOf(c, p), ds:c.dataset.ds, step:c.dataset.step, st:c.dataset.st});
    m.style.left = (r.left + scrollX) + "px"; m.style.top = (r.bottom + scrollY + 6) + "px";
    m.innerHTML = `<div class="mt">${esc(c.dataset.ds)} · ${esc(SHORT[c.dataset.step])}</div>` + ["done","running","waiting","todo","failed","skip"].map(s=>
      `<button data-s="${s}" class="${s===c.dataset.st?"cur":""}"><i class="cell s-${s}" style="height:12px;width:12px;border-radius:4px"></i>${STEP_STATUS_ZH[s]}${s===c.dataset.st?" ✓":""}</button>`).join("");
    document.body.appendChild(m); return; }
  if (e.target.id === "fold"){ showDone = !showDone; return render(); }
  const a = e.target.closest("[data-act]");
  if (a && p){ const row = a.closest(".todo"), t = p.todos.find(x=>x.line==row.dataset.line);
    const base = {project:p.name, line:t.line, expect:t.text};
    if (a.dataset.act==="toggle") return post("/api/todo", {...base, action:"edit", done:!t.done});
    if (a.dataset.act==="star") return post("/api/todo", {...base, action:"edit", important:!t.important});
    if (a.dataset.act==="delete") return post("/api/todo", {...base, action:"delete"});
  }
});
document.addEventListener("change", e => {
  const p = current();
  if (e.target.matches("select.st") && tidOf(e.target, p)) post("/api/dataset", {project:tidOf(e.target, p), id:e.target.dataset.id, status:e.target.value});
  if (e.target.matches("select[data-plan-step]") && p) post("/api/plan/step", {project:p.name, dataset:e.target.dataset.planDs, step:e.target.dataset.planStep, card:e.target.value||null}).then(()=>toast("方法已改，下次运行生效"));
  if (e.target.id === "todoDue") e.target.classList.toggle("set", !!e.target.value);
});
document.addEventListener("submit", async e => {
  if (e.target.id === "newTopic"){ e.preventDefault();
    if (STATIC || (S && S.readonly)){ toast("只读模式，不能修改"); return; }
    const q = $("#ntQ").value.trim(); if (!q) return toast("先写下小课题的问题");
    const r = await fetch("/api/topic", {method:"POST", headers:{"Content-Type":"application/json"},
      body: JSON.stringify({program: e.target.dataset.prog, question: q, from: $("#ntFrom").value, note: $("#ntNote").value})});
    const j = await r.json(); if (!r.ok) return toast("没建成：" + (j.error || r.status));
    S = j.state; location.hash = `#/p/${encodeURIComponent(j.id)}`; toast("小课题已建好，方案是草稿"); return; }
  if (e.target.id !== "addTodo") return; e.preventDefault();
  const p = current(), text = $("#todoText").value.trim(); if (!text || !p) return;
  $("#todoText").value = ""; post("/api/todo", {project:p.name, action:"add", text, due:$("#todoDue").value});
});
window.addEventListener("hashchange", () => { render(); scrollTo(0,0); });

/* ---------------- report viewer ---------------- */
let RV = {key:"", ver:null, check:null, checking:false, req:0, checkReq:0}, REPORT = null;
function reportCard(p){
  const ex = (p.report_exports||[]).map(x=>`<span class="chip" style="margin-left:6px">${esc(x.toUpperCase())}</span>`).join("");
  return `<section class="card sec mini"><div class="hd"><h2>分析报告 <small>report/report.md</small></h2>
      <div class="hact"><a class="btn sm" href="#/p/${encodeURIComponent(p.name)}/report">${p.has_report?"打开报告":"进入报告页"}</a></div></div>
    <div class="sub">${p.has_report?`已生成，可在线阅读、核验数字和统计单位、导出文件。${ex}`:"还没有报告，可进入报告页一键起草或运行 <code>bioflow report draft</code>。"}</div></section>`;
}
async function reportFetch(p){
  try{
    const r = await fetch(`/api/report?project=${encodeURIComponent(p.name)}`);
    if (!r.ok){ const e = await r.json().catch(()=>({})); return {error: e.error || `HTTP ${r.status}`}; }
    return await r.json();
  } catch(err){
    return {error: "网络请求失败"};
  }
}
function replaceAgent(src){
  if (/^(`{3,}(?!.*`)|~{3,})/.test(src)) return src;
  return String(src ?? "").split(/(`[^`]+`)/g).map((seg, idx) => idx % 2 ? seg : seg.replace(/<!--\s*AGENT:\s*([\s\S]*?)\s*-->/g, "［待补：$1］")).join("");
}
function reportBlockHtml(p, b, idx){
  if (idx === 0 && /^#\s+/.test(b)) return "";
  const ag = b.match(/^<!--\s*AGENT:\s*([\s\S]*?)\s*-->$/);
  if (ag) return `<div class="pp"><div class="agent">待 AI 补写：${esc(ag[1])}</div></div>`;
  if (/^<!--\s*refs:/.test(b)) return `<div class="pp">${refListHtml(REPORT && REPORT.refs)}</div>`;
  const img = b.match(/^!\[([^\]]*)\]\(([^)]+)\)$/);
  if (img){
    const alt = img[1], src = img[2], fname = src.split("/").pop();
    if (/\.png$/i.test(fname) && !/^https?:/i.test(src)){
      const stem = fname.replace(/\.png$/i, "");
      const u = `/fig/${encodeURIComponent(p.name)}/${encodeURIComponent(fname)}`;
      const stLink = `#/p/${encodeURIComponent(p.name)}/fig/${encodeURIComponent(stem)}`;
      const tr = `#/p/${encodeURIComponent(p.name)}/trace/${encodeURIComponent("results/figures/"+fname)}`;
      return `<figure class="rfig"><a href="${stLink}"><img class="pfig" loading="lazy" alt="${esc(alt)}" src="${u}"></a>
        <figcaption>${esc(alt||fname)} · <a href="${stLink}">批注与版本</a> · <a href="${tr}">溯源</a></figcaption></figure>`;
    }
    return `<div class="pp"><div class="agent">图片引用：${esc(alt||src)}（${esc(src)}）</div></div>`;
  }
  if (/^(`{3,}(?!.*`)|~{3,})/.test(b)) return md(b);
  const body = citeHtml(md(replaceAgent(b)), REPORT && REPORT.refs);
  return /^#{2,3}\s+/.test(b) ? `<div id="rpt-h-${idx}">${body}</div>` : body;
}
function renderReportCheck(){
  if (RV.checking) return `<div class="sub">正在运行核验（numerical / direction / units / gate）…</div>`;
  if (!RV.check) return `<div class="sub">点击上方“核验报告”，实时对照结果表校验数字、基因方向、样本单位与质控门控。</div>`;
  if (RV.check.error) return `<div class="bad">核验失败：${esc(RV.check.error)}</div>`;
  const labels = {numbers:"数值核对", directions:"上下调方向", units:"统计单位", "result checks":"结果质控"};
  const entries = Object.entries(RV.check.checks || {});
  return `<div class="${RV.check.ok?"ok":"bad"}" style="margin-bottom:8px">${RV.check.ok?"✓ 全部核验通过（0 项问题）":`发现 ${RV.check.n_issues} 项问题`}</div>` +
    entries.map(([k, list]) => `<div style="margin-top:6px;font-size:12.5px"><b>${esc(labels[k]||k)}</b>：${list.length?`<span class="bad">${list.length} 项</span><ul>${list.map(x=>`<li>${esc(x)}</li>`).join("")}</ul>`:`<span class="ok">OK</span>`}</div>`).join("");
}
async function reportPage(p){
  const key = p.name, ver = S && S.version;
  $("#crumb").innerHTML = `/ <a href="#/">全部项目</a> / <a href="#/g/${encodeURIComponent(p.program)}">${esc(p.program)}</a> / <a href="#/p/${encodeURIComponent(p.name)}">${esc(p.kind==="main"?"主课题":p.folder)}</a> / 报告`;
  document.title = `报告 · ${p.topic} · BioFlow`;
  if (STATIC){ $("#app").innerHTML = `<div class="card sec empty">只读快照没有报告详情页，请用 python -m bioflow notebook 打开。</div>`; return; }
  if (RV.key !== key || RV.ver !== ver || !REPORT){
    const switched = RV.key !== key;
    if (switched){
      REPORT = null; RV.check = null; RV.checking = false; RV.key = ""; RV.ver = null; ++RV.checkReq;
    } else if (RV.ver !== ver){
      RV.check = null;
    }
    if (!REPORT) $("#app").innerHTML = `<section class="phead"><div><a class="back" href="#/p/${encodeURIComponent(p.name)}">← ${esc(p.topic)}</a><h1 style="margin-top:12px">加载中…</h1></div></section>`;
    const req = ++RV.req;
    const data = await reportFetch(p);
    const rt = route();
    if (req !== RV.req || !rt.report || rt.name !== key) return;
    REPORT = data;
    if (!data.error){ RV.key = key; RV.ver = ver; } else { RV.key = ""; RV.ver = null; }
  }
  const rtNow = route();
  if (!rtNow.report || rtNow.name !== key) return;
  const back = `<a class="back" href="#/p/${encodeURIComponent(p.name)}">← ${esc(p.topic)}</a>`;
  if (!REPORT || REPORT.error){
    $("#app").innerHTML = `<section class="phead"><div>${back}<h1 style="margin-top:12px">分析报告</h1></div></section>
      <section class="card sec empty">读取报告失败：${esc((REPORT && REPORT.error) || "未知错误")}</section>`;
    return;
  }
  if (!REPORT.exists){
    const ro = S && S.readonly;
    $("#app").innerHTML = `<section class="phead"><div>${back}<h1 style="margin-top:12px">分析报告</h1></div></section>
      <section class="card sec"><p>还没有生成 <code>report/report.md</code>。完成分析后可运行 <code>python -m bioflow report draft ${esc(p.name)}</code>，或直接在此生成初稿。</p>
      ${REPORT.has_draft_alt?`<p class="sub">检测到 <code>report/report.draft.md</code>，但主报告 <code>report/report.md</code> 不存在。</p>`:""}
      ${ro?`<div class="sub">当前为只读模式，不能新建草稿。</div>`:`<button class="btn" style="height:36px" data-report="draft">生成报告草稿</button>`}</section>`;
    return;
  }
  const ro = !!(S && S.readonly);
  const metaSpans = [
    REPORT.updated ? `<span>更新 <b>${esc(REPORT.updated)}</b></span>` : "",
    REPORT.bytes != null ? `<span>大小 <b>${fsize(REPORT.bytes)}</b></span>` : "",
    REPORT.agent_items ? `<span class="c-acc">待 AI 补写 <b>${REPORT.agent_items}</b> 处</span>` : "",
    REPORT.has_draft_alt ? `<span>另存有 <code>report.draft.md</code></span>` : "",
  ].filter(Boolean).join("");
  const dlBtns = ["md", ...(REPORT.exports || [])].map(fmt =>
    `<a class="btn ghost sm" href="/api/report/download?project=${encodeURIComponent(p.name)}&fmt=${encodeURIComponent(fmt)}">下载 ${esc(fmt.toUpperCase())}</a>`
  ).join("");
  const exportBtn = (!ro && REPORT.pandoc)
    ? `<button class="btn ghost sm" data-report="export" data-fmt="docx">导出 DOCX</button>` : "";
  const tocHtml = (REPORT.headings || []).length
    ? `<ul class="toc">${REPORT.headings.map(x => `<li><button type="button" class="l${x.level}" data-rscroll="rpt-h-${x.idx}">${esc(x.text)}</button></li>`).join("")}</ul>`
    : `<div class="sub">没有二级标题</div>`;
  const bodyHtml = (REPORT.blocks || []).map((b, i) => reportBlockHtml(p, b, i)).join("");

  $("#app").innerHTML = `<section class="phead"><div style="flex:1;min-width:280px">${back}
      <div class="eyebrow" style="margin-top:14px">report/report.md · 分析报告</div>
      <h1>${esc(REPORT.title || p.topic)}</h1>
      <div class="meta">${metaSpans}</div>
      <div class="ractions">
        <button class="btn sm" data-report="check" ${RV.checking?"disabled":""}>${RV.checking?"核验中…":"核验报告"}</button>
        ${dlBtns}
        ${exportBtn}
        <a class="btn ghost sm" href="#/p/${encodeURIComponent(p.name)}/paper">${p.paper?"打开论文":"从报告起草论文"}</a>
      </div></div></section>
    <div class="paper">
      <article class="card ms">${bodyHtml || `<div class="empty">report.md 内容为空</div>`}</article>
      <aside class="pside">
        <section class="card sec"><div class="hd"><h2>目录</h2></div>${tocHtml}</section>
        <section class="card sec rcheck"><div class="hd"><h2>报告核验 <small>bioflow report --check</small></h2></div>${renderReportCheck()}</section>
        <section class="card sec"><div class="hd"><h2>文件与导出</h2></div>
          <div class="sub" style="font-size:12.5px;line-height:1.7">主文件：<code>report/report.md</code><br>已导出：${(REPORT.exports||[]).length?(REPORT.exports.map(x=>`<code>report.${esc(x)}</code>`).join(" · ")):"暂无"}
          ${REPORT.pandoc?"":`<br>未检测到 <code>pandoc</code>，如需导出 DOCX/PDF 请先安装 pandoc（或在 Colab 跑 <code>bioflow report export --to docx</code>）。`}</div>
        </section>
      </aside>
    </div>`;
}
document.addEventListener("click", async e => {
  const sc = e.target.closest("[data-rscroll]");
  if (sc){ const el = document.getElementById(sc.dataset.rscroll); if (el) el.scrollIntoView({behavior:"smooth", block:"start"}); return; }
  const b = e.target.closest("[data-report]"); if (!b || b.disabled) return;
  const p = current(); if (!p) return;
  const act = b.dataset.report;
  if (act === "check"){
    const checkKey = p.name, checkReq = ++RV.checkReq;
    RV.checking = true; reportPage(p);
    try{
      const r = await fetch(`/api/report/check?project=${encodeURIComponent(checkKey)}`);
      const j = await r.json().catch(()=>({error:`HTTP ${r.status}`}));
      const rt = route();
      if (checkReq !== RV.checkReq || !rt.report || rt.name !== checkKey) return;
      RV.check = r.ok ? j : {error: j.error || `HTTP ${r.status}`};
      toast(r.ok ? (j.ok ? "核验通过（0 项问题）" : `发现 ${j.n_issues} 项问题`) : ("核验失败：" + RV.check.error));
    } catch(err){
      const rt = route();
      if (checkReq !== RV.checkReq || !rt.report || rt.name !== checkKey) return;
      RV.check = {error: "请求失败"}; toast("核验请求失败");
    } finally {
      if (checkReq === RV.checkReq){
        RV.checking = false;
        const rt = route();
        if (rt.report && rt.name === checkKey){ const curP = current(); if (curP) reportPage(curP); }
      }
    }
    return;
  }
  if (STATIC || (S && S.readonly)){ toast("只读模式，不能修改"); return; }
  b.disabled = true;
  try{
    const body = act === "export" ? {project:p.name, to:b.dataset.fmt||"docx"} : {project:p.name};
    const r = await fetch("/api/report/" + act, {method:"POST", headers:{"Content-Type":"application/json"}, body:JSON.stringify(body)});
    const j = await r.json().catch(()=>({}));
    if (!r.ok){ toast((act==="draft"?"起草失败：":"导出失败：") + (j.error || r.status)); return; }
    if (j.state) S = j.state;
    const rt = route();
    if (j.report && rt.report && rt.name === p.name){ REPORT = j.report; RV.key = p.name; RV.ver = S.version; RV.check = null; }
    else if (rt.report && rt.name === p.name){ RV.check = null; }
    toast(act === "draft" ? `已生成 ${j.file||"report.md"}` : `已导出 ${j.file||"docx"}`);
    render();
  } catch(err){
    toast("操作失败");
  } finally {
    b.disabled = false;
  }
});

/* ---------------- colab ---------------- */
let C = null, colabLoading = false;
const kindCls = k => /^GPU/.test(k)?"gpu":/^TPU/.test(k)?"tpu":"cpu";
function fmtMin(m){ if (m==null) return "—"; const h=Math.floor(m/60), mm=Math.floor(m%60); return h?`${h} 小时 ${mm} 分`:`${mm} 分钟`; }
function colabChip(){
  const el = $("#colabChip"); if (!el) return;
  if (STATIC){ el.style.display="none"; return; }
  if (!C){ el.className="sit cchip"; el.lastChild.textContent="Colab …"; return; }
  const n = (C.sessions||[]).length, o = (C.orphans||[]).length;
  el.className = "sit cchip" + (o?" warn":n?" live":"") + (location.hash==="#/colab"?" on":"");
  el.lastChild.textContent = !C.ok ? "Colab 不可用" : o ? `Colab · ${o} 个未登记运行时` :
    n ? `Colab · ${n} 个运行中 · ${C.sessions.map(s=>s.kind.split(" ")[1]||s.kind).join("/")}` : "Colab 空闲";
}
/* where the Colab panel shows: a topic page shows its own running sessions; the home page shows running
   sessions and unregistered runtimes only; the full panel (connection ledger, run parameters) is #/colab */
function colabPanel(only, mode){
  if (STATIC || !C) return "";
  let ss = C.sessions || []; if (only) ss = ss.filter(s=>s.project===only);
  const orphans = C.orphans || [], finished = C.finished || [], full = mode === "full";
  if (only && !ss.length) return "";
  if (mode === "home" && !ss.length && !orphans.length) return "";
  const bal = C.balance!=null ? `<div class="bal"><span><b>${C.balance.toFixed(1)}</b>计算单元余额</span><span><b>${(C.rate||0).toFixed(2)}</b>单元 / 小时</span></div>` : "";
  let h = `<section class="card colab" id="colab"><div class="hd"><h2>Colab 运行状态</h2><small class="sub xs">每 15 秒刷新 · colab CLI</small>${bal}${full?"":`<a class="btn ghost sm" style="margin-left:auto" href="#/colab">连接记录与运行参数 →</a>`}</div>`;
  if (!C.ok) h += `<div class="idle">读取失败：${esc(C.error||"")}</div>`;
  if (!ss.length && C.ok && !orphans.length){
    const f = finished[0];
    h += `<div class="idle">● 没有运行中的运行时，不在计费。${f?`最近一次：<b style="color:var(--ink-deep)">${esc(f.project||"")}</b> · ${esc((f.script||"").split("/").pop())}${f.ended?" · 结束于 "+new Date(f.ended).toLocaleString("zh-CN",{month:"numeric",day:"numeric",hour:"2-digit",minute:"2-digit"}):""}`:""}</div>`;
  }
  h += ss.map(s => {
    const log = s.log.length ? s.log.map(l=>esc(l)).join("\n")
      : s.recent.map(r=>`<span class="dim">${new Date(r.t).toLocaleTimeString("zh-CN",{hour:"2-digit",minute:"2-digit"})}</span> ${r.kind==="exec"?"▸ ":"⇅ "+esc(r.kind)+" "}${esc(r.text)}${r.out?"\n  "+esc(r.out.trim().split("\n").slice(-2).join(" / ")):""}`).join("\n") || '<span class="dim">暂无输出</span>';
    return `<div class="rt"><div>
        <span class="k ${kindCls(s.kind)}">${esc(s.kind)}</span>
        <h3>${esc(s.project || "未登记课题")}</h3>
        <div class="m">会话 <b>${esc(s.name)}</b>${s.script?` · 脚本 <b>${esc(s.script.split("/").pop())}</b>`:""}<br>
          ${s.started?`开机于 ${new Date(s.started).toLocaleTimeString("zh-CN",{hour:"2-digit",minute:"2-digit"})}`:""}${s.project?` · <a href="#/p/${encodeURIComponent(s.project)}">打开课题</a>`:""}</div>
        ${Object.keys(s.env||{}).length?`<div class="m" style="margin-top:4px">参数 ${Object.entries(s.env).map(([k,v])=>`<span class="envtag">${esc(k.replace(/^BIOFLOW_/,""))}=${esc(v)}</span>`).join("")}</div>`:""}
        <div class="timer" data-start="${esc(s.started||"")}">${fmtMin(s.minutes)}<small>已运行</small></div>
        <button class="stopbtn" data-stop="${esc(s.name)}">■ 停止并释放</button></div>
      <div><div class="sub" style="font-size:12px;margin-bottom:6px">${s.log.length?"运行日志（最近几行）":"最近执行的单元"}</div><div class="logbox">${log}</div></div></div>`;
  }).join("");
  if (!only) h += orphans.map(o => `<div class="orph"><b>未登记的运行时</b>${esc(o.kind)} · ${esc(o.endpoint)}<span class="sub xs">仍在计费，但没有会话名（常见于中断的 colab new），colab stop 停不掉</span>
      <button class="stopbtn" style="margin:0 0 0 auto" data-release="1">释放</button></div>`).join("");
  if (full) h += ledgerBlock() + paramsBlock();
  return h + `</section>`;
}
function colabWant(){
  if (location.hash === "#/colab") return colabPanel(null, "full");
  const p = current(); if (p) return colabPanel(p.name);
  return colabPanel(null, "home");
}
function colabPage(){
  $("#crumb").innerHTML = `/ <a href="#/">全部项目</a> / Colab`;
  document.title = "Colab · BioFlow";
  $("#app").innerHTML = `<section class="hero"><div class="eyebrow">Colab</div><h1>Colab 运行</h1>
    <p>运行时、连接记录和运行参数。分析在 Colab 上跑（优先 v5e1 TPU），命令由 agent 或你在终端执行；这里只看状态、复制命令。</p></section>`
    + (STATIC ? `<div class="card sec empty">只读快照没有 Colab 状态。</div>` : C ? colabPanel(null, "full") + envSection("full") : `<div class="card sec empty">读取 Colab 状态中…</div>`);
}
/* connection ledger: every `colab_monitor new` attempt, bucketed by the viewer's local hour */
const RES_ZH = {ok:"连上", timeout:"超时", failed:"失败"};
function ledgerBlock(){
  const A = C.allocations; if (!A || !A.recent.length)
    return `<div class="ledger"><h4>连接记录</h4><div class="sub s125">还没有记录。用 <code>python -m bioflow.colab_monitor new bf</code> 申请运行时（G4 等 3 分钟，拿不到换 v5e1），每次申请都会记在这里。</div></div>`;
  let h = `<div class="ledger"><h4>连接记录 <small class="sub" style="font-weight:400;font-size:12px">谷歌不公开实时余量，这里是我们自己每次申请的结果</small></h4>`;
  for (const [acc, a] of Object.entries(A.summary)){
    const rec = A.recent.filter(r=>r.accel===acc).slice(-20);
    h += `<div class="row"><span class="k ${/^v5|^v6/i.test(acc)?"tpu":"gpu"}" style="display:inline-block;font-size:12px;font-weight:600;padding:2px 10px;border-radius:7px;color:white;background:${/^v5|^v6/i.test(acc)?"var(--accent)":"var(--ok)"}">${esc(acc)}</span>
      <span>共 <b>${a.attempts}</b> 次 · 连上 <b>${a.ok}</b> · 超时 <b>${a.timeout}</b>${a.failed?` · 失败 <b>${a.failed}</b>`:""}</span>
      <span>${a.median_wait!=null?`连上的中位等待 <b>${Math.round(a.median_wait)}</b> 秒，最长 ${Math.round(a.max_wait)} 秒`:""}</span>
      <span class="dots" title="最近 ${rec.length} 次，左旧右新">${rec.map(r=>`<i class="${esc(r.result)}" title="${new Date(r.t).toLocaleString("zh-CN",{month:"numeric",day:"numeric",hour:"2-digit",minute:"2-digit"})} · ${RES_ZH[r.result]||r.result} · ${Math.round(r.seconds)} 秒"></i>`).join("")}</span></div>`;
  }
  const g = A.recent.filter(r=>r.accel==="G4");
  if (g.length){
    const B = [["凌晨",0,6],["上午",6,12],["下午",12,18],["晚上",18,24]].map(([n,a,b]) => {
      const x = g.filter(r=>{ const hr = new Date(r.t).getHours(); return hr>=a && hr<b; });
      const ok = x.filter(r=>r.result==="ok").length;
      return `<div>${n} ${a}–${b} 点<b>${x.length?Math.round(100*ok/x.length)+"%":"—"}</b>${x.length?`${ok}/${x.length} 次连上`:"没有记录"}</div>`;
    }).join("");
    h += `<div class="sub note">G4 按时段（本机时间）</div><div class="hours">${B}</div>`;
  }
  return h + `</div>`;
}
/* run parameters: pick options, copy the command; the agent or a terminal runs it */
const PF = {session:"bf", script:"notebooks/run_plan.py", project:"", quick:true, data:"", skip:false, extra:""};
function runCmd(){
  const q = v => /^[\w.\/:=@+-]+$/.test(v) ? v : `'${v.replace(/'/g,"'\\''")}'`;
  let c = `python -m bioflow.colab_monitor run ${q(PF.session||"bf")} ${q(PF.script||"notebooks/run_plan.py")}`;
  if (PF.project) c += ` --project ${q(PF.project)}`;
  if (PF.quick) c += " --quick";
  if (PF.data) c += ` --data ${q(PF.data)}`;
  if (PF.skip) c += " --skip-install";
  for (const kv of PF.extra.split(/\n+/).map(x=>x.trim()).filter(x=>x.includes("="))) c += ` --env ${q(kv)}`;
  return c + " --log $W/run.log";
}
function paramsBlock(){
  const P = (C.params||[]), help = k => esc((P.find(x=>x.key===k)||{}).help||"");
  if (!PF.project && S && S.projects.length) PF.project = (current()||S.projects[0]).name;
  const opts = (S?S.projects:[]).map(p=>`<option ${p.name===PF.project?"selected":""}>${esc(p.name)}</option>`).join("");
  return `<div class="params"><h4>运行参数 <small class="sub" style="font-weight:400;font-size:12px">选好后复制命令，交给 agent 或在终端里运行（先用 new 申请运行时、上传代码）</small></h4>
    <div class="f">
      <label title="${help("BIOFLOW_PROJECT")}">课题 <select data-pf="project">${opts}</select></label>
      <label title="${help("BIOFLOW_QUICK")}"><input type="checkbox" data-pf="quick" ${PF.quick?"checked":""}> 轻量试跑</label>
      <label title="${help("BIOFLOW_SKIP_INSTALL")}"><input type="checkbox" data-pf="skip" ${PF.skip?"checked":""}> 跳过安装</label>
      <label title="${help("BIOFLOW_DATA")}">数据目录 <input type="text" data-pf="data" value="${esc(PF.data)}" placeholder="空着 = 自动下载" size="18"></label>
      <label>会话 <input type="text" data-pf="session" value="${esc(PF.session)}" size="5"></label>
      <label>脚本 <input type="text" data-pf="script" value="${esc(PF.script)}" size="20"></label>
      <label title="每行一个 KEY=VALUE">其他 <input type="text" data-pf="extra" value="${esc(PF.extra)}" placeholder="KEY=VALUE" size="14"></label>
    </div>
    <pre id="runCmd">${esc(runCmd())}</pre>
    <button class="stopbtn" style="color:var(--ink-deep);border-color:var(--line)" data-copycmd="1">复制命令</button>
    <span class="sub" style="font-size:12px;margin-left:8px">${PF.quick?"轻量：抽样细胞、少样本":"全量运行，会花更多计算单元"}</span></div>`;
}
document.addEventListener("input", e => {
  const el = e.target.closest("[data-pf]"); if (!el) return;
  PF[el.dataset.pf] = el.type==="checkbox" ? el.checked : el.value;
  const pre = $("#runCmd"); if (pre) pre.textContent = runCmd();
  if (el.type==="checkbox"){ const n = el.closest(".params").querySelector("[data-copycmd]+span"); if (n) n.textContent = PF.quick?"轻量：抽样细胞、少样本":"全量运行，会花更多计算单元"; }
});
document.addEventListener("click", async e => {
  if (!e.target.closest("[data-copycmd]")) return;
  try{ await navigator.clipboard.writeText(runCmd()); toast("已复制"); }catch(_){ toast("复制失败，请手动选中"); }
});
async function loadColab(){
  if (STATIC || colabLoading) return;
  colabLoading = true;
  try{ const r = await fetch("/api/colab"); C = await r.json(); }catch(e){ C = {ok:false,error:"服务未连接",sessions:[],orphans:[],finished:[]}; }
  finally{ colabLoading = false; }
  colabChip();
  if (/^#\/kb|^#\/lib|^#\/g\/|^#\/studio/.test(location.hash) || route().step || route().run || route().trace || route().fig) return;
  const box = $("#colab");
  if (box && box.contains(document.activeElement) && document.activeElement.matches("input,select")) return;
  const want = colabWant();
  if (box && want){ const t = document.createElement("div"); t.innerHTML = want; box.replaceWith(t.firstElementChild); }
  else if (!box && want) render(); else if (box && !want) box.remove();
}
setInterval(()=>document.querySelectorAll(".timer[data-start]").forEach(el=>{ if(!el.dataset.start) return;
  const m=(Date.now()-new Date(el.dataset.start))/60000; el.firstChild.textContent=fmtMin(m); }), 20000);
document.addEventListener("click", async e => {
  const st = e.target.closest("[data-stop]"), rl = e.target.closest("[data-release]");
  if (!st && !rl) return;
  if (STATIC || (S && S.readonly)){ toast("只读模式，不能操作 Colab"); return; }
  const msg = st ? `停止 Colab 会话「${st.dataset.stop}」？\n正在跑的分析会中断，未取回的结果会丢失。` : "释放所有未登记的运行时？它们上面的内容会丢失。";
  if (!confirm(msg)) return;
  (st||rl).disabled = true; (st||rl).textContent = "处理中…";
  const r = await fetch(st ? "/api/colab/stop" : "/api/colab/release", {method:"POST", headers:{"Content-Type":"application/json"},
    body: JSON.stringify(st ? {name: st.dataset.stop} : {})});
  const j = await r.json(); if (j.colab) C = j.colab; toast(r.ok ? (st ? "已停止" : "已释放") : "失败：" + (j.error||r.status)); render(); colabChip();
});

/* ---------------- step detail page ---------------- */
const PARAM_ZH = {
  nmads:"总 UMI、基因数离群判定的 MAD 倍数（越大越宽松）", nmads_mt:"线粒体比例离群判定的 MAD 倍数", max_pct_mt:"线粒体比例上限（%）；auto = 中位数 + 3 MAD，限制在上下限之间",
  min_cells_per_gene:"基因至少在多少个细胞中检出才保留", mt_prefixes:"线粒体基因名前缀", auto_mt_floor:"auto 模式线粒体上限的下限（%）", auto_mt_ceiling:"auto 模式线粒体上限的上限（%）",
  warn_removed_frac:"某样本被删比例超过此值时报警", sample_key:"样本列名（obs）", remove:"是否直接删除双细胞", seed:"随机种子",
  target_sum:"每个细胞归一化到的总计数", n_top_genes:"高变基因数", batch_key:"批次列名（按批次选高变基因）", n_comps:"主成分数",
  resolution:"Leiden 聚类分辨率（越大簇越多）", n_neighbors:"邻居图的近邻数", use_rep:"建图用的降维结果", markers:"marker 基因集（必填：dict {cell_type: [genes]}、library:<id> 或 .gmt 文件）",
  min_score:"marker 得分低于此值记为 Unknown", group_key:"按哪一列分组做差异", condition_key:"处理组列名", ref_level:"对照组", alpha:"显著性阈值（校正后 P）",
  lfc_threshold:"log2FC 阈值", min_cells:"每个样本×细胞类型最少细胞数，少于则不进伪批量", coord_type:"空间坐标类型（grid = Visium 六边形）",
  n_neighs:"空间邻居数", cluster_key:"空间统计用的分群列", n_perms:"置换检验次数", n_latent:"scVI 隐变量维数", max_epochs:"最大训练轮数",
  groupby:"按哪一列做细胞通讯", resource_name:"配体-受体数据库", expr_prop:"配体/受体至少在多少比例细胞中表达", reference:"单细胞参考数据", labels_key:"参考中的细胞类型列",
  model:"CellTypist 模型", majority_voting:"是否按簇多数投票", groups_key:"PAGA 分组列", root_group:"拟时序起点群",
  "pseudobulk_deseq2.reference":"对照组（DESeq2 参考水平）", "pseudobulk_deseq2.treated":"处理组", "pseudobulk_deseq2.min_counts":"伪批量样本的最少总计数",
  "bulk_deseq2.reference":"对照组（DESeq2 参考水平）", "bulk_deseq2.treated":"处理组",
  "bulk_wilcoxon.reference":"对照组", "bulk_wilcoxon.treated":"处理组",
  "limma_moderated_t.reference":"对照组", "limma_moderated_t.treated":"处理组",
  "pseudobulk_deseq2.min_reps":"每组至少几个生物学重复才做差异", "pseudobulk_deseq2.min_count":"基因过滤：单样本最少计数", "pseudobulk_deseq2.min_total_count":"基因过滤：所有样本合计最少计数",
  "pseudobulk_deseq2.top_genes":"火山图上标注的基因数", "pseudobulk_deseq2.exclude":"不做差异的细胞类型",
};
let DETAIL = {key:null, data:null, tab:{}};
const fmtV = v => v===null||v===undefined ? "—" : typeof v==="object" ? JSON.stringify(v) : String(v);
const KW = new Set("def return import from as if elif else for in not and or with try except raise class None True False lambda is while yield pass continue break global assert".split(" "));
function hl(code){
  // one-pass tokenizer: triple and single quoted strings, comments, identifiers
  const re = /("""[\s\S]*?"""|'''[\s\S]*?'''|"(?:\\.|[^"\\\n])*"|'(?:\\.|[^'\\\n])*'|#[^\n]*|[A-Za-z_]\w*)/g;
  let out = "", last = 0, prevDef = false, m;
  while ((m = re.exec(code))){
    out += esc(code.slice(last, m.index)); const t = m[0];
    if (t[0] === "#") out += `<span class="cm">${esc(t)}</span>`;
    else if (t[0] === '"' || t[0] === "'") out += t.split("\n").map(x=>`<span class="st">${esc(x)}</span>`).join("\n");
    else if (KW.has(t)) out += `<span class="kw">${t}</span>`;
    else out += prevDef ? `<span class="df">${t}</span>` : t;
    prevDef = t === "def" || t === "class";
    last = m.index + t.length;
  }
  out += esc(code.slice(last));
  return out.split("\n").map(l=>`<div>${l||" "}</div>`).join("");
}
async function stepPage(p, ds, step){
  const key = `${p.name}|${ds}|${step}`;
  if (DETAIL.key !== key){
    DETAIL.key = key; DETAIL.data = null;
    $("#app").innerHTML = `<section class="phead"><div><a class="back" href="#/p/${encodeURIComponent(p.name)}">← ${esc(p.topic)}</a><h1 style="margin-top:12px">加载中…</h1></div></section>`;
    if (STATIC){ $("#app").innerHTML += `<div class="card sec empty">只读快照没有步骤详情，请用 python -m bioflow notebook 打开。</div>`; return; }
    try{ DETAIL.data = await (await fetch(`/api/step?project=${encodeURIComponent(p.name)}&dataset=${encodeURIComponent(ds)}&step=${step}`)).json(); }
    catch(e){ $("#app").innerHTML += `<div class="card sec empty">读取失败</div>`; return; }
  }
  const d = DETAIL.data; if (!d) return;
  DETAIL.pname = p.name;
  const row = (p.progress.datasets[ds]||[]).find(r=>r.step===d.row.step) || d.row;
  $("#crumb").innerHTML = `/ <a href="#/">全部项目</a> / <a href="#/g/${encodeURIComponent(p.program)}">${esc(p.program)}</a> / <a href="#/p/${encodeURIComponent(p.name)}">${esc(p.kind==="main"?"主课题":p.folder)}</a> / ${esc(ds)} / ${esc(row.label)}`;
  document.title = `${row.label} · ${ds} · BioFlow`;
  let h = `<section class="phead"><div style="flex:1;min-width:300px"><a class="back" href="#/p/${encodeURIComponent(p.name)}">← ${esc(p.topic)}</a>
    <div class="eyebrow" style="margin-top:14px">${esc(ds)} · 步骤 ${row.step.slice(0,2)}</div><h1>${esc(row.label)}</h1>
    <div class="stbar">${["done","running","waiting","todo","failed","skip"].map(s=>`<button class="${s===row.status?"on":""}" data-setstatus="${s}" data-ds="${esc(ds)}" data-step="${row.step}"><i class="cell s-${s}" style="height:10px;width:10px;border-radius:3px;cursor:pointer"></i>${STEP_STATUS_ZH[s]}</button>`).join("")}</div>
    <div class="meta" style="margin-top:12px">${row.updated?`<span>更新 <b>${esc(row.updated)}</b></span>`:""}${row.method?`<span>方法 <b>${esc(row.method)}</b></span>`:""}${row.note?`<span>备注 <b>${esc(row.note)}</b></span>`:""}</div></div></section>`;
  if (row.step === "10_report"){
    h += `<section class="card sec"><div class="hd"><h2>分析报告 <small>report/report.md</small></h2></div>
      <div class="row" style="justify-content:space-between;flex-wrap:wrap;gap:10px">
        <span class="sub">${p.has_report?"已生成完整分析报告，支持在线图文阅读、数值/方向/单位核验与文件下载。":"还没有生成 report/report.md，可在报告页起草或运行 <code>bioflow report draft</code>。"}</span>
        <a class="btn sm" href="#/p/${encodeURIComponent(p.name)}/report">${p.has_report?"查看分析报告":"前往报告页起草"}</a>
      </div></section>`;
  }
  if (!d.cards.length) h += `<div class="card sec">${d.other_methods.length
      ? `这一步用的是 <b>${esc(d.other_methods.join("、"))}</b>，不是方法卡片，没有登记阈值和代码。具体做法写在分析脚本里（notebooks/ 或 results/figures/scripts/），备注见上。`
      : `这一步还没有运行记录。跑过方法卡片后，这里会显示它的阈值、适用条件、注意事项和代码。`}</div>`;
  h += d.cards.map(c => cardBlock(c, "step")).join("");
  $("#app").innerHTML = h;
}
document.addEventListener("click", e => { const t = e.target.closest("[data-tab]"); if (!t) return;
  DETAIL.tab[t.dataset.card] = t.dataset.tab; render(); });

/* ---------------- reproducibility: runs and lineage ---------------- */
const KIND_ZH = {figure:"图", plot_data:"绘图数据", table:"结果表", summary:"汇总", caption:"图注", file:"文件"};
const CMP_ZH = {identical:"完全相同", same_numbers:"数值相同", same_data:"图的数据相同", differs:"不同", only_a:"只在上一次", only_b:"只在这一次"};
const shortSha = c => c && c.commit ? c.commit.slice(0,8) + (c.dirty ? "*" : "") : "未知";
const accel = a => a && (a.gpu || a.tpu) ? (a.gpu || a.tpu) : "CPU";
const tstr = t => { const d = t ? new Date(t) : null; if (!d || isNaN(d)) return t||"";  // UTC in the files, local time on the page
  const z = n => String(n).padStart(2,"0"); return `${d.getFullYear()}-${z(d.getMonth()+1)}-${z(d.getDate())} ${z(d.getHours())}:${z(d.getMinutes())}:${z(d.getSeconds())}`; };
const fsize = b => b >= 1e9 ? (b/1e9).toFixed(1)+" GB" : b >= 1e6 ? (b/1e6).toFixed(1)+" MB" : (b/1e3).toFixed(1)+" KB";
const shortV = (v, n=60) => { const t = fmtV(v); return t.length > n ? t.slice(0, n-1) + "…" : t; };
function runsSection(p){
  const R = p.runs || [];
  return `<section class="card sec"><div class="hd"><h2>运行记录 <small>可复现 · results/runs</small></h2></div>${R.length ? `<div class="hscroll"><table class="ptab"><thead><tr><th>运行</th><th>状态</th><th>种子</th><th>代码版本</th><th>环境</th><th>产出</th></tr></thead><tbody>
    ${R.map(r=>`<tr><td><a href="#/p/${encodeURIComponent(p.name)}/run/${encodeURIComponent(r.id)}">${esc(tstr(r.started).slice(0,16))}</a><div class="sub xxs">${esc(r.kind==="plan"?"bioflow run":"脚本")}${r.quick?" · 轻量":""}</div></td>
      <td>${esc({done:"完成",running:"进行中",failed:"失败"}[r.status]||r.status)}</td><td class="v">${esc(r.seed ?? "未设")}</td>
      <td class="v">${esc((r.code||{}).bioflow||"")} ${esc(shortSha(r.code))}</td><td class="sub xs">Python ${esc(r.python)} · ${esc(accel(r.accelerator))}${r.colab?" · Colab":""}</td>
      <td class="v">${r.n_outputs ?? "—"}</td></tr>`).join("")}</tbody></table></div>
    <div class="sub note">每次运行都记下种子、代码版本（git 提交）、Python 和全部软件包版本、输入文件校验值。点开一次运行可以和上一次比对结果；* 表示运行时代码有未提交的改动。</div>`
    : `<div class="empty">还没有运行记录。用 bioflow run 跑方案（或脚本里先调用 provenance.start_run）后，这里会出现每次运行的环境和产出。</div>`}</section>`;
}
let PROV = {key:null, data:null};
async function provFetch(key, url){
  if (PROV.key !== key){ PROV = {key, data:null};
    try{ PROV.data = await (await fetch(url)).json(); }catch(e){ PROV.data = {error:"读取失败"}; } }
  return PROV.data;
}
function provHead(p, title, eyebrow){
  $("#crumb").innerHTML = `/ <a href="#/">全部项目</a> / <a href="#/g/${encodeURIComponent(p.program)}">${esc(p.program)}</a> / <a href="#/p/${encodeURIComponent(p.name)}">${esc(p.kind==="main"?"主课题":p.folder)}</a> / ${esc(title)}`;
  document.title = `${title} · BioFlow`;
  return `<section class="phead"><div style="flex:1;min-width:300px"><a class="back" href="#/p/${encodeURIComponent(p.name)}">← ${esc(p.topic)}</a>
    <div class="eyebrow" style="margin-top:14px">${esc(eyebrow)}</div><h1>${esc(title)}</h1></div></section>`;
}
async function runPage(p, rid){
  if (STATIC){ $("#app").innerHTML = `<div class="card sec empty">只读快照没有运行详情，请用 python -m bioflow notebook 打开。</div>`; return; }
  if (PROV.key !== "run|"+p.name+"|"+rid) $("#app").innerHTML = `<section class="phead"><h1>加载中…</h1></section>`;
  const r = await provFetch("run|"+p.name+"|"+rid, `/api/run?project=${encodeURIComponent(p.name)}&id=${encodeURIComponent(rid)}`);
  if (!r || r.error){ $("#app").innerHTML = `<div class="card sec empty">没有找到这次运行</div>`; return; }
  const e = r.env||{}, c = e.code||{}, link = f => `#/p/${encodeURIComponent(p.name)}/trace/${encodeURIComponent(f)}`;
  let h = provHead(p, `运行 ${tstr(r.started).slice(0,16)}`, `${r.id} · ${r.kind==="plan"?"bioflow run":"脚本"}`);
  const kv = [["状态", {done:"完成",running:"进行中",failed:"失败"}[r.status]||r.status], ["随机种子", r.seed ?? "未设定（脚本没有调用 provenance.start_run）"],
    ["已设种子", (r.seeded||[]).join("、")||"—"], ["耗时", r.runtime_min!=null?`${r.runtime_min} 分钟`:"—"], ["轻量运行", r.quick?"是（抽样）":"否"],
    ["BioFlow", `${c.bioflow||"?"} · 提交 ${shortSha(c)}${c.dirty?"（运行时有未提交的改动，按提交号不能完全重现）":""}`],
    ["Python", `${e.python||"?"} · ${e.os||""}`], ["算力", `${accel(e.accelerator)}${e.colab?" · Colab "+(e.colab===true?"":e.colab):""} · ${e.cpus||"?"} 核`],
    ["线程设置", Object.entries(e.threads||{}).map(([k,v])=>`${k}=${v}`).join(" ")||"默认"], ["方案校验值", r.plan_sha256?r.plan_sha256.slice(0,16)+"…":"—"],
    ["命令", (r.argv||[]).join(" ")]];
  h += `<section class="card sec"><div class="hd"><h2>环境</h2></div><table class="ptab"><tbody>${kv.map(([k,v])=>`<tr><td style="width:120px;color:var(--muted)">${k}</td><td class="v">${esc(v)}</td></tr>`).join("")}</tbody></table>
    <div class="sub" style="font-size:12px;margin-top:10px">锁定文件在 ${esc(r.path)}/：requirements.txt（分析用包，pip install -r 可重建环境）、freeze.txt（全部 ${e.n_packages||"?"} 个包）、plan.yaml（当时的方案）。
    重跑并自动比对：<code>python -m bioflow repro rerun ${esc(p.name)} ${esc(r.id)}</code></div></section>`;
  const en = r.env_now||{};
  h += `<section class="card sec"><div class="hd"><h2>和现在的环境比 <small>本机正在运行笔记本的 Python</small></h2></div>${Object.keys(en).length ? `<table class="ptab"><thead><tr><th>项目</th><th>当时</th><th>现在</th></tr></thead><tbody>
    ${en.python?`<tr><td>Python</td><td class="v">${esc(en.python[0])}</td><td class="v">${esc(en.python[1])}</td></tr>`:""}
    ${en.code?`<tr><td>BioFlow</td><td class="v">${esc(en.code[0])}</td><td class="v">${esc(en.code[1])}</td></tr>`:""}
    ${Object.entries(en.packages||{}).map(([k,[o,n]])=>`<tr><td class="k">${esc(k)}</td><td class="v">${esc(o||"没装")}</td><td class="v">${esc(n||"没装")}</td></tr>`).join("")}</tbody></table>
    <div class="sub note">在 Colab 上跑的运行和本机环境本来就不同，这里只是提示；要重现，按 requirements.txt 装包。</div>` : `<div class="empty">和现在的环境一致。</div>`}</section>`;
  const cm = r.compare;
  if (cm) h += `<section class="card sec"><div class="hd"><h2>和上一次运行比对 <small><a href="#/p/${encodeURIComponent(p.name)}/run/${encodeURIComponent(cm.a)}">${esc(cm.a)}</a></small></h2></div>
    <p style="margin:0 0 8px"><b style="color:${cm.reproduced?"var(--ok)":"var(--bad)"}">${cm.reproduced?"结果一致，可复现":"结果有差异"}</b> · ${Object.entries(cm.count).map(([k,v])=>`${CMP_ZH[k]||k} ${v}`).join(" · ")}
    ${cm.seed[0]!==cm.seed[1]?` · 种子不同（${esc(cm.seed[0])} → ${esc(cm.seed[1])}）`:""}${cm.plan_same?"":" · 方案改过"}</p>
    ${Object.keys(cm.env||{}).length?`<div class="sub s125">环境变化：${esc(Object.entries(cm.env).map(([k,v])=>k==="packages"?Object.entries(v).map(([a,[o,n]])=>`${a} ${o}→${n}`).join("，"):`${k} ${JSON.stringify(v[0])}→${JSON.stringify(v[1])}`).join("；"))}</div>`:""}
    ${cm.files.filter(f=>!["identical","same_numbers","same_data"].includes(f.result)).slice(0,30).map(f=>`<div class="sub s125">${esc(CMP_ZH[f.result]||f.result)}：<a href="${link(f.path)}">${esc(f.path)}</a></div>`).join("")}</section>`;
  h += `<section class="card sec"><div class="hd"><h2>输入文件 <small>${(r.inputs||[]).length} 个</small></h2></div>${(r.inputs||[]).length?`<table class="ptab"><thead><tr><th>数据集</th><th>文件</th><th>大小</th><th>sha256</th></tr></thead><tbody>
    ${r.inputs.map(i=>`<tr><td>${esc(i.dataset)}</td><td>${i.url?`<a href="${esc(i.url)}" target="_blank">${esc(i.file)}</a>`:esc(i.file)}${i.reused_from?`<div class="sub xxs">经共用数据 ${esc(i.reused_from.producer)}</div>`:""}</td><td class="v">${fsize(i.bytes)}</td><td class="v">${esc(i.sha256.slice(0,16))}…</td></tr>`).join("")}</tbody></table>`:`<div class="empty">这次运行没有下载或读入文件。</div>`}</section>`;
  h += `<section class="card sec"><div class="hd"><h2>计算步骤 <small>${(r.steps||[]).length} 步</small></h2></div>${(r.steps||[]).length?`<table class="ptab"><thead><tr><th>数据集</th><th style="white-space:nowrap">步骤</th><th>方法卡</th><th>卡片版本</th><th style="white-space:nowrap">状态</th><th>参数</th></tr></thead><tbody>
    ${r.steps.map(s=>`<tr><td>${esc(s.dataset)}</td><td>${esc((s.slot||"").slice(0,2))}</td><td><a href="#/kb/m/${encodeURIComponent(s.card)}">${esc(s.card)}</a>${s.reused_from?`<div class="sub xxs">复用 ${esc(s.reused_from.producer)}</div>`:""}</td>
      <td class="v">${esc((s.card_version||{}).status||"")} · ${esc((s.card_version||{}).code||"")}</td><td style="white-space:nowrap">${esc({done:"完成",failed:"失败"}[s.status]||s.status)}</td>
      <td class="v" style="font-size:11.5px">${esc(Object.entries(s.params||{}).map(([k,v])=>`${k}=${shortV(v)}`).join(" "))}</td></tr>`).join("")}</tbody></table>`:`<div class="empty">没有方法卡步骤。</div>`}</section>`;
  const outs = r.outputs||[];
  h += `<section class="card sec"><div class="hd"><h2>产出 <small>${outs.length} 个文件</small></h2></div>${outs.length?`<table class="ptab"><thead><tr><th>文件</th><th>类型</th><th>数据集</th><th>sha256</th></tr></thead><tbody>
    ${outs.map(o=>`<tr><td class="k"><a href="${link(o.path)}">${esc(o.path.replace(/^results\//,""))}</a></td><td>${esc(KIND_ZH[o.kind]||o.kind)}</td><td>${esc(o.dataset)}</td><td class="v">${esc(o.sha256.slice(0,12))}…</td></tr>`).join("")}</tbody></table>`:`<div class="empty">没有记录到产出。</div>`}</section>`;
  const rf = r.reflection;
  if (rf && ((rf.entries||[]).length || (rf.attempts||[]).length)){
    const es = rf.entries||[], at = rf.attempts||[];
    h += `<section class="card sec"><div class="hd"><h2>反思与重试 <small>${esc(rf.reviewer||"bioflow.reflect")}</small></h2></div>`;
    if (es.length) h += `<table class="ptab"><thead><tr><th>数据集</th><th>类别</th><th>问题与原因</th><th>处理与结果</th></tr></thead><tbody>
      ${es.map(x=>`<tr><td>${esc(x.dataset)}</td><td>${esc(x.category)}</td><td><b>${esc(x.cause_key)}</b><div class="sub xs">${esc(x.issue)}</div></td><td>${esc(x.action)}<div class="sub xs">${esc(x.outcome)}${x.retry_used?` · 重试 ${x.retry_used} 次`:""}${x.helped===true?" · 已改善":x.helped===false?" · 未改善":""}</div></td></tr>`).join("")}</tbody></table>`;
    if (at.length) h += `<div class="sub note">本次尝试记录：${at.map(a=>`#${a.attempt} ${esc(a.dataset)} (${esc(a.trigger)} → ${esc(a.outcome)})`).join("；")}</div>`;
    h += `</section>`;
  }
  $("#app").innerHTML = h;
}
function traceNode(p, n, top){
  const link = f => `#/p/${encodeURIComponent(p.name)}/trace/${encodeURIComponent(f)}`;
  const kind = KIND_ZH[n.kind] || "文件";
  const isImg = /\.png$/i.test(n.path) && n.path.startsWith("results/figures/") && !n.path.includes("/plot_data/");
  let h = `<section class="card sec" style="${top?"":"margin-left:0"}"><div class="hd"><h2>${esc(kind)} <small>${top?esc(n.path):`<a href="${link(n.path)}">${esc(n.path)}</a>`}</small></h2></div>`;
  if (isImg && top) h += `<img src="/fig/${encodeURIComponent(p.name)}/${encodeURIComponent(n.path.split("/").pop())}" style="max-width:100%;max-height:340px;border:1px solid var(--line);border-radius:10px;margin-bottom:12px">`;
  if (!n.recorded){ return h + `<div class="empty">${esc(n.note||"没有记录")}</div></section>`; }
  const r = n.run||{};
  if (n.note) h += `<div class="box no" style="margin-bottom:10px">⚠ ${esc(n.note)}</div>`;
  h += `<div class="meta"><span>运行 <a href="#/p/${encodeURIComponent(p.name)}/run/${encodeURIComponent(r.id)}"><b>${esc(tstr(r.started).slice(0,16))}</b></a></span><span>种子 <b>${esc(r.seed ?? "未设")}</b></span>
    <span>BioFlow <b>${esc((r.code||{}).bioflow||"")} ${esc(shortSha(r.code))}</b></span><span>Python <b>${esc(r.python)}</b> · ${esc(accel(r.accelerator))}</span>
    ${n.dataset?`<span>数据集 <b>${esc(n.dataset)}</b></span>`:""}<span>sha256 <b>${esc((n.recorded_sha256||"").slice(0,12))}…</b></span></div>`;
  if (n.reused_from) h += `<div class="sub" style="font-size:12.5px;margin-top:6px">复用共用数据：由 ${esc(n.reused_from.producer)} 算出（设置签名 ${esc(n.reused_from.sig)}）</div>`;
  if (n.fingerprint) h += `<div class="sub" style="font-size:12.5px;margin-top:6px">${n.fingerprint.rows} 行 × ${n.fingerprint.cols.length} 列</div>`;
  const leaf = !(n.from||[]).length;  // a figure: its steps and inputs are listed under each plot-data file
  if (leaf && (n.steps||[]).length) h += `<h4 style="margin:14px 0 6px">算出它的步骤（写出它的一步在最上，往下是这个数据集在它之前依次运行的步骤）</h4><table class="ptab"><thead><tr><th>步骤</th><th>方法卡</th><th>卡片版本</th><th>改过默认值的参数</th></tr></thead><tbody>
    ${n.steps.map(s=>`<tr><td>${esc((s.slot||"").slice(0,2))} ${esc(slotLabel(s.slot))}</td><td><a href="#/kb/m/${encodeURIComponent(s.card)}">${esc(s.card)}</a></td>
      <td class="v">${esc((s.card_version||{}).status||"")} · ${esc((s.card_version||{}).code||"")}</td>
      <td class="v" style="font-size:12px">${Object.keys(s.changed||{}).length?esc(Object.entries(s.changed).map(([k,v])=>`${k}=${shortV(v)}`).join(" ")):'<span class="sub">全部默认</span>'}
      <details><summary class="sub" style="font-size:11.5px;cursor:pointer">全部参数</summary>${esc(Object.entries(s.params||{}).map(([k,v])=>`${k}=${shortV(v, 120)}`).join(" "))}</details></td></tr>`).join("")}</tbody></table>`;
  if (leaf && (n.inputs||[]).length) h += `<h4 style="margin:14px 0 6px">原始输入</h4><table class="ptab"><tbody>${n.inputs.map(i=>`<tr><td>${esc(i.dataset)}</td><td>${i.url?`<a href="${esc(i.url)}" target="_blank">${esc(i.file)}</a>`:esc(i.file)}</td><td class="v">${fsize(i.bytes)}</td><td class="v">sha256 ${esc(i.sha256.slice(0,16))}…</td></tr>`).join("")}</tbody></table>`;
  h += `</section>`;
  if ((n.from||[]).length) h += `<div style="margin:-4px 0 8px 18px;color:var(--muted);font-size:13px">↑ 画这张图读取的绘图数据（${n.from.length} 个）</div>` + n.from.map(c=>traceNode(p, c, false)).join("");
  return h;
}
async function tracePage(p, file){
  if (STATIC){ $("#app").innerHTML = `<div class="card sec empty">只读快照没有溯源页，请用 python -m bioflow notebook 打开。</div>`; return; }
  if (PROV.key !== "trace|"+p.name+"|"+file) $("#app").innerHTML = `<section class="phead"><h1>加载中…</h1></section>`;
  const n = await provFetch("trace|"+p.name+"|"+file, `/api/trace?project=${encodeURIComponent(p.name)}&file=${encodeURIComponent(file)}`);
  if (!n || n.error){ $("#app").innerHTML = `<div class="card sec empty">读取失败</div>`; return; }
  $("#app").innerHTML = provHead(p, file.split("/").pop(), "溯源：数据 → 方法 → 参数 → 运行环境") + traceNode(p, n, true)
    + `<div class="sub xs">命令行同样能看：<code>python -m bioflow trace ${esc(p.name)} ${esc(file)}</code></div>`;
}

/* ---------------- benchmark: scores on data with a known answer (bioflow.bench) ---------------- */
const TIER_ZH = {toy:"预埋信号", trap:"陷阱", public:"公开数据"};
let uiLang = localStorage.getItem("bf.lang") || "zh";
const isEn = () => uiLang === "en";
const cardField = (c, k) => (isEn() && c && c.en && c.en[k] !== undefined) ? c.en[k] : (c && c[k]);
function zhTag(c){
  if (isEn() || !c) return "";
  if (c.zh_state === "missing") return '<span class="tag mute">未翻译</span>';
  if (c.zh_state === "stale") return '<span class="tag warn" title="英文原文已更新">中文已过期</span>';
  return "";
}
function syncLangBtn(){
  document.querySelectorAll("#langToggle [data-lang]").forEach(b=>b.classList.toggle("on", b.dataset.lang===uiLang));
}
document.addEventListener("click", e => {
  const b = e.target.closest("#langToggle [data-lang]"); if (!b) return;
  uiLang = b.dataset.lang === "en" ? "en" : "zh";
  localStorage.setItem("bf.lang", uiLang);
  syncLangBtn(); render();
});
function benchBadge(b){
  if (!b || !b.total) return "";
  const bg = b.grade==="pass" ? "var(--ok)" : b.grade==="fail" ? "var(--bad)" : "var(--na)";
  const word = b.grade==="untested" ? "未跑" : `${b.passed}/${b.total}`;
  return `<span class="badge" style="margin:0;background:${bg}${b.grade==="pass"||b.grade==="fail"?"":";color:var(--ink-deep)"}" title="基准评分 ${esc(b.date||"")}">基准 ${word}</span>`;
}
function benchBox(b){
  if (!b || !(b.cases||[]).length) return `<div class="box"><h4>基准评分</h4><div class="sub s125">这张卡片还没有基准用例。用例写在 card.yaml 的 benchmark 里，代码在 bioflow/bench_cases.py。</div></div>`;
  const rows = b.cases.map(x=>{
    const st = x.ok===true ? `<span style="color:var(--ok)">通过</span>` : x.ok===false ? `<span class="c-bad">未通过</span>` : `<span class="sub">未跑</span>`;
    const ms = Object.entries(x.pass||{}).map(([k,rule])=>{
      const m = (x.metrics||{})[k];
      const lbl = (m && m.label_zh) || (x.pass_labels && x.pass_labels[k]) || (KB && KB.glossary && KB.glossary.metrics && KB.glossary.metrics[k]) || "";
      const metricHtml = (!isEn() && lbl) ? `<span>${esc(lbl)}</span> <code class="sub xs">${esc(k)}</code>` : `<code>${esc(k)}</code>`;
      return `<div>${metricHtml} ${m?`<b>${esc(m.value)}</b>`:"—"} <span class="sub">要求 ${esc(rule)}</span>${m&&!m.ok?` <span class="c-bad">✗</span>`:""}</div>`;
    }).join("");
    const why = isEn() ? (x.why_en || x.why || "") : (x.why || "");
    const tier = isEn() ? (x.tier || "") : (x.tier_zh || TIER_ZH[x.tier] || x.tier || "");
    return `<tr><td><b>${esc(x.case)}</b><div class="sub xs" title="${esc(x.why_en||"")}">${esc(why)}</div>${x.error?`<div style="color:var(--bad);font-size:12px">${esc(x.error)}</div>`:""}</td>
      <td>${esc(tier)}</td><td style="font-size:12.5px">${ms}</td><td>${st}<div class="sub xs">${esc(x.date||"")}</div></td></tr>`;}).join("");
  return `<div class="box"><h4>基准评分 ${benchBadge(b)}</h4>
    <table class="ptab"><thead><tr><th>用例</th><th>层级</th><th>指标</th><th>结果</th></tr></thead><tbody>${rows}</tbody></table>
    <div class="sub note6">玩具数据有预埋答案；陷阱数据专门检查卡片会不会拒绝、报警或保持校准（例如没有真实差异时不应报出显著基因）。重跑：python -m bioflow bench ${esc(b.card||"")}</div></div>`;
}

/* ---------------- shared method-card block (step page + knowledge base) ---------------- */
function cardBlock(c, mode){
  const tab = DETAIL.tab[c.id] || "params";
  const step = mode === "step";
  const keys = [...new Set([...Object.keys(c.defaults||{}), ...Object.keys(c.used||{})])];
  const params = keys.length ? `<table class="ptab"><thead><tr><th>参数</th><th>默认</th>${step?"<th>本次使用</th>":""}<th>含义</th></tr></thead><tbody>
    ${keys.map(k=>{ const dv = fmtV(c.defaults?.[k]), uv = c.used ? fmtV(c.used[k]) : "—", chg = c.used && dv !== uv;
      return `<tr class="${chg?"chg":""}"><td class="k">${esc(k)}${(c.tunable||[]).includes(k)?` <span title="关键可调参数：各课题用过的值见“用过的课题”，命令 bioflow methods --tuning ${esc(c.id)}">★</span>`:""}</td><td class="v">${esc(dv)}</td>${step?`<td class="v used">${esc(uv)}${chg?" ●":""}</td>`:""}<td class="zh">${esc((!isEn()&&c.params_zh&&c.params_zh[k])||PARAM_ZH[c.id+"."+k]||PARAM_ZH[k]||"")}</td></tr>`;}).join("")}</tbody></table>
    ${c.default_notes.length?`<div class="sub" style="font-size:12.5px;margin-top:8px">${c.default_notes.map(esc).join("<br>")}</div>`:""}
    ${step?`<div class="sub note">${c.used?`“本次使用”来自 ${esc(c.used_time)} 的运行记录；● 表示改过默认值。`:"还没有这张卡片的参数记录（升级前跑的步骤只记了方法名），表中为默认值。"}</div>`
          :`<div class="sub note">各课题实际用的值见“用过的课题”。调用时传同名参数即可覆盖默认值：methods.run("${esc(c.id)}", adata, project, 参数=值)。</div>`}`
    : `<div class="empty">这张卡片没有可调参数。</div>`;
  const src = c.source||{};
  const wtu = cardField(c, "when_to_use") || "—", wntu = cardField(c, "when_not_to_use") || "—";
  const pits = cardField(c, "pitfalls") || [], enPits = (c.en && c.en.pitfalls) || [];
  const info = `<div class="two"><div class="box ok" title="${esc(c.en?.when_to_use||"")}"><h4>什么时候用</h4>${esc(wtu)}</div><div class="box no" title="${esc(c.en?.when_not_to_use||"")}"><h4>什么时候不能用</h4>${esc(wntu)}</div></div>
    ${pits.length?`<div class="box"><h4>注意事项</h4><ul class="pit" style="margin:0;padding-left:18px">${pits.map((x,i)=>`<li title="${esc(enPits[i]||"")}">${esc(x)}</li>`).join("")}</ul></div>`:""}
    <div class="two"><div class="box"><h4>输入 / 前提</h4>${(c.inputs||[]).map(esc).join("<br>")}${Object.keys(c.requires).length?`<div class="sub note6">运行前自动检查：${esc(JSON.stringify(c.requires))}</div>`:""}</div>
      <div class="box"><h4>输出</h4>${(c.outputs||[]).map(esc).join("<br>")}</div></div>
    <div class="box"><h4>出处与验证</h4>${esc(src.citation||"")}${src.doi?` · <a href="https://doi.org/${esc(src.doi)}" target="_blank">doi:${esc(src.doi)}</a>`:""}${src.repo?` · <a href="${esc(src.repo)}" target="_blank">代码仓库</a>`:""}
      ${c.receipts.test?`<div class="sub note6">验证测试：${esc(c.receipts.test)}</div>`:""}${c.receipts.verified_on?`<div class="sub xs">${esc(c.receipts.verified_on)}</div>`:""}</div>
    ${benchBox(c.benchmark)}`;
  const tables = (c.tables||[]).length ? c.tables.map(t=>`<div style="margin-bottom:14px"><b style="font-size:13px">${esc(t.name)}</b>
    <div class="hscroll"><table class="mini">${t.rows.map((r,i)=>`<tr>${r.map(x=>i?`<td>${esc(x)}</td>`:`<th>${esc(x)}</th>`).join("")}</tr>`).join("")}</table></div></div>`).join("") : `<div class="empty">没有找到这一步写出的结果表。</div>`;
  const usage = (c.usage||[]).length ? `<table class="ptab"><thead><tr><th>课题</th><th>数据集</th><th>步骤</th><th>状态</th><th>更新</th><th>和默认不同的参数</th></tr></thead><tbody>
    ${c.usage.map(u=>{ const diff = u.params ? Object.entries(u.params).filter(([k,v])=>fmtV(v)!==fmtV(c.defaults?.[k])) : null;
      return `<tr><td><a href="#/p/${encodeURIComponent(u.project)}">${esc(u.topic)}</a></td>
        <td><a href="#/p/${encodeURIComponent(u.project)}/s/${encodeURIComponent(u.dataset)}/${u.step}">${esc(u.dataset)}</a></td><td>${esc(u.label)}</td>
        <td><span class="chip s-${u.status}" style="color:var(--c)"><i></i>${STEP_STATUS_ZH[u.status]||u.status}</span></td><td style="white-space:nowrap">${esc(u.updated)}</td>
        <td class="v" style="font:12px ui-monospace,Menlo,monospace">${diff===null?'<span class="sub">无参数记录</span>':diff.length?diff.map(([k,v])=>`${esc(k)}=${esc(fmtV(v))}`).join("<br>"):'<span class="sub">全部默认</span>'}</td></tr>`;}).join("")}</tbody></table>`
    : `<div class="empty">还没有课题用过这张卡片。</div>`;
  const code = `<div class="sub" style="font-size:12px;margin-bottom:8px">${esc(c.code_path)} · 由 bioflow.methods.run("${esc(c.id)}", …) 调用</div><div class="code">${hl(c.code)}</div>`
    + (c.card_yaml ? `<div class="sub" style="font-size:12px;margin:16px 0 8px">methods/${esc(c.id)}/card.yaml</div><div class="code">${hl(c.card_yaml)}</div>` : "");
  const written = (c.outputs_written||[]).length ? `<table class="ptab"><thead><tr><th>文件</th><th>类型</th><th>sha256</th><th></th></tr></thead><tbody>
    ${c.outputs_written.map(o=>`<tr><td class="k">${esc(o.path.replace(/^results\//,""))}</td><td>${esc(KIND_ZH[o.kind]||o.kind)}</td><td class="v">${esc(o.sha256.slice(0,12))}…</td>
      <td><a href="#/p/${encodeURIComponent(DETAIL.pname||"")}/trace/${encodeURIComponent(o.path)}">溯源</a></td></tr>`).join("")}</tbody></table>
    <div class="sub note">来自运行 <a href="#/p/${encodeURIComponent(DETAIL.pname||"")}/run/${encodeURIComponent(c.outputs_written[0].run)}">${esc(c.outputs_written[0].run)}</a>。每个文件都记了校验值，之后被改动会在溯源页提示。</div>`
    : `<div class="empty">还没有这一步的产出记录（v0.14 之前跑的步骤没有溯源记录，重跑一次即可）。</div>`;
  const tabs = step ? [["params","阈值与参数"],["info","技术说明"],["tables","结果表"],["written",`产出与溯源 · ${(c.outputs_written||[]).length}`],["code","代码"]]
                    : [["params","参数与默认值"],["info","技术说明"],["usage",`用过的课题 · ${(c.usage||[]).length}`],["code","代码与卡片"]];
  const body = {params, info, tables, usage, code, written}[tab] || params;
  return `<section class="card mcard">${step?`<h2 title="${esc(c.en?.title||"")}">${esc(cardField(c,"title"))}<span class="badge ${esc(c.status)}">${STATUS_ZH[c.status]||c.status}</span>${c.default?`<span class="badge" style="background:var(--ink)">默认</span>`:""}${zhTag(c)}</h2>
    <div class="idl"><a href="#/kb/m/${encodeURIComponent(c.id)}" style="color:inherit">${esc(c.id)} · 在方法库中查看 →</a></div>`:""}
    <div class="tabs" style="${step?"":"margin-top:0"}">${tabs.map(([k,l])=>`<button data-tab="${k}" data-card="${esc(c.id)}" class="${k===tab?"on":""}">${l}</button>`).join("")}</div>${body}</section>`;
}

/* ---------------- knowledge base ---------------- */
let KB = null, KBM = {}, kbFilter = {mod:"", status:""};
const STATUS_ZH = {verified:"已验证", contract:"已写代码未验证", draft:"仅想法"};
function md(src){
  const lines = String(src ?? "").replace(/\r/g,"").split("\n"); let out = "", i = 0;
  const emph = x => x
    .replace(/\*\*\*(?=\S)((?:(?!\*\*\*).)*?\S)\*\*\*/g, "<b><em>$1</em></b>")
    .replace(/\*\*(?=\S)((?:(?!\*\*).)*?\S)\*\*/g, "<b>$1</b>")
    .replace(/\*([^\s*](?:[^*\n]*?[^\s*])?)\*/g, "<em>$1</em>");
  const inline = t => {
    const codes = [], links = [];
    let s = String(t ?? "").replace(/\x00/g, "").replace(/``(.+?)``|`([^`]+)`/g, (_, d, c) => {
      codes.push(`<code>${esc(d !== undefined ? d.trim() : c)}</code>`);
      return `\x00C${codes.length - 1}\x00`;
    });
    s = esc(s).replace(/\[([^\]]+)\]\(([^)\s]+)\)/g, (m, a, b) => {
      const html = /^https?:\/\//i.test(b) && !/\x00/.test(b)
        ? `<a href="${b}" target="_blank" rel="noopener noreferrer">${emph(a)}</a>`
        : `<span class="lk">${emph(a)}</span>`;
      links.push(html);
      return `\x00L${links.length - 1}\x00`;
    });
    return emph(s)
      .replace(/\x00L(\d+)\x00/g, (_, idx) => links[Number(idx)])
      .replace(/\x00C(\d+)\x00/g, (_, idx) => codes[Number(idx)]);
  };
  const indentOf = s => s.match(/^[ \t]*/)[0].replace(/\t/g, "    ").length;
  const stripIndent = (s, cols) => {
    let k = 0, c = 0;
    while (k < s.length && c < cols){
      if (s[k] === " "){ k++; c++; }
      else if (s[k] === "\t"){ k++; c += 4; }
      else break;
    }
    return s.slice(k);
  };
  const listMatch = s => s.match(/^([ \t]*)([-*+]|\d+\.)\s+(.*)$/);
  const fenceMatch = s => s.match(/^([ \t]*)(`{3,}(?!.*`)|~{3,})/);
  const hrRe = /^[ \t]*(?:-{3,}|\*{3,}|_{3,})[ \t]*$/;
  const parseList = () => {
    const first = listMatch(lines[i]);
    const baseIndent = indentOf(first[1]);
    const ord = /^\d+\./.test(first[2]);
    const startNum = ord ? parseInt(first[2], 10) : 1;
    const tag = ord ? "ol" : "ul";
    let itemsHtml = "";
    while (i < lines.length){
      let nextI = i;
      while (nextI < lines.length && !lines[nextI].trim()) nextI++;
      if (nextI >= lines.length) break;
      const lm = listMatch(lines[nextI]);
      if (!lm) break;
      const ind = indentOf(lm[1]);
      const isOrd = /^\d+\./.test(lm[2]);
      if (ind !== baseIndent || isOrd !== ord) break;
      i = nextI + 1;
      const itemContentIndent = ind + lm[2].length + 1;
      let segs = [lm[3]], body = "";
      const flushText = () => {
        if (!segs.length) return;
        const txt = inline(segs.join(" "));
        body += body ? `<p>${txt}</p>` : txt;
        segs = [];
      };
      while (i < lines.length){
        const nl = lines[i];
        if (!nl.trim()){
          let j = i;
          while (j < lines.length && !lines[j].trim()) j++;
          if (j < lines.length){
            const jlm = listMatch(lines[j]);
            if (jlm && indentOf(jlm[1]) > baseIndent){ i = j; continue; }
            if (!jlm && indentOf(lines[j]) >= itemContentIndent && !hrRe.test(lines[j])){
              flushText(); i = j; continue;
            }
          }
          break;
        }
        if (hrRe.test(nl)) break;
        const nlm = listMatch(nl);
        if (nlm){
          if (indentOf(nlm[1]) > baseIndent){
            flushText();
            body += parseList();
            continue;
          }
          break;
        }
        const fm = fenceMatch(nl);
        if (fm && indentOf(fm[1]) > baseIndent){
          flushText();
          const fCols = indentOf(fm[1]);
          const ch = fm[2][0], n = fm[2].length, closeRe = new RegExp(`^[ \\t]*${ch}{${n},}\\s*$`);
          const buf = []; i++;
          while (i < lines.length && !closeRe.test(lines[i])) buf.push(stripIndent(lines[i++], fCols));
          if (i < lines.length) i++;
          body += `<div class="code" style="max-height:none;margin:8px 0">${hl(buf.join("\n"))}</div>`;
          continue;
        }
        if (indentOf(nl) > baseIndent){
          segs.push(nl.trim());
          i++;
          continue;
        }
        break;
      }
      flushText();
      itemsHtml += `<li>${body}</li>`;
    }
    const startAttr = ord && startNum !== 1 ? ` start="${startNum}"` : "";
    return `<${tag} class="mdl"${startAttr}>${itemsHtml}</${tag}>`;
  };
  while (i < lines.length){
    let l = lines[i];
    const fm = l.match(/^(`{3,}(?!.*`)|~{3,})/);
    if (fm){
      const ch = fm[1][0], n = fm[1].length, closeRe = new RegExp(`^${ch}{${n},}\\s*$`);
      const buf=[]; i++; while(i<lines.length && !closeRe.test(lines[i])) buf.push(lines[i++]); i++;
      out += `<div class="code" style="max-height:none;margin:10px 0">${hl(buf.join("\n"))}</div>`; continue;
    }
    if (/^<!--/.test(l)){ while(i<lines.length && !/-->/.test(lines[i])) i++; i++; continue; }
    let m = l.match(/^(#{1,6})\s+(.*)/);
    if (m){ const lvl = Math.min(m[1].length+1, 6); out += `<h${lvl} class="mdh">${inline(m[2])}</h${lvl}>`; i++; continue; }
    if (hrRe.test(l)){ out += `<hr class="mdhr">`; i++; continue; }
    if (/^\|/.test(l)){ const rows=[]; while(i<lines.length && /^\|/.test(lines[i])) rows.push(lines[i++]);
      const cells = r => r.replace(/^\||\|$/g,"").split("|").map(x=>x.trim());
      out += `<div class="hscroll"><table class="ptab">${rows.filter(r=>!/^\|[\s:|-]+\|$/.test(r)).map((r,j)=>`<tr>${cells(r).map(x=>j?`<td>${inline(x)}</td>`:`<th>${inline(x)}</th>`).join("")}</tr>`).join("")}</table></div>`; continue; }
    if (listMatch(l)){ out += parseList(); continue; }
    if (/^>\s?/.test(l)){ const b=[]; while(i<lines.length && /^>\s?/.test(lines[i])) b.push(lines[i++].replace(/^>\s?/,""));
      out += `<blockquote class="mdq">${inline(b.join(" "))}</blockquote>`; continue; }
    if (!l.trim()){ i++; continue; }
    const p=[]; while(i<lines.length && lines[i].trim() && !/^(#{1,6}\s|`{3,}(?!.*`)|~{3,}|<!--|\||>)/.test(lines[i]) && !hrRe.test(lines[i]) && !listMatch(lines[i])) p.push(lines[i++]);
    out += `<p>${inline(p.join(" "))}</p>`;
  }
  return `<div class="md">${out}</div>`;
}
async function loadKB(force){
  if (STATIC) return;
  if (!KB || force){ KB = await (await fetch("/api/kb")).json(); }
}
/* knowledge base tabs; the resource library (#/lib) is one of them */
function kbTabs(on){
  const tabs = [["methods",`方法库${KB?" · "+KB.cards.length:""}`],["review",`待审核${KB?" · "+(KB.inbox_count||0):""}`],["memory","记忆检索"],["lessons","经验"],["skills","操作规程"],["style","配色与字体"]];
  return `<div class="tabs" style="margin-top:0">${tabs.map(([k,l])=>`<a href="#/kb/${k}" class="kbt ${k===on?"on":""}">${l}</a>`).join("")}<a href="#/lib" class="kbt ${on==="lib"?"on":""}" title="你上传的基因集、文献和规程文件">资料库</a></div>`;
}
function kbRoute(){ const m = location.hash.match(/^#\/kb(?:\/(m)\/([^/]+)|\/(\w+))?$/); return m ? {method: m[2] && decodeURIComponent(m[2]), tab: m[3] || "methods"} : null; }
function slotLabel(slot){ const s = (S.steps||[]).find(([k])=>k===slot); return s ? s[1] : slot; }
async function kbPage(){
  $("#crumb").innerHTML = `/ <a href="#/kb">知识库</a>`;
  document.title = "知识库 · BioFlow";
  if (STATIC){ $("#app").innerHTML = `<section class="hero"><h1>知识库</h1></section><div class="card sec empty">只读快照没有知识库，请用 python -m bioflow notebook 打开。</div>`; return; }
  if (!KB){ $("#app").innerHTML = `<section class="hero"><h1>知识库</h1><p>加载中…</p></section>`; await loadKB(); }
  const r = kbRoute();
  if (r.method) return kbMethod(r.method);
  let h = `<section class="hero"><div class="eyebrow">Knowledge Base</div><h1>知识库</h1>
    <p>方法卡片、经验和规程都读自本机的 BioFlow 仓库，和 agent 用的是同一份。文献追踪提出的新卡片和经验先进“待审核”，你采纳后才进入方法库，默认方法不会因此改变。</p></section>
    ${kbTabs(r.tab)}`;
  if (r.tab === "methods") h += kbMethods();
  else if (r.tab === "memory"){ h += kbMemory(); setTimeout(initMemoryTab, 0); }
  else if (r.tab === "review"){
    if (!LR){ $("#app").innerHTML = h + `<div class="card sec empty">加载待审核内容…</div>`;
      try { const rr = await fetch("/api/learn"); if (!rr.ok) throw new Error(rr.status); LR = await rr.json(); if (!LR.cards) throw new Error("bad data"); }
      catch(e){ LR = null; $("#app").innerHTML = h + `<div class="card sec empty">读不到待审核内容（${esc(String(e.message||e))}）。<br>多半是笔记本服务还是更新代码之前启动的：在运行它的终端按 Ctrl+C 关掉，再执行 <code>python -m bioflow notebook</code> 重新打开。</div>`; return; } }
    try { h += kbReview(); } catch(e){ h += `<div class="card sec empty">待审核页出错：${esc(String(e.message||e))}</div>`; } }
  else if (r.tab === "lessons") h += `<section class="card sec">${md(isEn() ? KB.lessons : (KB.lessons_zh || KB.lessons))}</section>`;
  else if (r.tab === "skills") h += kbSkills();
  else if (r.tab === "style") h += kbStyle();
  $("#app").innerHTML = h;
}
function kbMethods(){
  const mods = [...new Set(KB.cards.flatMap(c=>c.modalities))].sort();
  const cards = KB.cards.filter(c=>(!kbFilter.mod || c.modalities.includes(kbFilter.mod)) && (!kbFilter.status || c.status===kbFilter.status));
  const vc = s => KB.cards.filter(c=>c.status===s).length;
  let h = `<div class="kbbar"><span class="sub">组学</span>${["",...mods].map(m=>`<button class="fchip ${kbFilter.mod===m?"on":""}" data-fmod="${esc(m)}">${m?esc(m):"全部"}</button>`).join("")}
    <span class="sub" style="margin-left:14px">状态</span>${["","verified","contract","draft"].map(s=>`<button class="fchip ${kbFilter.status===s?"on":""}" data-fstatus="${s}">${s?`${STATUS_ZH[s]} ${vc(s)}`:"全部"}</button>`).join("")}</div>`;
  const slots = Object.keys(KB.slots).filter(s=>cards.some(c=>c.slot===s));
  if (!slots.length) return h + `<div class="card sec empty">没有符合条件的卡片</div>`;
  return h + slots.map(s=>`<div class="slothd"><span class="num">${s.slice(0,2)}</span><b>${esc(slotLabel(s))}</b><span class="sub" title="${esc(KB.slots[s]||"")}">${esc(isEn()?(KB.slots[s]||s):((KB.slots_zh&&KB.slots_zh[s])||KB.slots[s]||s))}</span></div>
    <div class="mgrid">${cards.filter(c=>c.slot===s).sort((a,b)=>(b.default-a.default)||a.id.localeCompare(b.id)).map(c=>`
      <a class="card mtile" href="#/kb/m/${encodeURIComponent(c.id)}">
        <div class="row" style="gap:6px;flex-wrap:wrap"><span class="badge ${esc(c.status)}" style="margin:0">${STATUS_ZH[c.status]||c.status}</span>${c.default?`<span class="badge" style="margin:0;background:var(--ink)">默认</span>`:""}${c.from_literature?`<span class="badge lit" style="margin:0">文献新增</span>`:""}${benchBadge(c.bench)}
          ${c.language==="r"?`<span class="badge" style="margin:0;background:var(--lav);color:var(--ink-deep)">R</span>`:""}</div>
        <h3 title="${esc(c.en?.title||"")}">${esc(cardField(c,"title"))}${zhTag(c)}</h3><div class="idl">${esc(c.id)}</div>
        <p title="${esc(c.en?.when_to_use||"")}">${esc(isEn()?(c.en?.when_to_use||c.when_to_use||""):(c.summary_zh||c.when_to_use||""))}</p>
        <div class="meta" style="margin-top:auto">${c.modalities.map(m=>`<span class="mod ${modClass(m)}">${esc(m)}</span>`).join("")}
          <span style="margin-left:auto">${c.n_projects?`用于 <b>${c.n_projects}</b> 个课题`:"未用过"}</span></div></a>`).join("")}</div>`).join("");
}
function kbSkills(){
  const r = new URLSearchParams(location.search); // not used; selection kept in memory
  const docs = [{name:"AGENTS", title:"工作规则（AGENTS.md）", md:KB.agents}, ...KB.skills];
  const sel = docs.find(d=>d.name===kbFilter.skill) || docs[0];
  return `<div class="kbcols"><div class="card sec" style="padding:10px">${docs.map(d=>`<button class="sknav ${d===sel?"on":""}" data-skill="${esc(d.name)}">
      <b>${esc(d.name==="AGENTS"?"AGENTS.md":"skills/"+d.name+".md")}</b><span>${esc(d.title)}</span></button>`).join("")}</div>
    <section class="card sec">${md(sel.md)}</section></div>`;
}
let LR = null, MEM = {q:"", kind:"", hits:[], status:null, lessons:null};
const MOD_ZH = {"scRNA-seq":"单细胞","snRNA-seq":"单细胞核","spatial":"空转","bulk":"bulk","proteomics":"蛋白组","metabolomics":"代谢组","multiomics":"多组学","docking":"分子对接"};
function evLink(e){ e = String(e||""); const d = e.replace(/^doi:/i,""); if (/^pmid:/i.test(e) || /^\d+$/.test(e)){ const p = e.replace(/^pmid:/i,""); return `<a href="https://pubmed.ncbi.nlm.nih.gov/${esc(p)}/" target="_blank">PMID ${esc(p)}</a>`; }
  if (/^(doi:)?10\./i.test(e)) return `<a href="https://doi.org/${esc(d)}" target="_blank">doi ${esc(d)}</a>`;
  return `<code>${esc(e)}</code>`; }
function kbMemory(){
  const kinds = [["","全部"],["lesson","经验"],["card","方法卡"],["library","资料库"],["decision","决策"],["reflection","反思"],["progress","进度"],["plan","方案"],["rule","规则"],["skill","规程"],["literature","文献"]];
  const st = MEM.status;
  return `<section class="card sec"><div class="hd"><h2>全文记忆检索 <small>${st&&st.exists?`${st.n_chunks} 条索引 · 更新 ${esc((st.built_at||"").slice(0,16))}`:"基于现有 md/yaml/json 自动构建"}</small></h2>
      <button class="btn ghost" id="memReindex" style="height:32px">重建索引</button></div>
      <div class="row" style="gap:8px;flex-wrap:wrap;margin-bottom:10px">
        <input id="memQ" value="${esc(MEM.q)}" placeholder="搜索跨项目经验、方法卡、决策或中文关键词（如：Kupffer、批次、max_pct_mt）" style="flex:1;min-width:220px">
        <select id="memKind">${kinds.map(([k,v])=>`<option value="${k}" ${MEM.kind===k?"selected":""}>${v}</option>`).join("")}</select>
        <button class="btn" id="memGo" style="height:36px">搜索</button>
      </div>
      <div id="memHits">${renderMemHits()}</div></section>
    <section class="card sec"><div class="hd"><h2>经验库使用情况 <small>LESSONS.md · 长期未用可提议清理（进待审核，不直接删除）</small></h2>
      <button class="btn ghost" id="memPrune" style="height:32px">提议清理长期未用</button></div>
      <div id="memLessons">${renderMemLessons()}</div></section>`;
}
function renderMemHits(){
  if (!MEM.q) return `<div class="sub">输入关键词搜索全部课题与知识库，每条结果都会标明准确的文件来源和行号。</div>`;
  if (!MEM.hits.length) return `<div class="empty">没有找到匹配记忆</div>`;
  return `<table class="ptab"><thead><tr><th>类型</th><th>内容与来源</th><th>课题</th></tr></thead><tbody>
    ${MEM.hits.map(h=>`<tr><td><span class="chip">${esc(h.kind)}</span></td>
      <td><b>${esc(h.title)}</b><div class="sub" style="font-size:12.5px;margin-top:2px">${esc(h.snippet)}</div>
      <div class="sub" style="font-size:11.5px;margin-top:2px">来源：<code>${esc(h.source_file)}:${h.source_line}</code>${h.date?` · ${esc(h.date)}`:""}</div></td>
      <td style="white-space:nowrap">${h.project?`<a href="#/p/${encodeURIComponent(h.project)}">${esc(h.project)}</a>`:"知识库"}</td></tr>`).join("")}
  </tbody></table>`;
}
function renderMemLessons(){
  if (!MEM.lessons) return `<div class="sub">加载经验使用统计…</div>`;
  if (!MEM.lessons.length) return `<div class="empty">LESSONS.md 暂无条目</div>`;
  return `<table class="ptab"><thead><tr><th>经验</th><th>未用天数</th><th>命中/引用</th><th>状态</th></tr></thead><tbody>
    ${MEM.lessons.map(l=>`<tr><td><b title="${esc(l.text||"")}">${esc(isEn()?l.text:(l.text_zh||l.text))}</b><div class="sub xxs"><code>LESSONS.md:${l.line}</code> · ${esc(l.date)} · ${esc(l.applies_to)}</div></td>
      <td class="v">${l.unused_days} 天</td><td class="v">${l.hits} / ${l.static_refs}</td>
      <td><span class="badge ${l.stale?"pend":"verified"}" style="margin:0">${l.stale?"长期未用":"活跃"}</span></td></tr>`).join("")}
  </tbody></table>`;
}
async function runMemSearch(){
  const q = ($("#memQ")||{}).value||""; const kind = ($("#memKind")||{}).value||"";
  MEM.q = q.trim(); MEM.kind = kind;
  if (!MEM.q){ MEM.hits = []; const el=$("#memHits"); if(el) el.innerHTML=renderMemHits(); return; }
  const r = await (await fetch(`/api/memory/search?q=${encodeURIComponent(MEM.q)}&kind=${encodeURIComponent(MEM.kind)}`)).json();
  MEM.hits = r.hits||[]; MEM.status = r.status||MEM.status;
  const el = $("#memHits"); if (el) el.innerHTML = renderMemHits();
}
async function initMemoryTab(){
  if (!MEM.lessons){
    const r = await (await fetch("/api/memory/lessons")).json();
    MEM.lessons = r.lessons||[];
    const el = $("#memLessons"); if (el) el.innerHTML = renderMemLessons();
  }
}
document.addEventListener("click", async e => {
  if (e.target.id === "memGo") return runMemSearch();
  if (e.target.id === "memReindex"){
    if (STATIC || (S && S.readonly)){ toast("只读模式，不能修改"); return; }
    e.target.disabled = true;
    try{
      const resp = await fetch("/api/memory/index", {method:"POST", headers:{"Content-Type":"application/json"}, body:"{}"});
      const r = await resp.json();
      if (!resp.ok || !r.ok){ toast(r.error || "重建索引失败"); return; }
      MEM.status = r; toast(`已重建索引：${r.n_chunks} 条`);
      if (MEM.q) runMemSearch(); else render();
    } finally { e.target.disabled = false; }
  }
  if (e.target.id === "memPrune"){
    if (STATIC || (S && S.readonly)){ toast("只读模式，不能修改"); return; }
    e.target.disabled = true;
    try{
      const resp = await fetch("/api/memory/prune", {method:"POST", headers:{"Content-Type":"application/json"}, body:"{}"});
      const r = await resp.json();
      if (!resp.ok || !r.ok){ toast(r.error || "检查长期未用经验失败"); return; }
      LR = r.inbox; KB = null;
      toast(r.proposed ? `已提交 ${r.proposed} 条清理建议到待审核` : "没有超过 90 天未用的经验");
      if (r.proposed){ if (typeof loadKB === "function") loadKB(true).then(render); else render(); }
    } finally { e.target.disabled = false; }
  }
});
document.addEventListener("keydown", e => { if (e.key === "Enter" && e.target && e.target.id === "memQ") runMemSearch(); });
const ORIGIN_ZH = {review:"审稿", reflection:"运行复盘", user:"你的批注", bench:"基准", literature:"文献", dream:"每周复盘"};
const ARENA_ZH = {win:"胜出", no_gain:"没有变好", lose:"退步", incomplete:"没跑全", invalid:"改了考题"};
const CHANGE_ZH = {fixed:"修好了", broke:"退步", better:"变好", worse:"变差", mixed:"有好有坏", same:"一样", skipped:"没跑"};
function arenaBox(a, st){
  const mark = x => x.skipped ? "没跑" : x.ok ? "过" : "没过";
  const good = a.verdict === "win" && st && st.fresh;
  return `<div class="box ${good?"ok":"no"}" style="margin:8px 0"><h4>擂台：v${esc(a.champion_version)}（现用）对 v${esc(a.challenger_version)}（改进版） → ${esc(ARENA_ZH[a.verdict]||a.verdict)}${st&&!st.fresh?"（改进版之后又改过，要重跑擂台）":""}</h4>
    ${(a.reasons||[]).map(r=>`<div class="sub">${esc(r)}</div>`).join("")}
    <table class="ptab" style="margin-top:6px"><tr><th>案例</th><th>类型</th><th>现用</th><th>改进版</th><th>变化</th></tr>${a.rows.map(r=>`<tr><td>${esc(r.case)}${r.new_case?"（新）":""}</td><td>${esc(TIER_ZH[r.tier]||r.tier)}</td><td>${mark(r.champion)}</td><td>${mark(r.challenger)}</td><td>${esc(CHANGE_ZH[r.change]||r.change)}${(r.better||[]).length||(r.worse||[]).length?`<div class="sub">${esc([...(r.better||[]),...(r.worse||[]).map(w=>"变差 "+w)].join("；"))}</div>`:""}</td></tr>`).join("")}</table>
    <div class="sub" style="margin-top:6px">规则：原来过的案例一个都不能变成没过，陷阱全过，至少一个案例变好，才算胜出。采纳后旧版存进 methods/${esc(a.card)}/history/，可随时找回。</div></div>`;
}
function kbReview(){
  const ib = LR, L = ib.last_digest || {};
  let h = `<section class="card sec"><div class="hd"><h2>文献追踪 <small>${L.date?`上次 ${esc(L.date)} · 近 ${L.window_days} 天 · 筛了 ${L.n_screened} 篇 · ${L.n_candidates} 篇候选${L.found_by?` · ${esc(L.found_by)} 搜索，交叉核对补漏 ${L.n_missed} 篇`:""}`:"还没有运行过"}</small></h2></div>
    <div class="sub" style="font-size:12.5px;line-height:1.7">每周由 Antigravity 搜索新方法（对它说“按 skills/learn.md 做本周文献追踪”）。看过的论文记在 learn/seen.json，按 DOI、PMID 和标题去重，预印本和正式发表版只算一篇；再用 PubMed + bioRxiv 在同一时间段交叉核对，找出漏掉的。只有“现有卡片做不到的”才提炼成草稿放在这里。
    ${(L.empty_topics||[]).length?`<b>本次没搜到结果的主题：</b>${esc(L.empty_topics.join("、"))}。`:""}
    采纳：卡片进入方法库（仅想法 / 已写代码未验证，不会设为默认），经验写进 LESSONS.md。不采纳：删掉草稿，以后不再提这篇。改动会出现在仓库的未提交文件里，下次 agent 会提交。</div>
    ${(L.top||[]).length?`<details style="margin-top:10px"><summary>本次候选论文（${L.top.length}，未提炼的只供浏览）</summary><table class="ptab">${L.top.map(c=>`<tr><td>${c.via==="cross-check"?"补漏":c.via==="agent"?"搜索":esc(c.score)}</td><td>${esc(MOD_ZH[c.modality]||c.topic||c.modality||"")}</td><td><a href="${esc(c.url)}" target="_blank">${esc(c.title)}</a><div class="sub">${esc(c.journal)}${(c.related_cards||[]).length?` · 相关卡片 ${esc(c.related_cards.join(", "))}`:""}</div></td></tr>`).join("")}</table></details>`:""}</section>`;
  if (!ib.cards.length && !ib.lessons.length && !(ib.checks||[]).length) h += `<div class="card sec empty">没有待审核的内容</div>`;
  for (const c of ib.cards){ const rv = c.review||{}, src = c.source||{};
    h += `<section class="card rv"><div class="rvh"><div style="flex:1">
      <div class="row" style="gap:6px;flex-wrap:wrap;margin-bottom:6px"><span class="badge pend" style="margin:0">${rv.found_by==="bioflow.arena"?`改进版 v${esc(c.version||"")}（擂台）`:rv.kind==="update"?`修订 ${esc(rv.updates||"")}`:rv.found_by==="bioflow.adhoc"?"临时代码沉淀":"新卡片"}</span><span class="badge ${esc(c.status)}" style="margin:0">${STATUS_ZH[c.status]||c.status}</span>
        ${(c.modalities||[]).map(m=>`<span class="mod ${modClass(m)}">${esc(m)}</span>`).join("")}<span class="chip">${esc(c.slot)} · ${esc(slotLabel(c.slot))}</span></div>
      <h3>${esc(c.title)}</h3><div class="idl" style="color:var(--muted);font:12px ui-monospace,Menlo,monospace">${esc(c.id)}</div></div></div>
      <div class="why"><b>${rv.found_by==="bioflow.arena"?"为什么要改：":"为什么值得加："}</b>${esc(rv.why_new||"")}</div>
      ${c.arena?arenaBox(c.arena, c.arena_status):""}
      <div class="two" style="margin:8px 0"><div class="box ok"><h4>适合</h4>${esc(c.when_to_use||"")}</div><div class="box no"><h4>不适合</h4>${esc(c.when_not_to_use||"")}</div></div>
      ${(c.pitfalls||[]).length?`<div class="box" style="margin-bottom:8px"><h4>审稿人会问</h4><ul class="mdl" style="margin:0">${c.pitfalls.map(p=>`<li>${esc(p)}</li>`).join("")}</ul></div>`:""}
      <div class="sub s125">来源：${esc(src.citation||"")} · ${(rv.evidence||[]).map(evLink).join(" · ")}${src.repo?` · <a href="${esc(src.repo)}" target="_blank">代码仓库</a>`:""} · 由 ${esc(rv.found_by||"")} 发现，${esc(rv.proposed||"")} 提出</div>
      ${c.problems.length?`<div class="box no" style="margin-top:8px"><h4>格式问题（修好才能采纳）</h4>${esc(c.problems.join("；"))}</div>`:""}
      <details><summary>card.yaml${c.has_code?" 和 run.py":""}</summary><div class="code" style="max-height:360px">${hl(c.card_yaml)}</div>${c.has_code?`<div class="code" style="max-height:360px;margin-top:8px">${hl(c.code)}</div>`:""}</details>
      <div class="acts"><input placeholder="备注或不采纳的理由（可选）" data-lnote="card:${esc(c.id)}">
        <button class="btn" data-learn="accept" data-kind="card" data-id="${esc(c.id)}" ${c.problems.length?"disabled":""}>采纳进方法库</button>
        <button class="btn ghost" data-learn="reject" data-kind="card" data-id="${esc(c.id)}">不采纳</button></div></section>`; }
  for (const x of (ib.checks||[])){
    const pv = x.preview||{};
    h += `<section class="card rv"><div class="row" style="gap:6px;flex-wrap:wrap;margin-bottom:6px"><span class="badge pend" style="margin:0">新检查（${esc(TIER_ZH[x.tier]||x.tier)}）</span><span class="chip">来自：${esc(ORIGIN_ZH[x.origin]||x.origin)}</span>${Object.keys(x.applies_to||{}).map(k=>`<span class="chip">${esc(k)}</span>`).join("")}</div>
      <h3>${esc(x.case)}</h3><div class="why"><b>它要拦住的问题：</b>${esc(x.why)}</div>
      <table class="ptab" style="margin:8px 0"><tr><th>卡片</th><th>现在</th><th>指标（规则）</th></tr>${Object.entries(pv).map(([cid,r])=>`<tr><td>${esc(cid)}</td><td>${r.skipped?"没跑（缺包）":r.ok?"能通过":"<b>会被拦下</b>"}</td><td>${Object.entries(r.metrics||{}).map(([m,v])=>`${esc(m)}=${esc(v.value)}（${esc(v.rule)}）${v.ok?"":" ✗"}`).join("；")||esc(r.error||r.skipped||"")}</td></tr>`).join("")}</table>
      <div class="sub s125">依据：${esc(x.source)} · ${esc((x.review||{}).proposed||"")} 提出。采纳后这个案例加进上面卡片的基准，以后只能加严、不能放宽；被拦下的卡要靠改进版过擂台。</div>
      <details><summary>case.py</summary><div class="code" style="max-height:360px">${hl(x.code||"")}</div></details>
      <div class="acts"><input placeholder="备注或不采纳的理由（可选）" data-lnote="check:${esc(x.case)}">
        <button class="btn" data-learn="accept" data-kind="check" data-id="${esc(x.case)}">加进基准</button>
        <button class="btn ghost" data-learn="reject" data-kind="check" data-id="${esc(x.case)}">不采纳</button></div></section>`; }
  for (const x of ib.lessons){
    const isPrune = x.action === "prune", isSup = x.action === "supersede";
    h += `<section class="card rv"><div class="row" style="gap:6px;margin-bottom:6px"><span class="badge pend" style="margin:0">${isPrune?"清理旧经验":isSup?"替换旧经验":"新经验"}</span><span class="chip">适用：${esc(x.applies_to)}</span></div>
      <h3>${esc(x.text)}</h3><div class="why"><b>依据：</b>${esc(x.why)}</div>
      ${isSup?`<div class="box" style="margin:6px 0"><h4>被替换的旧经验（采纳后移到 learn/retired_lessons.md 存档）</h4>${esc(x.lesson_line||"")}</div>`:""}
      <div class="sub s125">来源：${evLink(x.source)} · 由 ${esc(x.found_by)} 发现，${esc(x.proposed||"")} 提出</div>
      <div class="acts"><input placeholder="备注或不采纳的理由（可选）" data-lnote="lesson:${esc(x.id)}">
        <button class="btn" data-learn="accept" data-kind="lesson" data-id="${esc(x.id)}">${isPrune?"确认移除（存档）":isSup?"替换":"写进经验"}</button>
        <button class="btn ghost" data-learn="reject" data-kind="lesson" data-id="${esc(x.id)}">${isPrune?"保留":"不采纳"}</button></div></section>`; }
  if ((ib.log||[]).length) h += `<section class="card sec"><div class="hd"><h2>审核记录</h2></div><table class="ptab">${ib.log.map(l=>`<tr><td>${esc((l.at||"").slice(0,10))}</td><td>${l.action==="accept"?"采纳":"不采纳"}</td><td>${l.kind==="card"?"卡片":l.kind==="check"?"检查":"经验"}</td><td>${esc(l.id)}</td><td>${esc(l.note||"")}</td></tr>`).join("")}</table></section>`;
  return h;
}
document.addEventListener("click", async e => {
  const b = e.target.closest("[data-learn]"); if (!b || b.disabled) return;
  if (STATIC || (S && S.readonly)){ toast("只读模式，不能修改"); return; }
  const key = `${b.dataset.kind}:${b.dataset.id}`, inp = document.querySelector(`[data-lnote="${CSS.escape(key)}"]`), note = inp ? inp.value : "";
  b.disabled = true;
  const r = await fetch("/api/learn", {method:"POST", headers:{"Content-Type":"application/json"},
    body: JSON.stringify({action:b.dataset.learn, kind:b.dataset.kind, id:b.dataset.id, note, reason:note})});
  const j = await r.json();
  if (!r.ok){ b.disabled = false; toast("没成功：" + (j.error||r.status)); return; }
  LR = j.inbox; KB = j.kb; KBM = {};
  toast(b.dataset.learn==="accept" ? `已写入 ${j.written}` : "已标记不采纳"); render();
});
function kbStyle(){
  const st = KB.style, pal = st.palettes||{};
  const sw = (hex, label) => `<div class="sw"><i style="background:${esc(hex)}"></i><b>${esc(label||"")}</b><code>${esc(hex)}</code></div>`;
  const block = (name, v) => Array.isArray(v) ? `<div class="pal"><h4>${esc(name)}</h4><div class="swrow">${v.map((x,i)=>sw(x, name==="categorical"?String(i+1):"")).join("")}</div>
      ${/sequential|diverging/.test(name)?`<div class="ramp" style="background:linear-gradient(90deg,${v.join(",")})"></div>`:""}</div>`
    : typeof v === "object" ? `<div class="pal"><h4>${esc(name)}</h4><div class="swrow">${Object.entries(v).map(([k,x])=>sw(x,k)).join("")}</div></div>`
    : `<div class="pal"><h4>${esc(name)}</h4><div class="swrow">${sw(v,"")}</div></div>`;
  const f = st.fonts||{};
  return `<section class="card sec"><div class="hd"><h2>色板 <small>style.json v${esc(st.version)} · ${esc(st.name||"")}</small></h2></div>
      ${Object.entries(pal).map(([k,v])=>block(k,v)).join("")}
      <div class="sub" style="font-size:12.5px;margin-top:10px">${esc(st.note||"")}</div></section>
    <div class="two" style="margin:0 0 22px"><section class="card sec" style="margin:0"><div class="hd"><h2>字体与字号</h2></div>
      <div class="m" style="font-size:13.5px;line-height:1.9">字体：<b>${esc((f.family||[]).join(" / "))}</b><br>禁用：${esc((f.forbidden||[]).join(", "))}<br>
      ${Object.entries(f.size_pt||{}).map(([k,v])=>`${esc(k)} <b>${v} pt</b>`).join(" · ")}</div>
      <div class="sub" style="font-size:12.5px;margin-top:10px">图宽：${Object.entries(st.figure_width_mm||{}).map(([k,v])=>`${esc(k)} ${v} mm`).join(" · ")}<br>
      导出：${esc((st.export?.formats||[]).join(" + "))} · ${esc(st.export?.dpi)} dpi</div></section>
    <section class="card sec" style="margin:0"><div class="hd"><h2>修改记录</h2></div>
      ${(st.changelog||[]).length?`<ul class="mdl">${(Array.isArray(st.changelog)?st.changelog:Object.entries(st.changelog).map(([k,v])=>`${k}: ${v}`)).map(x=>`<li>${esc(typeof x==="string"?x:JSON.stringify(x))}</li>`).join("")}</ul>`:`<div class="empty">无</div>`}
      <div class="sub note">改颜色只改 style.json（全部课题）或课题的 palette_lock.json（单个课题），再从 plot_data 重画。</div></section></div>`;
}
async function kbMethod(id){
  if (!KBM[id]){ $("#app").innerHTML = `<section class="hero"><h1>加载中…</h1></section>`; KBM[id] = await (await fetch(`/api/method?id=${encodeURIComponent(id)}`)).json(); }
  const c = KBM[id];
  $("#crumb").innerHTML = `/ <a href="#/kb">知识库</a> / <a href="#/kb/methods">方法库</a> / ${esc(c.id)}`;
  document.title = `${cardField(c,"title")} · 方法库`;
  $("#app").innerHTML = `<section class="phead"><div style="flex:1"><a class="back" href="#/kb/methods">← 方法库</a>
      <div class="eyebrow" style="margin-top:14px">${esc(c.slot.slice(0,2))} · ${esc(slotLabel(c.slot))}</div>
      <h1 title="${esc(c.en?.title||"")}">${esc(cardField(c,"title"))}<span class="badge ${esc(c.status)}">${STATUS_ZH[c.status]||c.status}</span>${c.default?`<span class="badge" style="background:var(--ink)">默认</span>`:""}${zhTag(c)}</h1>
      ${!isEn()&&c.summary_zh?`<p class="sub" style="margin:6px 0 10px">${esc(c.summary_zh)}</p>`:""}
      <div class="links"><span class="chip" style="font-family:ui-monospace,Menlo,monospace">${esc(c.id)}</span>${c.modalities.map(m=>`<span class="mod ${modClass(m)}">${esc(m)}</span>`).join("")}
        <span class="chip">${c.language==="r"?"R":"Python"}</span><span class="chip">用于 ${new Set(c.usage.map(u=>u.project)).size} 个课题</span></div></div></section>
    ${c.has_preview&&!STATIC?`<section class="card sec"><div class="hd"><h2>效果预览 <small>由基准玩具数据按 style.json 绘制</small></h2></div>
      <img class="mprev" src="/api/method/preview?id=${encodeURIComponent(c.id)}" alt="预览">
      ${c.preview_caption?`<div class="sub note">${esc(c.preview_caption)}</div>`:""}</section>`:""}
    ${(c.parts||[]).length?`<section class="card sec"><div class="hd"><h2>小卡 <small>这张大卡里可单独开关的分析；plan.yaml 该步参数写 parts: {id: false}</small></h2></div>
      <table class="ptab"><thead><tr><th>小卡</th><th>默认</th><th>内容</th></tr></thead><tbody>
      ${c.parts.map(x=>`<tr><td class="k">${esc(x.id)}</td><td class="v">${x.required?"必跑":(x.default?"开":"关")}</td><td class="zh" title="${esc(x.title)}">${esc((!isEn()&&c.parts_zh&&c.parts_zh[x.id])||x.title)}</td></tr>`).join("")}</tbody></table></section>`:""}
    ${cardBlock(c, "kb")}`;
}
document.addEventListener("click", e => {
  const fm = e.target.closest("[data-fmod]"), fs = e.target.closest("[data-fstatus]"), sk = e.target.closest("[data-skill]");
  if (fm){ kbFilter.mod = fm.dataset.fmod; render(); } else if (fs){ kbFilter.status = fs.dataset.fstatus; render(); }
  else if (sk){ kbFilter.skill = sk.dataset.skill; render(); }
});
document.addEventListener("click", async e => {
  const af = e.target.closest("[data-archive-fig]");
  if (af && !af.disabled){
    if (STATIC || (S && S.readonly)){ toast("只读模式，不能修改"); return; }
    const stem = af.dataset.archiveFig, proj = af.dataset.proj;
    const note = window.prompt(`归档图表「${stem}」出主线（连同 PDF/检查/批注历史一并移入 results/_archive/，随时可还原）。\n可填归档备注（留空亦可，点取消放弃）：`, "");
    if (note === null) return;
    af.disabled = true;
    try{
      const r = await fetch("/api/archive/put", {method:"POST", headers:{"Content-Type":"application/json"},
        body: JSON.stringify({project: proj, kind: "figure", target: stem, note: note.trim()})});
      const j = await r.json();
      if (!r.ok || !j.ok){ toast("归档失败：" + (j.error || r.status)); af.disabled = false; return; }
      if (j.state) S = j.state;
      toast(`已归档至 results/_archive/${j.result.bundle}`); render();
    } catch(_){ toast("归档请求失败"); af.disabled = false; }
    return;
  }
  const ar = e.target.closest("[data-archive-restore]");
  if (ar && !ar.disabled){
    if (STATIC || (S && S.readonly)){ toast("只读模式，不能修改"); return; }
    const bundle = ar.dataset.archiveRestore, item = ar.dataset.item || null, proj = ar.dataset.proj;
    ar.disabled = true;
    try{
      const r = await fetch("/api/archive/restore", {method:"POST", headers:{"Content-Type":"application/json"},
        body: JSON.stringify({project: proj, bundle, item})});
      const j = await r.json();
      if (!r.ok || !j.ok){ toast("还原失败：" + (j.error || r.status)); ar.disabled = false; return; }
      if (j.state) S = j.state;
      toast(`已还原 ${j.restored.n_items} 项回主线`); render();
    } catch(_){ toast("还原请求失败"); ar.disabled = false; }
  }
});
