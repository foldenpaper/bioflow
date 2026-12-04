/* ---------------- figure studio: box annotations, versions, 4-tab inspector ---------------- */
let FV = {
  key: "", figKey: "", ver: null, tab: "view", v: null, cmp: null,
  cmpMode: "side", slider: 50, draft: null, drawing: null, sliding: null,
  hover: null, active: null, showClosed: false, closedFold: false, req: 0,
};
let FIG = null;

function figImgUrl(p, stem, verObj){
  const h = verObj && verObj.png_sha256 ? encodeURIComponent(String(verObj.png_sha256).slice(0, 8)) : "";
  if (verObj && !verObj.virtual && verObj.archived !== false){
    return `/api/figure/file?project=${encodeURIComponent(p.name)}&figure=${encodeURIComponent(stem)}&v=${Number(verObj.v)}${h?"&h="+h:""}`;
  }
  return `/fig/${encodeURIComponent(p.name)}/${encodeURIComponent(stem + ".png")}${h?"?h="+h:""}`;
}
async function figFetch(p, stem){
  const q = new URLSearchParams({project: p.name, figure: stem});
  if (FV.v) q.set("v", FV.v);
  if (FV.cmp) q.set("compare", FV.cmp);
  try{
    const r = await fetch("/api/figure?" + q);
    const j = await r.json().catch(() => ({}));
    return r.ok ? j : {error: j.error || `HTTP ${r.status}`};
  }catch(_){
    return {error: "网络请求失败"};
  }
}
async function figPost(p, stem, act, body){
  if (STATIC || (S && S.readonly)){ toast("只读模式，不能修改"); return false; }
  try{
    const r = await fetch("/api/figure/" + act, {
      method: "POST",
      headers: {"Content-Type": "application/json"},
      body: JSON.stringify({project: p.name, figure: stem, ...body}),
    });
    const j = await r.json().catch(() => ({}));
    if (!r.ok){ toast("没保存：" + (j.error || r.status)); return false; }
    if (j.state) S = j.state;
    FIG = j;
    FV.v = null;
    if (act === "snapshot") FV.cmp = null;
    FV.ver = S && S.version;
    FV.key = `${p.name}|${stem}||${FV.cmp || ""}`;
    return true;
  }catch(_){
    toast("网络请求失败");
    return false;
  }
}
function clamp01(n){ const x = Number(n); return Number.isFinite(x) ? Math.max(0, Math.min(1, x)) : 0; }
function boxStyle(b){
  const x = clamp01(b.x), y = clamp01(b.y), w = clamp01(b.w), h = clamp01(b.h);
  return `left:${(x*100).toFixed(3)}%;top:${(y*100).toFixed(3)}%;width:${(w*100).toFixed(3)}%;height:${(h*100).toFixed(3)}%`;
}
function syncFigHighlight(){
  const target = FV.hover || FV.active;
  document.querySelectorAll(".fig-box[data-fcid], .fcm[data-fcid]").forEach(el => {
    el.classList.toggle("active", !!target && el.dataset.fcid === target);
  });
}
function figCheckBadge(chk){
  if (!chk) return "";
  const iss = chk.issues || [];
  const hard = iss.filter(x => !String(x).startsWith("note:")).length;
  return hard ? ` · ${hard} 问题` : " · ✓";
}
function figRenderBoxes(cmts){
  const vis = cmts.filter(c => c.box && (c.status === "open" || FV.showClosed));
  let h = vis.map(c => {
    const cls = ["fig-box", c.status !== "open" ? "closed" : "", (FV.active === c.id || FV.hover === c.id) ? "active" : ""].filter(Boolean).join(" ");
    const tip = `${c.id}${c.label ? " · " + c.label : ""} (${c.region_zh || ""}): ${c.text}`;
    return `<div class="${cls}" data-fcid="${esc(c.id)}" style="${boxStyle(c.box)}" title="${esc(tip)}"><span class="fpin">${esc(c.id)}</span></div>`;
  }).join("");
  if (FV.draft && FV.draft.box){
    h += `<div class="fig-draft" id="figDraftEl" style="${boxStyle(FV.draft.box)}"></div>`;
  }
  return h;
}
function figDataTab(p, F){
  const pds = F.plot_data || [], scs = F.scripts || [];
  let h = "";
  if (!pds.length){
    h += `<section class="card sec"><div class="empty">没有找到与这张图关联的 <code>results/figures/plot_data/*.csv</code>。用 <code>figures.load_plot_data()</code> 读入后调用 <code>save_figure()</code> 会自动建立关联。</div></section>`;
  } else {
    h += pds.map(d => {
      const dl = `/api/figure/plotdata?project=${encodeURIComponent(p.name)}&path=${encodeURIComponent(d.path)}&download=1`;
      const tbl = (d.rows || []).length
        ? `<div class="hscroll"><table class="mini">${d.rows.map((r, i) => `<tr>${r.map(x => i ? `<td>${esc(x)}</td>` : `<th>${esc(x)}</th>`).join("")}</tr>`).join("")}</table></div>`
        : `<div class="empty">CSV 为空</div>`;
      return `<section class="card sec">
        <div class="hd" style="flex-wrap:wrap">
          <h2 style="font-size:15.5px"><code>${esc(d.path)}</code></h2>
          <span class="chip">${Number(d.n_rows || 0)} 行 × ${Number(d.n_cols || 0)} 列 · ${fsize(Number(d.bytes || 0))}</span>
          ${d.inferred ? `<span class="chip">按名称推断</span>` : ""}
          ${d.stale ? `<span class="chip" style="color:var(--bad);border-color:var(--bad)">成图后有改动</span>` : ""}
          <a class="btn ghost sm" style="margin-left:auto" href="${dl}">下载 CSV</a>
        </div>
        ${d.note ? `<div class="box no" style="margin-bottom:10px">${esc(d.note)}</div>` : ""}
        ${tbl}
        ${d.truncated ? `<div class="sub note">仅预览前 ${Math.max(0, (d.rows || []).length - 1)} 行（共 ${Number(d.n_rows || 0)} 行），完整数据可点右上角下载 CSV。</div>` : ""}
      </section>`;
    }).join("");
  }
  if (scs.length){
    h += `<section class="card sec"><div class="hd"><h2>绘图脚本 <small>results/figures/scripts/</small></h2></div>
      ${scs.map(s => `<details style="margin-bottom:10px"><summary style="cursor:pointer;font-size:13px"><code>${esc(s.path)}</code>${s.truncated ? " (仅展示前 20 KB)" : ""}</summary>
        <div class="code" style="margin-top:8px">${hl(s.code || "")}</div></details>`).join("")}
    </section>`;
  }
  return h;
}
function figCheckTab(p, F){
  const chk = F.check, v = F.version || {}, fmts = F.formats || [];
  const iss = (chk && chk.issues) || [];
  const hard = iss.filter(x => !String(x).startsWith("note:"));
  const notes = iss.filter(x => String(x).startsWith("note:"));
  const fmtLinks = fmts.map(x => {
    if (x.ext === "png" || x.ext === "pdf" || x.ext === "svg"){
      const u = `/api/figure/file?project=${encodeURIComponent(p.name)}&figure=${encodeURIComponent(F.figure)}&fmt=${encodeURIComponent(x.ext)}&download=1`;
      return `<a class="chip chip-link" href="${u}">${esc(x.ext.toUpperCase())} · ${fsize(x.bytes)}</a>`;
    }
    return `<span class="chip">${esc(x.ext.toUpperCase())} · ${fsize(x.bytes)}</span>`;
  }).join(" ");
  let statusHtml = "";
  if (!chk){
    statusHtml = `<div class="sub">当前版本没有 <code>${esc(F.figure)}.check.json</code>（调用 <code>save_figure(..., check=True)</code> 时自动生成）。</div>`;
  } else if (chk.ok && !hard.length){
    statusHtml = `<div style="color:var(--ok);font-weight:600">✓ 全部风格与可读性检查通过（${notes.length ? `${notes.length} 条提示` : "0 项问题"}）</div>`;
  } else {
    statusHtml = `<div style="color:var(--bad);font-weight:600">发现 ${hard.length} 项需修复问题</div>`;
  }
  return `<section class="card sec">
    <div class="hd"><h2>自动检查 <small>${chk && chk.style_version ? `style.json v${esc(chk.style_version)}` : "bioflow.figures.check_figure"}</small></h2></div>
    ${statusHtml}
    ${hard.length ? `<ul class="fig-issues">${hard.map(x => `<li class="hard">${esc(x)}</li>`).join("")}</ul>` : ""}
    ${notes.length ? `<ul class="fig-issues">${notes.map(x => `<li class="note">${esc(x)}</li>`).join("")}</ul>` : ""}
  </section>
  <section class="card sec">
    <div class="hd"><h2>文件与规格</h2></div>
    <table class="ptab"><tbody>
      <tr><td style="width:130px;color:var(--muted)">当前查看版本</td><td class="v">${V3(F.v)}${v.virtual ? "（当前磁盘成图）" : ""}</td></tr>
      <tr><td style="color:var(--muted)">像素尺寸</td><td class="v">${v.width && v.height ? `${v.width} × ${v.height} px` : "—"}</td></tr>
      <tr><td style="color:var(--muted)">PNG 大小</td><td class="v">${v.bytes != null ? fsize(v.bytes) : "—"}</td></tr>
      <tr><td style="color:var(--muted)">PNG sha256</td><td class="v">${v.png_sha256 ? esc(v.png_sha256.slice(0, 16)) + "…" : "—"}</td></tr>
      <tr><td style="color:var(--muted)">可用导出格式</td><td>${fmtLinks || "—"}</td></tr>
    </tbody></table>
    <div class="sub" style="font-size:12px;margin-top:10px">改字体/配色只改仓库 <code>style.json</code> 或课题 <code>palette_lock.json</code>，再从 <code>plot_data</code> 重画：<code>python -m bioflow fig redraw ${esc(p.name)}</code></div>
  </section>`;
}
function figViewTab(p, F, ro, isCur){
  const curV = F.v, cmpV = FV.cmp;
  if (cmpV && F.compare_version){
    const oldObj = F.compare_version, newObj = F.version;
    const oldUrl = figImgUrl(p, F.figure, oldObj), newUrl = figImgUrl(p, F.figure, newObj);
    const oldChk = F.compare_check, newChk = F.check;
    const oldIss = oldChk ? (oldChk.issues || []).filter(x => !String(x).startsWith("note:")).length : null;
    const newIss = newChk ? (newChk.issues || []).filter(x => !String(x).startsWith("note:")).length : null;
    const pct = Math.max(0, Math.min(100, Number(FV.slider ?? 50)));
    return `<section class="card sec">
      <div class="fig-toolbar">
        <b>版本对比：${V3(oldObj.v)} → ${V3(newObj.v)}</b>
        <div class="seg-btn">
          <button type="button" data-fcmp-mode="side" class="${FV.cmpMode==="side"?"on":""}">并排对比</button>
          <button type="button" data-fcmp-mode="slider" class="${FV.cmpMode==="slider"?"on":""}">卷帘滑动</button>
        </div>
        <button class="btn ghost sm" type="button" data-fig="cmp">退出对比</button>
      </div>
      ${FV.cmpMode === "slider"
        ? `<div class="fig-stage">
            <div class="fig-slider" id="figSliderBox">
              <img class="base" src="${newUrl}" alt="${esc(F.figure)} ${V3(newObj.v)}">
              <div class="fig-sl-before" id="figSlBefore" style="clip-path:inset(0 ${(100-pct).toFixed(2)}% 0 0)"><img src="${oldUrl}" alt="${esc(F.figure)} ${V3(oldObj.v)}"></div>
              <div class="fig-sl-line" id="figSlLine" style="left:${pct.toFixed(2)}%"><div class="fig-sl-knob">⇄</div></div>
              <span class="fig-sl-tag l">${V3(oldObj.v)}</span>
              <span class="fig-sl-tag r">${V3(newObj.v)}</span>
            </div>
            <input class="fig-sl-range" id="figSliderRange" type="range" min="0" max="100" value="${pct}">
            <div class="sub" style="font-size:12px;margin-top:4px">拖动滑块或直接在图上左右滑动，对比 ${V3(oldObj.v)}（左）与 ${V3(newObj.v)}（右）</div>
          </div>`
        : `<div class="fig-cmp-side">
            <div class="fig-cmp-card">
              <div class="row" style="justify-content:space-between;margin-bottom:8px">
                <b>${V3(oldObj.v)} · ${oldObj.by==="user"?"你":esc(oldObj.by||"bioflow")}</b>
                <span class="sub xs">${esc((oldObj.at||"").slice(5,16))}${oldIss!==null?` · ${oldIss?`${oldIss} 问题`:"检查 ✓"}`:""}</span>
              </div>
              <img src="${oldUrl}" alt="${esc(F.figure)} ${V3(oldObj.v)}">
              ${oldObj.note ? `<div class="sub note6">${esc(oldObj.note)}</div>` : ""}
            </div>
            <div class="fig-cmp-card">
              <div class="row" style="justify-content:space-between;margin-bottom:8px">
                <b>${V3(newObj.v)} · ${newObj.by==="user"?"你":esc(newObj.by||"bioflow")}</b>
                <span class="sub xs">${esc((newObj.at||"").slice(5,16))}${newIss!==null?` · ${newIss?`${newIss} 问题`:"检查 ✓"}`:""}</span>
              </div>
              <img src="${newUrl}" alt="${esc(F.figure)} ${V3(newObj.v)}">
              ${newObj.note ? `<div class="sub note6">${esc(newObj.note)}</div>` : ""}
            </div>
          </div>`}
    </section>`;
  }
  const canDraw = !ro && isCur;
  const imgUrl = figImgUrl(p, F.figure, F.version);
  const closedCnt = (F.comments || []).filter(c => c.status !== "open" && c.box).length;
  return `<section class="card sec">
    <div class="fig-toolbar">
      <span class="sub s125">${canDraw ? "在图上按住左键拖拽框选问题区域即可批注，点击已有框可定位" : (ro ? "只读模式下只能查看批注" : "正在查看历史版本，切回最新版可新增批注")}</span>
      <div style="margin-left:auto;display:flex;gap:8px;align-items:center;flex-wrap:wrap">
        ${closedCnt ? `<label class="sub" style="font-size:12px;display:inline-flex;align-items:center;gap:5px;cursor:pointer"><input type="checkbox" id="figShowClosed" ${FV.showClosed?"checked":""}> 显示已处理框 (${closedCnt})</label>` : ""}
        ${canDraw ? `<button class="btn ghost sm" type="button" data-fig="whole">＋ 整图批注</button>` : ""}
      </div>
    </div>
    ${F.modified_since_snapshot && !ro ? `<div class="box" style="margin-bottom:12px;display:flex;align-items:center;justify-content:space-between;gap:10px;flex-wrap:wrap">
      <span>检测到磁盘上的 <code>${esc(F.filename)}</code> 比已存档的 ${V3(F.meta.current)} 更新。</span>
      <button class="btn sm" type="button" data-fig="snapshot">快照当前图存为新版</button>
    </div>` : ""}
    <div class="fig-stage">
      <div class="fig-canvas" id="figCanvas">
        <img class="fig-img" id="figImg" src="${imgUrl}" alt="${esc(F.figure)}">
        <div class="fig-overlay ${canDraw?"draw":""}" id="figOverlay">${figRenderBoxes(F.comments || [])}</div>
      </div>
    </div>
    ${F.caption ? `<div class="fig-cap">${md(F.caption)}</div>` : ""}
  </section>`;
}
async function figPage(p, figName){
  const stem = String(figName || "").replace(/\.png$/i, "");
  const figKey = `${p.name}|${stem}`;
  if (FV.figKey !== figKey){
    FV = {key:"", figKey, ver:null, tab:"view", v:null, cmp:null, cmpMode:"side", slider:50, draft:null, drawing:null, sliding:null, hover:null, active:null, showClosed:false, closedFold:false, req:FV.req};
    FIG = null;
  }
  const back = `<a class="back" href="#/p/${encodeURIComponent(p.name)}">← ${esc(p.topic)}</a>`;
  $("#crumb").innerHTML = `/ <a href="#/">全部项目</a> / <a href="#/g/${encodeURIComponent(p.program)}">${esc(p.program)}</a> / <a href="#/p/${encodeURIComponent(p.name)}">${esc(p.kind==="main"?"主课题":p.folder)}</a> / 图表 / ${esc(stem)}`;
  document.title = `${stem} · 图表工作台 · BioFlow`;
  if (STATIC){
    $("#app").innerHTML = `<section class="phead"><div>${back}<h1 style="margin-top:12px">${esc(stem)}</h1></div></section>
      <div class="card sec empty">只读快照没有图表工作台，请用 <code>python -m bioflow notebook</code> 打开。</div>`;
    return;
  }
  const srvVer = S && S.version;
  const wantKey = `${p.name}|${stem}|${FV.v || ""}|${FV.cmp || ""}`;
  if (FV.key !== wantKey || FV.ver !== srvVer || !FIG || FIG.error){
    if (!FIG) $("#app").innerHTML = `<section class="phead"><div>${back}<h1 style="margin-top:12px">${esc(stem)}</h1><p class="sub">加载中…</p></div></section>`;
    const req = ++FV.req;
    const data = await figFetch(p, stem);
    const rt = route();
    if (req !== FV.req || !rt.fig || rt.name !== p.name || rt.fig.replace(/\.png$/i, "") !== stem) return;
    FIG = data;
    if (!data.error){ FV.key = wantKey; FV.ver = srvVer; } else { FV.key = ""; }
  }
  if (!FIG || FIG.error){
    $("#app").innerHTML = `<section class="phead"><div>${back}<h1 style="margin-top:12px">${esc(stem)}</h1></div></section>
      <div class="card sec empty">读取图表失败：${esc((FIG && FIG.error) || "未知错误")}</div>`;
    return;
  }
  const F = FIG, M = F.meta, isCur = F.v === M.current, ro = !!(S && S.readonly);
  const cmts = F.comments || [], open = cmts.filter(c => c.status === "open"), closed = cmts.filter(c => c.status !== "open");
  const allFigs = F.all_figures || [];
  const swOpts = allFigs.length > 1
    ? `<select id="fSwitch" title="切换本课题其他图表">${allFigs.map(x => `<option value="${esc(x.stem)}" ${x.stem===F.figure?"selected":""}>${esc(x.stem)}${x.open?` (${x.open} 批注)`:""}</option>`).join("")}</select>`
    : "";
  const vOpts = M.versions.slice().reverse().map(v =>
    `<option value="${v.v}" ${v.v===F.v?"selected":""}>${V3(v.v)} · ${v.by==="user"?"你":esc(v.by||"bioflow")} · ${esc((v.at||"").slice(5,16))}</option>`
  ).join("");
  const dlBtns = (F.formats || []).filter(x => ["png","pdf","svg"].includes(x.ext)).map(x =>
    `<a class="btn ghost sm" href="/api/figure/file?project=${encodeURIComponent(p.name)}&figure=${encodeURIComponent(F.figure)}&fmt=${encodeURIComponent(x.ext)}&download=1">${esc(x.ext.toUpperCase())}</a>`
  ).join("");
  const draftForm = FV.draft && !ro ? `<div class="card cform">
    <div class="sub" style="margin-bottom:6px">${FV.draft.box ? `框选批注 · ${esc(boxRegionZh(FV.draft.box))}` : "整图批注"}</div>
    <input id="fLabel" value="${esc(FV.draft.label||"")}" placeholder="简短标签（可选，如：Panel b 图例 / 配色）" style="margin-bottom:8px">
    <textarea id="fText" rows="3" placeholder="写下修改意见，例如：图例遮挡散点，请移到右上角空白处 / y 轴标签字号太小">${esc(FV.draft.text||"")}</textarea>
    <div class="row" style="gap:8px;margin-top:8px">
      <button class="btn sm" type="button" data-fig="addc">保存批注</button>
      <button class="btn ghost sm" type="button" data-fig="cancelc">取消</button>
    </div>
  </div>` : "";
  const cmtCard = c => `<div class="fcm ${esc(c.status)}${FV.active===c.id||FV.hover===c.id?" active":""}" data-fcid="${esc(c.id)}">
    <div class="row" style="gap:6px;flex-wrap:wrap">
      <b>${esc(c.id)}</b>
      <span class="chip" style="padding:1px 8px;font-size:11px">${esc(c.region_zh || "整图")}</span>
      <span class="sub xs">${V3(c.v)} · ${esc((c.at||"").slice(5,16))}</span>
      ${c.status==="open" ? "" : `<span class="chip">${c.status==="done"?"已处理":"不改"}${c.resolved_in?" · "+V3(c.resolved_in):""}</span>`}
    </div>
    ${c.label ? `<div style="font-weight:600;margin-top:4px;font-size:12.5px">${esc(c.label)}</div>` : ""}
    <div style="margin-top:3px">${esc(c.text)}</div>
    ${c.reply ? `<div class="reply"><b>AI：</b>${esc(c.reply)}</div>` : ""}
    ${!ro ? `<div class="row" style="gap:6px;margin-top:6px;flex-wrap:wrap">
      ${c.status==="open"
        ? `<button class="mini" type="button" data-fcst="done" data-fcid="${esc(c.id)}">标为已处理</button><button class="mini" type="button" data-fcst="wontfix" data-fcid="${esc(c.id)}">不改了</button>`
        : `<button class="mini" type="button" data-fcst="open" data-fcid="${esc(c.id)}">重新打开</button>`}
      <button class="mini" type="button" data-fdel="${esc(c.id)}" style="color:var(--bad)">删除</button>
    </div>` : ""}
  </div>`;
  const tabs = [
    ["view", "成图与批注"],
    ["data", `绘图数据 · ${(F.plot_data||[]).length}`],
    ["trace", "溯源"],
    ["check", "检查项" + figCheckBadge(F.check)],
  ];
  let mainTab = "";
  if (FV.tab === "view") mainTab = figViewTab(p, F, ro, isCur);
  else if (FV.tab === "data") mainTab = figDataTab(p, F);
  else if (FV.tab === "trace") mainTab = traceNode(p, F.trace || {path:"results/figures/"+F.filename, recorded:false}, false)
    + `<div class="sub note6"><a href="#/p/${encodeURIComponent(p.name)}/trace/${encodeURIComponent("results/figures/"+F.filename)}">打开独立溯源页</a> · 命令行：<code>python -m bioflow trace ${esc(p.name)} results/figures/${esc(F.filename)}</code></div>`;
  else mainTab = figCheckTab(p, F);

  $("#app").innerHTML = `<section class="phead"><div style="flex:1;min-width:280px">${back}
      <div class="eyebrow" style="margin-top:12px">图表工作台 · ${esc(p.topic)}</div>
      <h1>${esc(F.figure)}</h1>
      <div class="links">
        <span class="chip">当前 ${V3(M.current)} · 共 ${M.versions.length} 版</span>
        <span class="chip" style="${open.length?"color:var(--accent)":""}">${open.length} 条批注待改</span>
        ${M.request ? `<span class="chip" style="background:var(--accent);color:#fff">已请 AI 按批注改图 · ${esc((M.request.at||"").slice(5,16))}</span>` : ""}
        ${F.version && F.version.width ? `<span class="chip">${F.version.width}×${F.version.height} px</span>` : ""}
      </div></div>
    <div class="row" style="gap:8px;flex-wrap:wrap">
      ${swOpts}
      <select id="fVer" title="查看版本">${vOpts}</select>
      <button class="btn ghost sm" type="button" data-fig="cmp" ${F.v > 1 ? "" : "disabled"}>${FV.cmp ? "退出对比" : "对比上一版"}</button>
      ${!ro ? `<button class="btn sm" type="button" data-fig="request" ${open.length && isCur ? "" : "disabled"}>让 AI 按批注改图</button>` : ""}
      ${!ro ? `<button class="btn ghost sm" type="button" data-fig="archive">归档此图</button>` : ""}
      ${dlBtns}
    </div></section>
    ${M.request ? `<div class="card sec" style="padding:12px 18px;margin-bottom:16px;font-size:13px">已记下改图请求。对 Claude、Antigravity 等任意 agent 说“按批注改图 ${esc(p.name)} ${esc(F.figure)}”即可（规程见 <code>skills/figures.md</code>，它会运行 <code>python -m bioflow fig comments ${esc(p.name)} ${esc(F.figure)}</code> 查看框选坐标，从 <code>plot_data</code> 重画后用 <code>fig save</code> 存为新一版）。</div>` : ""}
    ${!isCur ? `<div class="card sec" style="padding:10px 18px;margin-bottom:16px;font-size:13px">正在看历史版本 ${V3(F.v)}${FV.cmp?`（与 ${V3(F.compare)} 对比）`:""}，不能在此版新增批注。<a href="#" data-fig="latest">回到最新版</a></div>` : ""}
    <div class="paper">
      <div>
        <div class="tabs" style="margin-top:0">${tabs.map(([k, l]) => `<button type="button" data-ftab="${k}" class="${FV.tab===k?"on":""}">${esc(l)}</button>`).join("")}</div>
        ${mainTab}
      </div>
      <aside class="pside">
        ${draftForm}
        <section class="card sec">
          <div class="hd"><h2>批注清单 <small>${open.length} 条待改</small></h2></div>
          ${open.length ? open.map(cmtCard).join("") : `<div class="empty">还没有待处理的批注${ro?"":"：在左侧图上拖拽框选即可添加"}</div>`}
          ${closed.length ? `<div class="fold" data-fig="closed">${FV.closedFold?"▾":"▸"} 已处理 ${closed.length} 条</div>${FV.closedFold?closed.map(cmtCard).join(""):""}` : ""}
        </section>
        <section class="card sec">
          <div class="hd"><h2>版本历史 <small>${M.versions.length} 版</small></h2></div>
          <ul class="ed">${M.versions.slice().reverse().map(v => {
            const chkTxt = v.check_ok === true ? `<span style="color:var(--ok)">✓</span>` : (v.check_ok === false ? `<span class="c-bad">! ${v.n_issues||1}</span>` : "");
            return `<li><div class="h">
              <a href="#" data-fv="${v.v}"><b>${V3(v.v)}</b></a>
              <time>${esc((v.at||"").slice(5,16))}</time>
              <span>${v.by==="user"?"你":esc(v.by||"bioflow")}</span>
              ${chkTxt}
              ${v.v < M.current ? `<button class="mini" type="button" data-fcmp="${v.v}" style="margin-left:auto">对比最新</button>` : ""}
            </div>
            ${v.note ? `<div class="w">${esc(v.note)}</div>` : ""}
            ${(v.addressed||[]).length ? `<div class="w">处理了 ${v.addressed.map(esc).join("、")}</div>` : ""}</li>`;
          }).join("")}</ul>
        </section>
      </aside>
    </div>`;
  if (FV.draft){ const t = $("#fText"); if (t) t.focus(); }
}
function boxRegionZh(b){
  if (!b) return "整图";
  const cx = b.x + b.w / 2, cy = b.y + b.h / 2;
  const r = cy < 1/3 ? 0 : cy > 2/3 ? 2 : 1;
  const c = cx < 1/3 ? 0 : cx > 2/3 ? 2 : 1;
  return [["左上","中上","右上"],["左中","正中","右中"],["左下","中下","右下"]][r][c];
}
function updateSliderPct(pct){
  const v = Math.max(0, Math.min(100, Number(pct)));
  FV.slider = v;
  const bef = $("#figSlBefore"), line = $("#figSlLine"), rng = $("#figSliderRange");
  if (bef) bef.style.clipPath = `inset(0 ${(100 - v).toFixed(2)}% 0 0)`;
  if (line) line.style.left = `${v.toFixed(2)}%`;
  if (rng && String(rng.value) !== String(Math.round(v))) rng.value = String(Math.round(v));
}
document.addEventListener("pointerdown", e => {
  if (!route().fig || !FIG) return;
  const sl = e.target.closest("#figSliderBox");
  if (sl){
    const rect = sl.getBoundingClientRect();
    if (rect.width > 10){
      e.preventDefault();
      try{ sl.setPointerCapture(e.pointerId); }catch(_){}
      FV.sliding = {pid: e.pointerId};
      updateSliderPct(100 * (e.clientX - rect.left) / rect.width);
    }
    return;
  }
  const ov = e.target.closest("#figOverlay.draw");
  if (!ov || (e.button && e.button !== 0) || e.target.closest(".fig-box")) return;
  const rect = ov.getBoundingClientRect();
  if (rect.width < 10 || rect.height < 10) return;
  e.preventDefault();
  try{ ov.setPointerCapture(e.pointerId); }catch(_){}
  const sx = Math.max(0, Math.min(1, (e.clientX - rect.left) / rect.width));
  const sy = Math.max(0, Math.min(1, (e.clientY - rect.top) / rect.height));
  FV.drawing = {pid: e.pointerId, sx, sy, box: {x: sx, y: sy, w: 0, h: 0}};
  let dr = $("#figDraftEl");
  if (!dr){
    dr = document.createElement("div");
    dr.id = "figDraftEl";
    dr.className = "fig-draft";
    ov.appendChild(dr);
  }
  dr.style.left = (sx * 100).toFixed(3) + "%";
  dr.style.top = (sy * 100).toFixed(3) + "%";
  dr.style.width = "0%";
  dr.style.height = "0%";
});
document.addEventListener("pointermove", e => {
  if (FV.sliding && e.pointerId === FV.sliding.pid){
    const sl = $("#figSliderBox");
    if (sl){
      const rect = sl.getBoundingClientRect();
      if (rect.width > 10) updateSliderPct(100 * (e.clientX - rect.left) / rect.width);
    }
    return;
  }
  if (!FV.drawing || e.pointerId !== FV.drawing.pid) return;
  const ov = $("#figOverlay");
  if (!ov) return;
  const rect = ov.getBoundingClientRect();
  if (rect.width < 10 || rect.height < 10) return;
  const cx = Math.max(0, Math.min(1, (e.clientX - rect.left) / rect.width));
  const cy = Math.max(0, Math.min(1, (e.clientY - rect.top) / rect.height));
  const x = Math.min(FV.drawing.sx, cx), y = Math.min(FV.drawing.sy, cy);
  const w = Math.abs(cx - FV.drawing.sx), h = Math.abs(cy - FV.drawing.sy);
  FV.drawing.box = {x, y, w, h};
  const dr = $("#figDraftEl");
  if (dr){
    dr.style.left = (x * 100).toFixed(3) + "%";
    dr.style.top = (y * 100).toFixed(3) + "%";
    dr.style.width = (w * 100).toFixed(3) + "%";
    dr.style.height = (h * 100).toFixed(3) + "%";
  }
});
function finishFigDraw(e){
  if (FV.sliding && e.pointerId === FV.sliding.pid){
    const sl = $("#figSliderBox");
    if (sl){ try{ sl.releasePointerCapture(e.pointerId); }catch(_){} }
    FV.sliding = null;
  }
  if (!FV.drawing || e.pointerId !== FV.drawing.pid) return;
  const ov = $("#figOverlay");
  if (ov){ try{ ov.releasePointerCapture(e.pointerId); }catch(_){} }
  const b = FV.drawing.box;
  FV.drawing = null;
  if (e.type === "pointerup" && b.w >= 0.012 && b.h >= 0.012){
    FV.draft = {
      box: {x: +b.x.toFixed(4), y: +b.y.toFixed(4), w: +b.w.toFixed(4), h: +b.h.toFixed(4)},
      label: FV.draft ? FV.draft.label : "",
      text: FV.draft ? FV.draft.text : "",
    };
    const p = current();
    if (p && FIG) figPage(p, FIG.figure);
  } else if (!FV.draft){
    const dr = $("#figDraftEl");
    if (dr) dr.remove();
  }
}
document.addEventListener("pointerup", finishFigDraw);
document.addEventListener("pointercancel", finishFigDraw);
document.addEventListener("mouseover", e => {
  if (!route().fig) return;
  const el = e.target.closest("[data-fcid]");
  const cid = el ? el.dataset.fcid : null;
  if (cid !== FV.hover){ FV.hover = cid; syncFigHighlight(); }
});
document.addEventListener("mouseout", e => {
  if (!route().fig || !FV.hover) return;
  const to = e.relatedTarget && e.relatedTarget.closest && e.relatedTarget.closest("[data-fcid]");
  if (!to){ FV.hover = null; syncFigHighlight(); }
});
document.addEventListener("input", e => {
  if (e.target && e.target.id === "figSliderRange") updateSliderPct(e.target.value);
  if (FV.draft && e.target && e.target.id === "fText") FV.draft.text = e.target.value;
  if (FV.draft && e.target && e.target.id === "fLabel") FV.draft.label = e.target.value;
});
document.addEventListener("change", e => {
  if (!route().fig || !FIG) return;
  const p = current(); if (!p) return;
  if (e.target.id === "fVer"){
    const v = +e.target.value;
    FV.v = v === FIG.meta.current ? null : v;
    FV.cmp = null;
    figPage(p, FIG.figure);
  } else if (e.target.id === "fSwitch"){
    location.hash = `#/p/${encodeURIComponent(p.name)}/fig/${encodeURIComponent(e.target.value)}`;
  } else if (e.target.id === "figShowClosed"){
    FV.showClosed = !!e.target.checked;
    figPage(p, FIG.figure);
  }
});
document.addEventListener("click", async e => {
  if (!route().fig || !FIG) return;
  const p = current(); if (!p) return;
  const tab = e.target.closest("[data-ftab]");
  if (tab){ FV.tab = tab.dataset.ftab; figPage(p, FIG.figure); return; }
  const cm = e.target.closest("[data-fcmp-mode]");
  if (cm){ FV.cmpMode = cm.dataset.fcmpMode; figPage(p, FIG.figure); return; }
  const fv = e.target.closest("[data-fv]");
  if (fv){ e.preventDefault(); const v = +fv.dataset.fv; FV.v = v === FIG.meta.current ? null : v; FV.cmp = null; FV.tab = "view"; figPage(p, FIG.figure); return; }
  const fcmp = e.target.closest("[data-fcmp]");
  if (fcmp){ FV.v = null; FV.cmp = +fcmp.dataset.fcmp; FV.tab = "view"; figPage(p, FIG.figure); return; }
  const fcst = e.target.closest("[data-fcst]");
  if (fcst){
    if (await figPost(p, FIG.figure, "comment/status", {id: fcst.dataset.fcid, status: fcst.dataset.fcst})) figPage(p, FIG.figure);
    return;
  }
  const fdel = e.target.closest("[data-fdel]");
  if (fdel){
    if (await figPost(p, FIG.figure, "comment/delete", {id: fdel.dataset.fdel})){
      if (FV.active === fdel.dataset.fdel) FV.active = null;
      toast("批注已删除");
      figPage(p, FIG.figure);
    }
    return;
  }
  const boxEl = e.target.closest(".fig-box[data-fcid]");
  if (boxEl){
    FV.active = boxEl.dataset.fcid;
    syncFigHighlight();
    const card = document.querySelector(`.fcm[data-fcid="${CSS.escape(FV.active)}"]`);
    if (card){ card.scrollIntoView({behavior:"smooth", block:"nearest"}); card.classList.add("flashp"); setTimeout(()=>card.classList.remove("flashp"), 1200); }
    return;
  }
  const cardEl = e.target.closest(".fcm[data-fcid]");
  if (cardEl && !e.target.closest("button")){
    FV.active = cardEl.dataset.fcid;
    if (FV.tab !== "view"){ FV.tab = "view"; figPage(p, FIG.figure); }
    else syncFigHighlight();
    return;
  }
  const b = e.target.closest("[data-fig]");
  if (!b) return;
  e.preventDefault();
  const act = b.dataset.fig;
  if (act === "whole"){ FV.draft = {box: null, label: "", text: ""}; FV.tab = "view"; figPage(p, FIG.figure); }
  else if (act === "cancelc"){ FV.draft = null; figPage(p, FIG.figure); }
  else if (act === "addc"){
    const txt = ($("#fText") ? $("#fText").value : "").trim();
    const lbl = ($("#fLabel") ? $("#fLabel").value : "").trim();
    if (!txt) return toast("先写批注内容");
    if (await figPost(p, FIG.figure, "comment", {box: FV.draft ? FV.draft.box : null, label: lbl, text: txt})){
      FV.draft = null;
      toast("批注已保存");
      figPage(p, FIG.figure);
    }
  }
  else if (act === "request"){
    if (await figPost(p, FIG.figure, "request", {})){ toast("已记下改图请求，告诉 agent 按批注改图"); figPage(p, FIG.figure); }
  }
  else if (act === "snapshot"){
    if (await figPost(p, FIG.figure, "snapshot", {note: "从工作台保存当前成图"})){ toast("已存为新一版"); figPage(p, FIG.figure); }
  }
  else if (act === "cmp"){
    FV.cmp = FV.cmp ? null : Math.max(1, (FV.v || FIG.meta.current) - 1);
    FV.tab = "view";
    figPage(p, FIG.figure);
  }
  else if (act === "latest"){ FV.v = null; FV.cmp = null; figPage(p, FIG.figure); }
  else if (act === "closed"){ FV.closedFold = !FV.closedFold; figPage(p, FIG.figure); }
  else if (act === "archive"){
    if (STATIC || (S && S.readonly)){ toast("只读模式，不能修改"); return; }
    const note = window.prompt(`归档图表「${FIG.figure}」出主线（连同 PDF/检查/批注历史一并移入 results/_archive/，随时可还原）。\n可填备注（点取消放弃）：`, "");
    if (note === null) return;
    try{
      const r = await fetch("/api/archive/put", {method:"POST", headers:{"Content-Type":"application/json"},
        body: JSON.stringify({project: p.name, kind: "figure", target: FIG.figure, note: note.trim()})});
      const j = await r.json();
      if (!r.ok || !j.ok){ toast("归档失败：" + (j.error || r.status)); return; }
      if (j.state) S = j.state;
      FIG = null; FV.key = "";
      toast(`已归档至 results/_archive/${j.result.bundle}`);
      location.hash = `#/p/${encodeURIComponent(p.name)}`;
    } catch(_){ toast("归档请求失败"); }
  }
});

async function studioApi(path, project, query={}, body=null){
  const params = new URLSearchParams(project ? {project, ...query} : query);
  const url = path + (params.toString() ? "?" + params : "");
  const res = await fetch(url, body ? {method:"POST", headers:{"Content-Type":"application/json"},
    body:JSON.stringify(project ? {project, ...body} : body)} : {});
  const result = await res.json().catch(() => ({}));
  if (!res.ok) throw new Error(result.error || res.statusText || `HTTP ${res.status}`);
  if (result && result.state){ S = result.state; applyStyle(S.style); synced(); }
  return result;
}
const studioOptions = values => values.map(v=>`<option value="${esc(v)}">${esc(v)}</option>`).join("");
async function showStudio(project,tab){
  const pages={palette:["调色与重绘",paletteView],plan:["方案编辑",planView],tables:["结果表浏览",tablesView]};
  if (!pages[tab]) return;
  const [title,draw] = pages[tab];
  const p = (S && S.projects || []).find(x=>x.name===project) || {name: project, program: project.split("/")[0], kind: project.includes("/")?"topic":"main", folder: project.split("/").pop(), topic: project};
  $("#crumb").innerHTML = `/ <a href="#/">全部项目</a> / <a href="#/g/${encodeURIComponent(p.program)}">${esc(p.program)}</a> / <a href="#/p/${encodeURIComponent(p.name)}">${esc(p.kind==="main"?"主课题":p.folder)}</a> / ${esc(title)}`;
  document.title = `${title} · ${p.topic} · BioFlow`;
  const sub = {palette:"颜色写进课题的 palette_lock.json，从 plot_data 重画，不重算结果。", tables:"results/tables 下的结果表：排序、筛选、点基因名看它在各表里的结果。", plan:"对照组、协变量、纳入样本和 marker 基因集，保存进 plan.yaml，下次 bioflow run 生效。"}[tab];
  $("#app").innerHTML = `<section class="phead"><div style="flex:1;min-width:280px"><a class="back" href="#/p/${encodeURIComponent(p.name)}">← ${esc(p.topic)}</a>
    <h1 style="margin-top:12px">${title}</h1><div class="pmeta">${esc(sub)}</div></div></section>
    <section class="card sec studio"><div class="studio-controls"></div><div class="studio-results"></div><output role="status"></output></section>`;
  const root=$("#app .studio");
  try { await draw(project,root); } catch(e){root.querySelector("output").textContent=e.message;}
}
function studioEvent(root,element,event,fn){
  element.addEventListener(event,async e=>{
    try { await fn(e); } catch(err){ root.querySelector("output").textContent=err.message; }
  });
}
async function paletteView(project,root){
  const data=await studioApi("/api/palette",project);
  const controls=root.querySelector(".studio-controls"), result=root.querySelector(".studio-results");
  const inputs=Object.entries(data.palette).flatMap(([k,v])=>Object.entries(v).map(([label,color])=>
    `<label>${esc(k)} · ${esc(label)} <input type="color" data-group="${esc(k)}" data-label="${esc(label)}" value="${esc(color)}"></label>`));
  controls.innerHTML=inputs.join("")+`<label>样式 <select>${studioOptions(data.styles)}</select></label>
    <span class="hact"><button class="btn sm" data-save>保存配色</button><button class="btn ghost sm" data-reset>恢复默认</button><button class="btn ghost sm" data-redraw>从 plot_data 重绘</button></span>`;
  const display=figs=>{result.innerHTML=figs.map(f=>`<figure><figcaption>${esc(f.name)} ·
    <span class="${f.check_ok?"passed":"review"}">${f.n_issues===null?"待检查":esc(f.n_issues)+" 项问题"}</span></figcaption>
    <img alt="${esc(f.stem)}" src="/fig/${encodeURIComponent(project)}/${encodeURIComponent(f.name)}?v=${Date.now()}"></figure>`).join("");};
  display(data.figures);
  for(const btn of controls.querySelectorAll("button")) btn.disabled=!!(S && S.readonly);
  studioEvent(root,controls.querySelector("[data-save]"),"click",async()=>{
    for(const input of controls.querySelectorAll("input")) data.palette[input.dataset.group][input.dataset.label]=input.value;
    await studioApi("/api/palette",project,{}, {palette:data.palette});root.querySelector("output").textContent="配色已保存";
  });
  studioEvent(root,controls.querySelector("[data-reset]"),"click",async()=>{
    await studioApi("/api/palette",project,{}, {palette:{}}); await showStudio(project,"palette");
  });
  studioEvent(root,controls.querySelector("[data-redraw]"),"click",async()=>{
    const out = await studioApi("/api/figures/redraw",project,{}, {style:controls.querySelector("select").value});
    display(out.figures);
    root.querySelector("output").textContent="已按所选样式重绘";
  });
}
async function planView(project,root){
  const data=await studioApi("/api/plan/check",project);
  const lib=await studioApi("/api/library",project);
  const ds=(data.plan&&data.plan.datasets)||[], ctr=root.querySelector(".studio-controls"), panel=root.querySelector(".studio-results");
  if (!ds.length){ panel.textContent="暂无数据集方案"; return; }
  ctr.innerHTML='<label>数据集 <select>'+studioOptions(ds.map(d=>d.id))+'</select></label>';
  const select=ctr.querySelector("select");
  function form(){
    const d=ds.find(x=>x.id===select.value); if(!d)return;
    const legacyExcl = d.studio_excluded || [];
    const samples=[...(d.samples||[]),...legacyExcl];
    const levels=[...new Set(samples.map(s=>s.condition).filter(Boolean))];
    const bound=(d.params?.annotation||d.params?.domains||{}).markers;
    const curT = d.contrast?.treated && d.contrast.treated !== "TODO" ? d.contrast.treated : "";
    const curR = d.contrast?.reference && d.contrast.reference !== "TODO" ? d.contrast.reference : "";
    panel.innerHTML=`<label>处理组 <select data-t><option value="">请选择…</option>${studioOptions(levels)}</select></label>
      <label>参考组 <select data-r><option value="">请选择…</option>${studioOptions(levels)}</select></label>
      <label>协变量 <input data-c value="${esc((d.params?.de?.covariates||[]).join(","))}"></label>
      <label>标记基因集 <select data-m><option value="">保留当前绑定</option>${studioOptions((lib.resources||[]).filter(x=>x.kind==="gene_sets"||x.kind==="markers").map(x=>"library:"+x.id))}</select></label>
      <fieldset><legend>纳入样本</legend>${samples.map(s=>`<label><input type="checkbox" data-s="${esc(s.sample)}" ${!s.excluded && !legacyExcl.includes(s)?"checked":""}>${esc(s.sample)}</label>`).join("")}</fieldset>
      <div style="margin-top:12px"><button class="btn sm" data-save>保存方案</button></div><ul class="review">${(data.issues||[]).map(x=>"<li>"+esc(x)+"</li>").join("")}</ul>`;
    panel.querySelector("[data-t]").value=curT;
    panel.querySelector("[data-r]").value=curR;
    if(typeof bound==="string" && bound.startsWith("library:"))panel.querySelector("[data-m]").value=bound;
    const btn=panel.querySelector("button");btn.disabled=!!(S && S.readonly);
    studioEvent(root,btn,"click",async()=>{
      const read=k=>panel.querySelector("[data-"+k+"]").value;
      const tVal=read("t"), rVal=read("r");
      if((tVal && !rVal) || (!tVal && rVal)) throw new Error("请同时选择处理组与参考组");
      const body={dataset:d.id,
        covariates:read("c").split(",").map(x=>x.trim()).filter(Boolean),
        excluded:[...panel.querySelectorAll("[data-s]:not(:checked)")].map(x=>x.dataset.s)};
      if(tVal && rVal) body.contrast={treated:tVal,reference:rVal};
      if(read("m"))body.markers=read("m");
      await studioApi("/api/plan/update",project,{},body);await showStudio(project,"plan");
    });
  }
  form();select.onchange=form;
}
