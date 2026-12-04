/* ---------------- 环境: objects in the Colab kernel, like RStudio's Environment pane ----------------
   Only a small JSON inventory travels (envinspect.py): names, types, shapes, memory, and for AnnData its
   obs/var columns, layers and obsm/obsp/uns keys. Taken after every colab_monitor run and with 刷新. */
let ENV = {key:null, data:null, loading:false, busy:null};
const ENVOPEN = new Set(JSON.parse(localStorage.getItem("bf.envopen") || "[]"));
const fmtB = b => { if (b == null) return "—"; const u = ["B","KB","MB","GB","TB"]; let i = 0, x = +b;
  while (x >= 1024 && i < u.length-1){ x /= 1024; i++; } return (i ? x.toFixed(x < 10 ? 1 : 0) : x) + " " + u[i]; };
const ago = t => { if (!t) return ""; const m = Math.round((Date.now() - new Date(t)) / 60000);
  return m < 1 ? "刚刚" : m < 60 ? `${m} 分钟前` : m < 1440 ? `${Math.floor(m/60)} 小时前` : new Date(t).toLocaleString("zh-CN",{month:"numeric",day:"numeric",hour:"2-digit",minute:"2-digit"}); };
const nfmt = n => Number(n).toLocaleString("en-US");

function envKey(){ if (location.hash === "#/colab") return "*"; const p = current(); return p ? p.name : null; }
async function loadEnv(force){
  if (STATIC) return;
  const k = envKey(); if (!k || ENV.loading) return;
  ENV.loading = true;
  try{
    const r = await fetch("/api/env" + (k === "*" ? "" : "?project=" + encodeURIComponent(k)));
    const j = await r.json(), d = r.ok ? j : {live:[], steps:[], stored:[], error:j.error};
    const changed = ENV.key !== k || JSON.stringify(d) !== JSON.stringify(ENV.data);
    ENV.key = k; ENV.data = d;
    if (changed || force) paintEnv();
  }catch(_){ /* the next poll tries again */ }
  finally{ ENV.loading = false; }
}
function paintEnv(){
  const box = $("#envbox"); if (!box) return;
  const t = document.createElement("div"); t.innerHTML = envSection(box.dataset.mode); box.replaceWith(t.firstElementChild);
}
/* sessions the 刷新 button can ask: on a topic page the ones running this topic, else every running one */
function envSessions(){
  const ss = (C && C.sessions) || [], k = envKey();
  if (k && k !== "*"){ const mine = ss.filter(s => s.project === k); if (mine.length) return mine; }
  return ss;
}
const chips = (label, xs) => xs && xs.length ? `<div class="kv"><span>${label}</span><div>${xs.map(x=>`<code>${esc(x)}</code>`).join("")}</div></div>` : "";
function adataBody(v, proj){
  const flags = [v.x ? `X <code>${esc(v.x)}</code>` : "", v.is_view ? `<span class="c-acc">视图（与原对象共用内存）</span>` : "",
    v.backed ? `磁盘模式 <code>${esc(v.backed.split("/").pop())}</code>` : "", v.raw ? "有 .raw" : "", v.dataset ? `数据集 <b>${esc(v.dataset)}</b>` : ""].filter(Boolean).join(" · ");
  let h = flags ? `<div class="sub xs" style="margin:2px 0 6px">${flags}</div>` : "";
  h += chips(`obs ${(v.obs||[]).length}`, v.obs) + chips(`var ${(v.var||[]).length}`, v.var) + chips("layers", v.layers)
     + chips("obsm", v.obsm) + chips("obsp", v.obsp) + chips("varm", v.varm) + chips("uns", v.uns);
  if (v.parts){ const P = Object.entries(v.parts).filter(([,b]) => b > 0).sort((a,b)=>b[1]-a[1]);
    if (P.length) h += `<div class="kv"><span>内存</span><div class="sub xs">${P.map(([k,b])=>`${esc(k)} ${fmtB(b)}`).join(" · ")}</div></div>`; }
  if ("origin" in v){
    const o = v.origin, link = o && o.dataset && proj ? `#/p/${encodeURIComponent(proj)}/s/${encodeURIComponent(o.dataset)}/${encodeURIComponent(o.slot||"")}` : "";
    h += `<div class="kv"><span>来源</span><div class="sub xs">${o ? `${link?`<a href="${link}">`:""}${esc(SHORT[o.slot] || o.slot || "")} · <code>${esc(o.card||"")}</code>${link?"</a>":""}${o.dataset?` · ${esc(o.dataset)}`:""} · ${esc(ago(o.ended))}${o.exact?"":"（按细胞数和基因数推断）"}` : "不是由记录过的方法步骤直接产出（手动创建或改过）"}</div></div>`;
  }
  if ("archive" in v){
    const a = v.archive;
    h += `<div class="kv"><span>存档</span><div class="sub xs">${a ? `<span class="c-ok">✓ Drive 已存</span> <code title="${esc(a.path)}">${esc((a.path||"").split("/").pop())}</code> · ${a.size_mb!=null?a.size_mb+" MB · ":""}${esc(a.stage||"")} · ${esc(ago(a.time))}`
      : `<span class="c-acc">Drive 上没有同样大小的存档</span>，只在 Colab 内存里，会话结束就没了`}</div></div>`;
  }
  return h;
}
function varRow(v, sess, proj){
  const shape = v.n_obs != null ? `${nfmt(v.n_obs)} × ${nfmt(v.n_vars)}` : v.shape ? v.shape.map(nfmt).join(" × ") : v.length != null ? `${nfmt(v.length)} 项` : "";
  const what = esc(String(v.type || "").split(".").pop());
  const tail = v.kind === "value" || (v.kind === "collection" && v.value) ? `<code class="val">${esc(v.value)}</code>` : v.dtype ? `<span class="sub xxs">${esc(v.dtype)}</span>` : "";
  const head = `<span class="vn">${esc(v.name)}</span><span class="vt">${shape?`<b>${shape}</b> `:""}${what} ${tail}</span><span class="vb">${v.kind==="value"?"":fmtB(v.bytes)}</span>`;
  if (v.kind === "anndata"){
    const k = `${sess}:${v.name}`, warn = v.archive === null ? `<i class="nd" title="Drive 上没有存档"></i>` : "";
    return `<details class="vr ad" data-envk="${esc(k)}" ${ENVOPEN.has(k)?"open":""}><summary>${head}${warn}</summary><div class="vd">${adataBody(v, proj)}</div></details>`;
  }
  if (v.kind === "mudata") return `<details class="vr"><summary>${head}</summary><div class="vd">${chips("模态", Object.entries(v.mod||{}).map(([m,s])=>`${m} ${nfmt(s[0])}×${nfmt(s[1])}`))}${chips("obs", v.obs)}</div></details>`;
  if (v.kind === "frame") return `<details class="vr"><summary>${head}</summary><div class="vd">${chips("列", v.columns)}</div></details>`;
  if (v.kind === "error") return `<div class="vr">${head.replace(/<span class="vb">.*<\/span>$/, `<span class="vb c-bad" title="${esc(v.error)}">?</span>`)}</div>`;
  return `<div class="vr">${head}</div>`;
}
function sysBar(s){
  if (!s || !s.mem_total) return "";
  const used = s.mem_total - (s.mem_available || 0), pct = Math.round(100 * used / s.mem_total);
  return `<div class="envsys"><span>内存 <b>${fmtB(used)}</b> / ${fmtB(s.mem_total)}</span><span class="mbar"><i style="width:${pct}%" class="${pct>85?"hi":""}"></i></span>
    ${s.disk_free!=null?`<span>磁盘剩 <b>${fmtB(s.disk_free)}</b></span>`:""}</div>`;
}
function snapBlock(snap, multi){
  const alive = C && (C.sessions||[]).some(s => s.name === snap.session);
  const V = snap.vars || [], ad = V.filter(v => v.kind === "anndata"), noArch = ad.filter(v => v.archive === null).length;
  const proj = snap.project;
  let h = `<div class="envsnap">${multi||!alive?`<div class="envh"><b>${esc(snap.session)}</b>${proj?` · <a href="#/p/${encodeURIComponent(proj)}">${esc(proj)}</a>`:""}${alive?"":` · <span class="sub xs">会话已结束，这是最后一次快照</span>`}</div>`:""}`;
  h += sysBar(snap.system);
  if (!V.length) h += `<div class="sub xs" style="margin:6px 0">内核里没有变量。<code>bioflow run</code> 把对象留在函数里，跑完不留在内存；每步的对象见下方。</div>`;
  else h += `<div class="envl">${V.map(v => varRow(v, snap.session, proj)).join("")}</div>`;
  const tot = V.reduce((a, v) => a + (v.kind==="value" ? 0 : (v.bytes||0)), 0);
  h += `<div class="sub xxs envf">${V.length} 个变量 · 共 ${fmtB(tot)}${noArch?` · <span class="c-acc">${noArch} 个 AnnData 没有 Drive 存档</span>`:""}${snap.truncated?" · 只列了一部分":""} · ${esc(ago(snap.taken))}${snap.source==="auto"?"（运行后自动）":"（手动刷新）"}</div>`;
  return h + `</div>`;
}
function stepsBlock(proj){
  const St = (ENV.data && ENV.data.steps) || []; if (!St.length) return "";
  const rid = St[0].run, last = St.filter(s => s.run === rid);
  const rows = last.map(s => { const v = {...s.object, name: SHORT[s.slot] || s.slot || s.card};
    const k = `step:${rid}:${s.step}`;
    return `<details class="vr ad" data-envk="${esc(k)}" ${ENVOPEN.has(k)?"open":""}><summary><span class="vn">${esc(v.name)}</span><span class="vt"><b>${nfmt(v.n_obs)} × ${nfmt(v.n_vars)}</b> ${esc(s.dataset||"")}</span><span class="vb">${fmtB(v.bytes)}</span></summary>
      <div class="vd"><div class="sub xs" style="margin:2px 0 6px"><code>${esc(s.card)}</code> · ${esc(ago(s.ended))}</div>${adataBody(v, proj)}</div></details>`; }).join("");
  const k = "steps:" + rid;
  return `<details class="envsteps" data-envk="${esc(k)}" ${ENVOPEN.has(k)?"open":""}><summary>每步产出的对象 <span class="sub xs">最近一次运行 · ${last.length} 步</span></summary><div class="envl">${rows}</div></details>`;
}
function envSection(mode){
  if (STATIC) return "";
  const k = envKey(), mine = ENV.key === k && ENV.data;
  if (!mine) setTimeout(() => loadEnv(), 0);
  const ss = envSessions(), ro = S && S.readonly, p = current();
  const btn = ro ? "" : ss.length ? ss.map(s => `<button class="btn ghost sm" data-envref="${esc(s.name)}" ${ENV.busy?"disabled":""} title="从 Colab 会话 ${esc(s.name)} 取一份对象清单（几 KB，不下载对象）">${ENV.busy===s.name?"读取中…":"↻ 刷新"}${ss.length>1?" "+esc(s.name):""}</button>`).join("")
    : `<button class="btn ghost sm" disabled title="没有运行中的 Colab 会话">↻ 刷新</button>`;
  let h = `<section class="card sec env" id="envbox" data-mode="${esc(mode||"")}"><div class="hd"><h2>环境 <small>Colab 内存中的对象</small></h2><div class="hact">${btn}</div></div>`;
  if (!mine) return h + `<div class="sub xs">读取中…</div></section>`;
  const L = ENV.data.live || [];
  if (ENV.data.error) h += `<div class="sub xs c-bad">读取失败：${esc(ENV.data.error)}</div>`;
  h += L.map(s => snapBlock(s, L.length > 1 || mode === "full")).join("");
  if (!L.length) h += `<div class="sub xs" style="margin-bottom:8px">还没有环境快照。在 Colab 上用 <code>colab_monitor run</code> 跑完会自动记一份${ss.length?"，也可以点刷新":"；有运行中的会话时也可以点刷新"}。</div>`;
  h += stepsBlock(p ? p.name : null);
  return h + `</section>`;
}
document.addEventListener("toggle", e => {
  const d = e.target; if (!d.matches || !d.matches("details[data-envk]")) return;
  d.open ? ENVOPEN.add(d.dataset.envk) : ENVOPEN.delete(d.dataset.envk);
  localStorage.setItem("bf.envopen", JSON.stringify([...ENVOPEN].slice(-60)));
}, true);
document.addEventListener("click", async e => {
  const b = e.target.closest("[data-envref]"); if (!b) return;
  if (STATIC || (S && S.readonly)){ toast("只读模式，不能刷新"); return; }
  const k = envKey(); ENV.busy = b.dataset.envref; paintEnv();
  try{
    const r = await fetch("/api/env/refresh", {method:"POST", headers:{"Content-Type":"application/json"},
      body: JSON.stringify({session: ENV.busy, project: k && k !== "*" ? k : null})});
    const j = await r.json();
    if (r.ok){ ENV.key = k; ENV.data = j; toast("环境已刷新"); } else toast("没刷新成功：" + (j.error || r.status));
  }catch(_){ toast("没刷新成功：服务未连接"); }
  finally{ ENV.busy = null; paintEnv(); }
});
window.addEventListener("hashchange", () => { if (ENV.key !== envKey()) loadEnv(); });
if (!STATIC) setInterval(() => { if ($("#envbox") && !ENV.busy) loadEnv(); }, 15000);
