
const STATIC = window.__STATIC__ || null;
let S = null, view = localStorage.getItem("bf.view") || "matrix", showDone = false;
let loading = false, polling = false;
const $ = s => document.querySelector(s);
const esc = s => String(s ?? "").replace(/[&<>"']/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));
const STEP_STATUS_ZH = {todo:"待做", running:"进行中", waiting:"等你决定", done:"完成", failed:"失败", skip:"不做"};
const LEVEL_ZH = {auto:"自动", notify:"已处理·告知你", ask:"你来定"};
const STEP_ZH = {qc:"质控", doublets:"双细胞", normalize:"标准化", integration:"批次整合", annotation:"注释", de:"差异分析", domains:"空间域", stats:"空间统计", deconvolution:"去卷积"};
const SHORT = {"00_data":"数据","01_qc_preprocessing":"质控","02_integration":"整合","03_annotation":"注释","04_differential":"差异",
  "05_cell_communication":"通讯","06_spatial_domain":"空间域","07_spatial_deconvolution":"去卷积","08_trajectory":"轨迹","09_figures":"出图","10_report":"报告"};
const DS_ZH = {candidate:"候选", downloaded:"已下载", analyzing:"分析中", done:"已完成", excluded:"排除"};
const PROJ_ZH = {intake:"课题拆解", planned:"方案已定", analysis:"分析中", report:"写报告", done:"已完成"};
const ICON = {
  done:'<svg viewBox="0 0 16 16" fill="none" stroke="currentColor" stroke-width="2.2" stroke-linecap="round" stroke-linejoin="round"><path d="M3.5 8.5l3 3 6-7"/></svg>',
  failed:'<svg viewBox="0 0 16 16" fill="none" stroke="currentColor" stroke-width="2.2" stroke-linecap="round"><path d="M4.5 4.5l7 7M11.5 4.5l-7 7"/></svg>',
  waiting:'<svg viewBox="0 0 16 16" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><path d="M6 6.2a2 2 0 1 1 2.6 1.9c-.4.2-.6.5-.6.9v.6"/><circle cx="8" cy="11.8" r=".6" fill="currentColor"/></svg>',
  running:'<svg viewBox="0 0 16 16" fill="currentColor"><circle cx="4" cy="8" r="1.4"/><circle cx="8" cy="8" r="1.4"/><circle cx="12" cy="8" r="1.4"/></svg>',
};

function applyStyle(st){
  const p = (st && st.palettes) || {}, c = p.categorical || [], r = p.regulation || {}, root = document.documentElement.style;
  const set = (k, v) => v && root.setProperty(k, v);
  set("--ink", c[0]); set("--accent", c[1]); set("--ok", c[2]); set("--lav", c[3]); set("--info", c[5]);
  set("--gold", c[7]); set("--bad", r.Up || c[8]); set("--na", p.na);
  set("--paper", (p.diverging || [])[2]); set("--ink-deep", (p.sequential || [])[4]);
}

async function load(){
  if (STATIC){ S = STATIC; applyStyle(S.style); render();
    $("#dot").classList.add("off"); $("#syncText").textContent = "只读快照 · " + S.generated; return; }
  if (loading) return;
  loading = true;
  const app = $("#app");
  if (!S && app){
    app.innerHTML = `<section class="hero"><div class="eyebrow">Research Notebook</div><h1>加载中…</h1><p>正在读取项目目录，请稍候…</p></section>`;
  }
  try{
    const r = await fetch("/api/state");
    if (!r.ok){
      let msg = `HTTP ${r.status}`;
      try{ const j = await r.json(); if (j && j.error) msg = j.error; }catch(_){}
      throw new Error(msg);
    }
    S = await r.json(); applyStyle(S.style); render(); synced();
  }catch(e){
    $("#dot").classList.add("off");
    $("#syncText").textContent = "加载失败";
    if (!S && app){
      app.innerHTML = `<div class="card sec"><div class="hd"><h2>项目加载失败</h2></div>
        <div class="sub">${esc(e && e.message ? e.message : "网络请求失败")}</div>
        <div style="margin-top:12px"><button class="btn" onclick="load()">重试</button></div></div>`;
    }
  }finally{ loading = false; }
}
function synced(){ $("#dot").classList.remove("off");
  $("#syncText").textContent = (S&&S.readonly?"只读同步 · ":"实时同步 · ") + new Date().toLocaleTimeString("zh-CN",{hour:"2-digit",minute:"2-digit"}); }
async function poll(){
  if (polling || loading || !S) return;
  polling = true;
  try{ const r = await fetch("/api/version");
    if (!r.ok) throw new Error(`HTTP ${r.status}`);
    const j = await r.json(), v = j.version;
    if (j.stale && !window.__staleShown){ window.__staleShown = 1; const d = document.createElement("div");
      d.style.cssText = "position:fixed;top:0;left:0;right:0;z-index:99;background:var(--accent);color:white;padding:8px 16px;font-size:13.5px;text-align:center";
      d.innerHTML = `代码已更新到 v${esc(j.stale)}，但笔记本服务还是旧的：在运行它的终端按 Ctrl+C，再执行 <code style="color:white">python -m bioflow notebook</code> 重开。`;
      document.body.appendChild(d); }
    const rtPoll = route();
    const studioOpen = /^#\/studio\//.test(location.hash);
    const typing = document.activeElement && /TEXTAREA|INPUT|SELECT/.test(document.activeElement.tagName) && (rtPoll.paper || rtPoll.fig || studioOpen || /^#\/lib/.test(location.hash));
    const chatting = typeof CHAT !== "undefined" && (!!CHAT.live || (document.activeElement && document.activeElement.id === "chatIn"));
    const figBusy = typeof FV !== "undefined" && !!(FV.drawing || FV.draft);
    const libBusy = typeof LIB !== "undefined" && !!(LIB.uploading || LIB.editing);
    if (S && v !== S.version && !typing && !figBusy && !libBusy && !chatting){
      if (studioOpen){
        const sr = await fetch("/api/state"); S = await sr.json(); applyStyle(S.style); synced();
      } else {
        LIB.list = null; LIB.item = {}; await load(); toast("文件有更新，已刷新"); document.body.classList.add("flash");
        setTimeout(()=>document.body.classList.remove("flash"),1200);
      }
    } else synced();
  }catch(e){ $("#dot").classList.add("off"); $("#syncText").textContent = "未连接（服务已关闭？）"; }
  finally{ polling = false; }
}
async function post(url, body){
  if (STATIC){ toast("只读快照，不能修改"); return; }
  if (S && S.readonly){ toast("只读模式，不能修改"); return; }
  const r = await fetch(url, {method:"POST", headers:{"Content-Type":"application/json"}, body:JSON.stringify(body)});
  const j = await r.json();
  if (j.state){ S = j.state; render(); }
  if (r.status === 409) toast("这一条刚被别处改过，已刷新");
  else if (!r.ok) toast("保存失败：" + (j.error || r.status));
}
function toast(t){ const el = $("#toast"); el.textContent = t; el.classList.add("on"); clearTimeout(el._t); el._t = setTimeout(()=>el.classList.remove("on"), 1800); }

function ring(pct, size=64, stroke=6, label=true){
  const r = (size-stroke)/2, C = 2*Math.PI*r, off = C*(1-pct/100);
  return `<div class="ring" style="width:${size}px;height:${size}px">
    <svg width="${size}" height="${size}"><circle cx="${size/2}" cy="${size/2}" r="${r}" fill="none" stroke="var(--soft)" stroke-width="${stroke}"/>
    <circle cx="${size/2}" cy="${size/2}" r="${r}" fill="none" stroke="var(--ok)" stroke-width="${stroke}" stroke-linecap="round"
      stroke-dasharray="${C}" stroke-dashoffset="${off}" style="transition:stroke-dashoffset .6s"/></svg>
    ${label ? `<div class="lbl"><div><b>${pct}%</b><small>步骤完成</small></div></div>` : ""}</div>`;
}
const modClass = m => /spatial|visium/i.test(m||"") ? "spatial" : /bulk/i.test(m||"") ? "bulk" : "";
const dsName = (p, id) => id;
