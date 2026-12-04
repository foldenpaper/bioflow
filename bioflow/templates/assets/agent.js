/* ---------------- 问 Antigravity: a chat box on the topic page, driven by the agy CLI ----------------
   The server runs `agy -p … --output-format stream-json` in the BioFlow repo with this topic as context
   (agent_chat.py) and streams NDJSON back. One conversation per topic; it continues until 新对话.
   Approvals stay in Antigravity: a step that needs one is reported here, never approved from the page. */
let CHAT = {key:null, data:null, loading:false, live:null, ctrl:null, draft:"", watch:null};
const chatOpen = () => localStorage.getItem("bf.chatopen") !== "0";

async function loadChat(force){
  if (STATIC) return;
  const p = current(); if (!p || CHAT.loading) return;
  if (!force && CHAT.key === p.name && CHAT.data) return;
  if (CHAT.key !== p.name){ CHAT.live = null; CHAT.draft = ""; }
  CHAT.loading = true;
  try{
    const r = await fetch("/api/agent?project=" + encodeURIComponent(p.name));
    const j = await r.json();
    CHAT.key = p.name; CHAT.data = r.ok ? j : {error: j.error || r.status, history: []};
    paintChat();
    clearTimeout(CHAT.watch);
    if (CHAT.data.running && !CHAT.live) CHAT.watch = setTimeout(()=>loadChat(true), 3000);   // a turn started before a reload
  }catch(_){ /* try again on the next render */ }
  finally{ CHAT.loading = false; }
}

function toolLabel(t){
  const pr = t.params || {}, k = ["CommandLine","command","Path","path","AbsolutePath","query","Query","Uri","url"].find(x => pr[x]);
  const v = k ? pr[k] : Object.values(pr).find(x => typeof x === "string") || "";
  return String(v).length > 120 ? String(v).slice(0,120) + "…" : String(v);
}
function toolRow(t, live){
  const bad = !!t.error, wait = live && t.state !== "DONE";
  const out = t.error || t.output || "";
  return `<details class="ctool ${bad?"bad":""}"><summary><span class="tn">${wait?"⋯":bad?"✗":"✓"} ${esc(t.name)}</span>
    <code>${esc(toolLabel(t))}</code></summary>${out?`<pre>${esc(out)}</pre>`:`<div class="sub xs">（没有输出）</div>`}</details>`;
}
function agentMsg(m, live){
  const tools = live ? Object.values(m.tools||{}) : (m.tools||[]);
  const text = live ? Object.values(m.steps||{}).filter(Boolean).join("\n\n") : m.text;
  let h = `<div class="cmsg a">`;
  if (tools.length) h += `<div class="ctools">${tools.map(t=>toolRow(t, live)).join("")}</div>`;
  if (text) h += `<div class="md">${md(text)}</div>`;
  else if (live) h += `<div class="sub xs">${tools.length ? "正在用工具…" : "Antigravity 正在想…"}</div>`;
  (m.notices||[]).forEach(n => { h += `<div class="cnote">${esc(typeof n === "string" ? n : n.text)}</div>`; });
  if (!live && m.status && m.status !== "SUCCESS")
    h += `<div class="cnote bad">${m.status === "CANCELED" || m.status === "INTERRUPTED" ? "已停止" : "没有完成"}${m.error?`：<pre>${esc(m.error)}</pre>`:""}</div>`;
  if (m.hint) h += `<div class="cnote">${esc(m.hint)}</div>`;
  if (!live && (m.seconds || m.time)) h += `<div class="sub xxs">${esc(m.time||"")}${m.seconds?` · 用时 ${m.seconds} 秒`:""}</div>`;
  return h + `</div>`;
}
function chatSection(){
  if (STATIC) return "";
  const p = current(); if (!p) return "";
  const D = CHAT.key === p.name ? CHAT.data : null, open = chatOpen();
  const st = D && D.status, busy = !!CHAT.live || !!(D && D.running);
  const head = `<div class="hd"><h2>问 Antigravity</h2>
    <span class="sm">${st ? (st.installed ? `${esc(st.version||"agy")} · 在 <code>${esc(st.cwd)}</code>` : `<span class="c-acc">未安装 agy</span>`) : "…"}
      ${D && D.conversation_id ? ` · 接着上次的对话` : ""}</span>
    <span style="margin-left:auto;display:flex;gap:6px">${open && D && (D.history||[]).length ? `<button class="mini" data-chat="new" ${busy?"disabled":""} title="下一条消息开始新对话（旧记录保留）">新对话</button>` : ""}
      <button class="mini" data-chat="fold">${open?"收起":"展开"}</button></span></div>`;
  if (!open) return `<section class="card sec chat" id="chatbox">${head}</section>`;
  let body = "";
  if (!D) body = `<div class="sub xs">加载中…</div>`;
  else if (D.error) body = `<div class="cnote bad">${esc(D.error)}</div>`;
  else {
    if (!st.installed) body += `<div class="cnote">${esc(st.hint)}</div>`;
    const H = D.history || [];
    let log = "";
    H.forEach(m => {
      if (m.role === "user") log += `<div class="cmsg u"><div>${esc(m.text)}</div></div>`;
      else if (m.role === "agent") log += agentMsg(m, false);
      else if (m.role === "new") log += `<div class="csep">新对话</div>`;
    });
    if (CHAT.live) log += agentMsg(CHAT.live, true);
    else if (D.running) log += `<div class="cmsg a"><div class="sub xs">上一条还在处理（页面刷新前发出的），完成后显示在这里…</div></div>`;
    body += log ? `<div class="clog" id="clog">${log}</div>`
      : `<div class="sub xs" style="margin:4px 0 10px">问这个课题的事，例如「现在卡在哪一步？」「有哪些待我选的决策？」。会自动带上课题信息，在 BioFlow 仓库里运行，用你装的 BioFlow 插件；要写文件的操作按插件规则先问你，网页里不会替你批准。</div>`;
    const ro = D.readonly;
    body += `<form class="cin" id="chatForm"><textarea id="chatIn" rows="2" placeholder="${ro?"只读模式不能对话":"问这个课题…  Enter 发送，Shift+Enter 换行"}" ${ro||!st.installed?"disabled":""}>${esc(CHAT.draft)}</textarea>
      ${busy ? `<button class="btn sm" type="button" data-chat="stop">停止</button>` : `<button class="btn sm" type="submit" ${ro||!st.installed?"disabled":""}>发送</button>`}</form>`;
  }
  return `<section class="card sec chat" id="chatbox">${head}${body}</section>`;
}
function paintChat(){
  const box = $("#chatbox"); if (!box) return;
  const focused = document.activeElement && document.activeElement.id === "chatIn";
  const log = $("#clog"), atEnd = !log || log.scrollHeight - log.scrollTop - log.clientHeight < 40;
  const t = document.createElement("div"); t.innerHTML = chatSection(); box.replaceWith(t.firstElementChild);
  const nl = $("#clog"); if (nl && atEnd) nl.scrollTop = nl.scrollHeight;
  if (focused){ const i = $("#chatIn"); if (i){ i.focus(); i.selectionStart = i.selectionEnd = i.value.length; } }
}

async function sendChat(){
  const p = current(), i = $("#chatIn"); if (!p || !i || CHAT.live) return;
  const msg = i.value.trim(); if (!msg) return;
  if (S && S.readonly){ toast("只读模式，不能对话"); return; }
  const D = CHAT.data || {history: []};
  D.history = (D.history || []).concat([{role:"user", text: msg}]);
  CHAT.draft = ""; CHAT.live = {steps:{}, tools:{}, notices:[]};
  paintChat();
  const ctrl = CHAT.ctrl = new AbortController(), key = p.name;
  let done = null;
  try{
    const r = await fetch("/api/agent/chat", {method:"POST", headers:{"Content-Type":"application/json"},
      body: JSON.stringify({project: key, message: msg}), signal: ctrl.signal});
    if (!r.ok){ let e = `HTTP ${r.status}`; try{ e = (await r.json()).error || e; }catch(_){}; throw new Error(e); }
    const rd = r.body.getReader(), dec = new TextDecoder(); let buf = "";
    for (;;){
      const {value, done: end} = await rd.read(); if (end) break;
      buf += dec.decode(value, {stream:true});
      let k; while ((k = buf.indexOf("\n")) >= 0){
        const line = buf.slice(0, k).trim(); buf = buf.slice(k + 1); if (!line) continue;
        let ev; try{ ev = JSON.parse(line); }catch(_){ continue; }
        const L = CHAT.live; if (!L || CHAT.key !== key) continue;
        if (ev.type === "text") L.steps[ev.step] = ev.text;
        else if (ev.type === "tool") L.tools[ev.step] = ev;
        else if (ev.type === "notice") L.notices.push(ev.text);
        else if (ev.type === "done") done = ev;
        if (location.hash.startsWith(`#/p/${encodeURIComponent(key)}`) && !/\/(info|report|paper|s|run|trace|fig)\b/.test(location.hash)) paintChat();
      }
    }
  }catch(e){
    if (e.name !== "AbortError") toast("没发出去：" + e.message);
  }finally{
    CHAT.live = null; CHAT.ctrl = null;
    if (done && done.status === "NOT_INSTALLED") toast("没找到 agy");
    await loadChat(true);   // the server's record is the truth (tools, status, hints)
  }
}

document.addEventListener("click", async e => {
  const b = e.target.closest("[data-chat]"); if (!b) return;
  const p = current(); if (!p) return;
  const a = b.dataset.chat;
  if (a === "fold"){ localStorage.setItem("bf.chatopen", chatOpen() ? "0" : "1"); paintChat(); if (chatOpen()) loadChat(); return; }
  if (a === "stop"){
    await fetch("/api/agent/stop", {method:"POST", headers:{"Content-Type":"application/json"}, body: JSON.stringify({project: p.name})});
    toast("已让 Antigravity 停下"); return; }
  if (a === "new"){
    const r = await fetch("/api/agent/new", {method:"POST", headers:{"Content-Type":"application/json"}, body: JSON.stringify({project: p.name})});
    if (r.ok){ toast("下一条消息开始新对话"); loadChat(true); } return; }
});
document.addEventListener("input", e => { if (e.target.id === "chatIn") CHAT.draft = e.target.value; });
document.addEventListener("keydown", e => {
  if (e.target.id === "chatIn" && e.key === "Enter" && !e.shiftKey && !e.isComposing){ e.preventDefault(); sendChat(); }
});
document.addEventListener("submit", e => { if (e.target.id === "chatForm"){ e.preventDefault(); sendChat(); } });
