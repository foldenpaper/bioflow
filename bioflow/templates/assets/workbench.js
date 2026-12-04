/* ---------------- Co-Scientist Workbench: multi-agent hypotheses, Elo tournament, provenance, steering ---------------- */
let CW = {key: "", tab: "board", sel: "", addOpen: false, debatePair: null, evolveFrom: null, briefRole: "", briefData: null, editMeta: false};
let COSCI = null;

const CS_STATUS_ZH = {
  proposed: "候选假设", reviewed: "已评审", evolved: "演化假设", promoted: "已采纳方案",
  testing: "小课题验证中", supported: "数据支持", contradicted: "与数据矛盾", mixed: "部分支持", archived: "已归档",
};
const CS_EMP_ZH = {
  supported: "数据支持", contradicted: "数据矛盾", mixed: "混合证据", inconclusive: "未达显著", untested: "待验证",
};
const CS_ROLE_ZH = {wet_lab: "湿实验", computational: "生信", pi: "PI", user: "研究者", agent: "Agent"};
const CS_EFF_ZH = {quick: "快速扫描", standard: "标准锦标赛", deep: "深度演化"};
const CS_TIER_ZH = {auto: "自动分层", local: "本地 Tier-1", colab: "Colab v5e1"};
const CS_AGENTS = [
  ["generate", "Generation", "文献与数据假设生成"],
  ["reflect", "Reflection", "同行评审与逻辑纠错"],
  ["proximity", "Proximity", "语义聚类与去重"],
  ["rank", "Ranking", "成对辩论与 Elo 锦标赛"],
  ["evolve", "Evolution", "高分假设演化与融合"],
  ["meta_review", "Meta-Review", "全局元评审与实验路线"],
];

function cosciRailCard(p){
  const cs = p.co_scientist, rp = `#/p/${encodeURIComponent(p.name)}/workbench`;
  if (!cs){
    return `<section class="card sec"><div class="hd"><h2>Co-Scientist</h2><div class="hact"><a class="btn ghost sm" href="${rp}">开启工作台</a></div></div>
      <div class="sub xs">多智能体假设生成、同行评审、Elo 辩论锦标赛与湿实验引导。</div></section>`;
  }
  const top = cs.top;
  return `<section class="card sec"><div class="hd"><h2>Co-Scientist <small>${esc(CS_EFF_ZH[cs.effort] || cs.effort)} · R${cs.round || 1}</small></h2>
      <div class="hact"><a class="btn ghost sm" href="${rp}">打开 →</a></div></div>
    <div class="sub xs">${cs.n_hypotheses} 条假设 · ${cs.n_reviews} 份评审 · ${cs.n_debates} 场辩论${cs.n_supported ? ` · <span class="c-ok">${cs.n_supported} 支持</span>` : ""}${cs.active_steering ? ` · <span class="c-acc">${cs.active_steering} 条引导</span>` : ""}</div>
    ${top ? `<div class="cs-mini-top"><span class="cs-elo sm">${Number(top.elo || 1200).toFixed(0)}</span><b>${esc(top.id)}</b><span>${esc(top.title)}</span></div>` : ""}
  </section>`;
}

async function cosciFetch(p){
  const r = await fetch("/api/cosci?project=" + encodeURIComponent(p.name));
  if (!r.ok) throw new Error(`HTTP ${r.status}`);
  COSCI = await r.json();
}

async function cosciPost(p, act, body){
  if (STATIC || (S && S.readonly)){ toast("只读模式，不能修改"); return null; }
  const r = await fetch("/api/cosci/" + act, {
    method: "POST",
    headers: {"Content-Type": "application/json"},
    body: JSON.stringify({project: p.name, ...body}),
  });
  const j = await r.json();
  if (!r.ok){ toast("操作失败：" + (j.error || r.status)); return null; }
  if (j.state){ S = j.state; }
  COSCI = j;
  return j;
}

function csEvChips(p, h){
  const list = h.evidence_resolved || [];
  if (!list.length) return "";
  const rp = `#/p/${encodeURIComponent(p.name)}`;
  return `<div class="cs-evrow">${list.map(e => {
    if (e.kind === "literature"){
      const cls = e.verified ? "ok" : e.status === "missing" ? "bad" : "warn";
      const lbl = `@${e.ref}`;
      return e.url
        ? `<a class="cs-ev ${cls}" href="${esc(e.url)}" target="_blank" rel="noopener noreferrer" title="${esc(e.citation || lbl)}">📄 ${esc(lbl)}</a>`
        : `<span class="cs-ev ${cls}" title="${esc(e.citation || lbl)}">📄 ${esc(lbl)}</span>`;
    }
    if (e.kind === "table"){
      const cls = e.verified ? "ok" : "bad";
      return `<a class="cs-ev ${cls}" href="#/studio/${encodeURIComponent(p.name)}/tables" title="${esc(e.ref + (e.stats ? " · " + e.stats : ""))}">📊 ${esc(e.label || e.ref)}</a>`;
    }
    if (e.kind === "figure"){
      const cls = e.verified ? "ok" : "bad";
      return `<a class="cs-ev ${cls}" href="${rp}/trace/${encodeURIComponent(e.ref)}" title="点击查看图像与溯源：${esc(e.ref)}">🖼 ${esc(e.label || e.ref)}</a>`;
    }
    return `<span class="cs-ev" title="${esc(e.ref)}">🔗 ${esc(e.label || e.ref)}</span>`;
  }).join("")}</div>`;
}

function csSteeringBar(p, W){
  const wb = W.workbench || {}, effs = W.effort_profiles || {};
  const notes = wb.steering_notes || [], activeNotes = notes.filter(n => n.status === "active");
  const curEff = effs[wb.effort] || {};
  const dis = STATIC || (S && S.readonly);
  return `<section class="card sec cs-steer">
    <div class="hd">
      <h2>研究目标与可控算力 <small>Steerable Compute · 第 ${wb.round || 1} 轮</small></h2>
      <div class="hact">
        <div class="seg-btn">
          ${["quick", "standard", "deep"].map(k => `<button data-cs-effort="${k}" class="${wb.effort === k ? "on" : ""}" title="${esc((effs[k] || {}).description || "")}">${esc(CS_EFF_ZH[k])}</button>`).join("")}
        </div>
        <select id="csTier" class="cs-sel" title="计算分层路由（Tier-1 本地 / Tier-2 Colab v5e1）" ${dis ? "disabled" : ""}>
          ${["auto", "local", "colab"].map(t => `<option value="${t}" ${wb.compute_tier === t ? "selected" : ""}>${esc(CS_TIER_ZH[t])}</option>`).join("")}
        </select>
      </div>
    </div>
    <div class="sub xs" style="margin-bottom:10px">${esc(curEff.description || "")}</div>
    <form class="cs-goal-row" id="csGoalForm">
      <input id="csGoalInput" value="${esc(wb.goal || "")}" placeholder="自然语言研究目标，例如：解析肝损伤中巨噬细胞-纤维化交互驱动靶点" ${dis ? "disabled" : ""}>
      <input id="csFocusInput" value="${esc((wb.focus_areas || []).join(", "))}" placeholder="聚焦方向（逗号分隔，如 SPP1, 空间损伤区）" ${dis ? "disabled" : ""}>
      <input id="csConsInput" value="${esc((wb.constraints || []).join(", "))}" placeholder="约束条件（如 可成药膜蛋白/分泌因子）" ${dis ? "disabled" : ""}>
      <input id="csAvoidInput" value="${esc((wb.avoid || []).join(", "))}" placeholder="排除方向（如 广谱细胞周期基因）" ${dis ? "disabled" : ""}>
      ${dis ? "" : `<button class="btn sm">保存引导</button>`}
    </form>
    <div class="cs-notes-box">
      <div class="row" style="gap:8px;flex-wrap:wrap;margin-bottom:6px">
        <b style="font-size:12.5px">团队协作引导指令</b>
        <span class="sub xs">湿实验观察、生信约束与 PI 批示会直接注入每一轮 Agent 上下文</span>
      </div>
      ${activeNotes.length ? `<div class="cs-nlist">${activeNotes.map(n => `<div class="cs-note">
        <span class="chip">${esc(CS_ROLE_ZH[n.role] || n.role)}</span>
        <span class="cs-ntxt">${esc(n.text)}</span>
        <span class="sub xxs">${esc((n.at || "").slice(5, 16))}</span>
        ${dis ? "" : `<button class="mini" data-cs-note-done="${esc(n.id)}">已吸收</button>`}
      </div>`).join("")}</div>` : `<div class="sub xs">暂无待吸收的引导指令。</div>`}
      ${dis ? "" : `<form class="cs-nform" id="csNoteForm">
        <select id="csNoteRole"><option value="wet_lab">湿实验观察</option><option value="computational">生信约束</option><option value="pi">PI 指示</option></select>
        <input id="csNoteText" placeholder="写下新发现或实验限制，如：免疫组化显示早期浸润以中性粒细胞为主，优先聚焦分泌因子…" autocomplete="off">
        <button class="btn ghost sm">注入引导</button>
      </form>`}
    </div>
  </section>`;
}

function csAddForm(){
  if (!CW.addOpen) return "";
  return `<section class="card sec cform"><div class="hd"><h2>提出新假设 <small>支持 [@key] 内联文献引用与结构化可验证预测</small></h2>
      <div class="hact"><button class="mini" data-cs-act="closeadd">取消</button></div></div>
    <form id="csAddForm" class="cs-form">
      <input id="csNewTitle" required placeholder="假设标题（简明机制，如：SPP1+ 巨噬细胞驱动肝星状细胞胶原重塑）">
      <textarea id="csNewStmt" rows="3" required placeholder="完整假设陈述，可直接写 [@key] 文献引用"></textarea>
      <input id="csNewMech" placeholder="分子/细胞机制（可选）">
      <div class="cs-grid3">
        <input id="csNewGenes" placeholder="关键基因（逗号分隔，如 SPP1, CD44, COL1A1）">
        <input id="csNewPathways" placeholder="关键通路（逗号分隔）">
        <input id="csNewCells" placeholder="细胞类型/空间域（逗号分隔）">
      </div>
      <input id="csNewPred" placeholder="可验证预测（分号分隔，如 gene:SPP1:up; fraction:Macrophage:up; pathway:TGF_BETA:up）">
      <div class="row" style="gap:8px"><button class="btn sm">加入假设池</button><button type="button" class="btn ghost sm" data-cs-act="closeadd">取消</button></div>
    </form></section>`;
}

function csInspector(p, W, h){
  if (!h) return `<section class="card sec"><div class="empty">点击左侧任意假设，查看机制、证据核验、同行评审、演化谱系与团队讨论。</div></section>`;
  const revs = (W.reviews || []).filter(r => r.hypothesis_id === h.id);
  const emp = h.empirical || {}, aud = h.audit || {checks: [], issues: []};
  const dis = STATIC || (S && S.readonly);
  const rs = (h.review_summary || {}).scores || {};
  const axisBar = (lbl, val) => `<div class="cs-ax"><span>${lbl}</span><div class="cs-bar"><i style="width:${Math.round((Number(val || 0) / 5) * 100)}%"></i></div><b>${val != null ? Number(val).toFixed(1) : "—"}</b></div>`;

  let html = `<section class="card sec cs-insp">
    <div class="row" style="gap:8px;align-items:baseline;flex-wrap:wrap">
      <span class="cs-elo">${Number(h.elo || 1200).toFixed(0)}</span>
      <b>${esc(h.id)}</b>
      <span class="chip">${esc(CS_STATUS_ZH[h.status] || h.status)}</span>
      ${h.cluster ? `<span class="chip">聚类 C${h.cluster}</span>` : ""}
    </div>
    <h3 style="margin:10px 0 6px;font:600 18px/1.35 var(--serif)">${esc(h.title)}</h3>
    <div class="md" style="font-size:13.5px">${citeHtml(md(h.statement || ""), W.refs)}</div>
    ${h.mechanism ? `<div class="sub s125" style="margin-top:8px"><b>机制：</b>${citeHtml(esc(h.mechanism), W.refs)}</div>` : ""}
    ${h.parents && h.parents.length ? `<div class="sub xs" style="margin-top:6px">演化来源：${h.parents.map(x => `<code>${esc(x)}</code>`).join(" + ")}（${esc(h.evolution_mode || "")}）</div>` : ""}
    <div class="cs-tags" style="margin-top:8px">
      ${(h.genes || []).map(g => `<span class="cs-tag g">${esc(g)}</span>`).join("")}
      ${(h.pathways || []).map(pw => `<span class="cs-tag p">${esc(pw)}</span>`).join("")}
      ${(h.cell_types || []).map(ct => `<span class="cs-tag c">${esc(ct)}</span>`).join("")}
    </div>
    ${csEvChips(p, h)}
    ${dis ? "" : `<div class="ractions">
      <button class="btn sm" data-cs-promote="${esc(h.id)}" ${W.has_plan ? "" : "disabled title='请先创建 plan.yaml'"}>采纳到 plan.yaml</button>
      <button class="btn ghost sm" data-cs-spawn="${esc(h.id)}">派生验证小课题</button>
      <button class="btn ghost sm" data-cs-evolve="${esc(h.id)}">演化 / 细化</button>
      <button class="mini" data-cs-vote="${esc(h.id)}" data-vact="${(h.human_votes || {}).pinned ? "unpin" : "pin"}">${(h.human_votes || {}).pinned ? "取消置顶" : "☆ 置顶"}</button>
    </div>`}

    <div class="cs-subhd">可验证预测与实证核验 <span class="chip">${esc(CS_EMP_ZH[emp.status] || emp.status || "待验证")}</span></div>
    ${(h.predictions || []).length ? `<ul class="cs-plist">${h.predictions.map(pr => `<li>${esc(
      pr.measure === "expression" ? `基因 ${pr.gene} ${pr.direction === "up" ? "上调" : "下调"}${pr.cell_type ? " (" + pr.cell_type + ")" : ""}` :
      pr.measure === "fraction" ? `细胞比例 ${pr.cell_type} ${pr.direction === "up" ? "升高" : "降低"}` :
      pr.measure === "pathway" ? `通路 ${pr.pathway} ${pr.direction === "up" ? "激活" : "抑制"}` :
      pr.readout || pr.assay || JSON.stringify(pr)
    )}</li>`).join("")}</ul>` : `<div class="sub xs">尚未填写结构化可验证预测。</div>`}
    ${(emp.matches || []).length ? `<div class="cs-matches">${emp.matches.map(m => `<div class="cs-m ${esc(m.verdict)}">
      <b>${esc(m.target)}</b> <span>${esc(m.observed)}</span> <small>${esc(CS_EMP_ZH[m.verdict] || m.verdict)} · ${esc(m.dataset || m.table)}</small>
    </div>`).join("")}</div>` : `<div class="sub xs" style="margin-top:4px">${esc(emp.summary || "点击顶部「数据自动验证」与 results/tables 对照。")}</div>`}

    <div class="cs-subhd">严谨性审计 <span class="sub xs">${aud.ok ? "✓ 通过" : `${aud.issues.length} 项待补`}</span></div>
    <div class="cs-aud">${(aud.checks || []).map(c => `<div class="${c.ok ? "c-ok" : "c-bad"}">${c.ok ? "✓" : "⚠"} ${esc(c.name)}: ${esc(c.detail)}</div>`).join("")}</div>

    <div class="cs-subhd">同行评审（Reflection · ${revs.length} 份）</div>
    ${revs.length ? `<div class="cs-axes">
      ${axisBar("新颖度", rs.novelty)}${axisBar("合理性", rs.plausibility)}
      ${axisBar("可检验性", rs.testability)}${axisBar("证据扎实度", rs.grounding)}
    </div>${revs.slice().reverse().map(r => `<div class="cs-rev">
      <div class="row" style="gap:6px"><b>${esc(r.id)}</b><span class="sub xs">${esc(r.reviewer)} · 综合 ${r.scores.overall}/5 · ${esc(r.verdict)}</span></div>
      ${(r.strengths || []).length ? `<div class="sub xs"><b>优势：</b>${esc(r.strengths.join("；"))}</div>` : ""}
      ${(r.weaknesses || []).length ? `<div class="sub xs c-bad"><b>不足：</b>${esc(r.weaknesses.join("；"))}</div>` : ""}
      ${(r.suggestions || []).length ? `<div class="sub xs"><b>建议：</b>${esc(r.suggestions.join("；"))}</div>` : ""}
    </div>`).join("")}` : `<div class="sub xs">暂无评审记录。</div>`}
    ${dis ? "" : `<details class="cs-det"><summary>＋ 提交人工评审</summary>
      <form id="csRevForm" data-hid="${esc(h.id)}" class="cs-form" style="margin-top:8px">
        <div class="cs-grid4">
          <label>新颖<input type="number" id="rvNov" min="1" max="5" step="0.5" value="4"></label>
          <label>合理<input type="number" id="rvPla" min="1" max="5" step="0.5" value="4"></label>
          <label>可测<input type="number" id="rvTes" min="1" max="5" step="0.5" value="4"></label>
          <label>证据<input type="number" id="rvGrd" min="1" max="5" step="0.5" value="4"></label>
        </div>
        <select id="rvVerd"><option value="strong">strong（强力推荐）</option><option value="revise" selected>revise（建议细化）</option><option value="weak">weak（偏弱）</option><option value="reject">reject（排除）</option></select>
        <input id="rvStr" placeholder="主要优势（分号分隔）">
        <input id="rvWeak" placeholder="主要不足或潜在混杂（分号分隔）">
        <input id="rvSug" placeholder="改进或验证建议（分号分隔）">
        <button class="btn sm">保存评审</button>
      </form></details>`}

    <div class="cs-subhd">协作讨论（${(h.comments || []).length}）</div>
    ${(h.comments || []).map(c => `<div class="cs-cmt"><span class="chip">${esc(CS_ROLE_ZH[c.role] || c.role)}</span> <span>${esc(c.text)}</span> <span class="sub xxs">${esc((c.at || "").slice(5, 16))}</span></div>`).join("") || `<div class="sub xs">暂无讨论。</div>`}
    ${dis ? "" : `<form id="csCmtForm" data-hid="${esc(h.id)}" class="cs-nform" style="margin-top:8px">
      <select id="csCmtRole"><option value="wet_lab">湿实验</option><option value="computational">生信</option><option value="pi">PI</option></select>
      <input id="csCmtText" placeholder="写下针对 ${esc(h.id)} 的评论或实验可行性反馈…" autocomplete="off">
      <button class="btn ghost sm">发送</button>
    </form>`}
  </section>`;

  if (CW.evolveFrom === h.id && !dis){
    html += `<section class="card sec cform"><div class="hd"><h2>演化假设 ${esc(h.id)}</h2><div class="hact"><button class="mini" data-cs-act="closeevolve">关闭</button></div></div>
      <form id="csEvolveForm" data-parent="${esc(h.id)}" class="cs-form">
        <select id="csEvMode"><option value="refine">refine（根据评审细化）</option><option value="combine">combine（合并其他假设）</option><option value="contrast">contrast（提出竞争性对照假设）</option></select>
        <input id="csEvExtra" placeholder="若为 combine，填第二个父假设 ID（如 H2，可选）">
        <input id="csEvTitle" required value="${esc(h.title + "（演化版）")}">
        <textarea id="csEvStmt" rows="3" required>${esc(h.statement)}</textarea>
        <button class="btn sm">生成演化假设</button>
      </form></section>`;
  }
  return html;
}

function csBoardTab(p, W){
  const hyps = (W.hypotheses || []).filter(h => h.status !== "archived");
  if (!hyps.length){
    return `<section class="card sec"><div class="empty">假设池为空。点击上方「从结果表提炼假设」或「＋ 新假设」，或让 AI Agent 运行 <code>python -m bioflow cosci brief ${esc(p.name)} generate</code> 开始生成竞争假设。</div></section>`;
  }
  if (!CW.sel || !hyps.some(h => h.id === CW.sel)) CW.sel = hyps[0].id;
  const sel = hyps.find(h => h.id === CW.sel) || hyps[0];
  const dis = STATIC || (S && S.readonly);
  const cards = hyps.map((h, idx) => {
    const emp = h.empirical || {}, hv = h.human_votes || {}, rs = (h.review_summary || {}).scores || {};
    const on = h.id === sel.id;
    return `<article class="card cs-hcard ${on ? "on" : ""}" data-cs-sel="${esc(h.id)}">
      <div class="cs-htop">
        <span class="cs-rank">#${idx + 1}</span>
        <span class="cs-elo">${Number(h.elo || 1200).toFixed(0)}</span>
        <b>${esc(h.id)}</b>
        <span class="sub xs">${h.wins}-${h.losses}-${h.draws}</span>
        <span class="chip cs-st-${esc(h.status)}">${esc(CS_STATUS_ZH[h.status] || h.status)}</span>
        ${emp.status && emp.status !== "untested" ? `<span class="chip cs-emp-${esc(emp.status)}">${esc(CS_EMP_ZH[emp.status] || emp.status)}</span>` : ""}
        ${h.cluster ? `<span class="chip">C${h.cluster}</span>` : ""}
        ${hv.pinned ? `<span class="c-acc" title="已置顶">★</span>` : ""}
        ${rs.overall ? `<span class="sub xs" style="margin-left:auto">评审 ${rs.overall}/5</span>` : ""}
      </div>
      <h4>${esc(h.title)}</h4>
      <div class="cs-stmt">${citeHtml(esc(h.statement), W.refs)}</div>
      ${csEvChips(p, h)}
      <div class="cs-hfoot">
        <span class="sub xxs">${h.parents && h.parents.length ? `↳ ${esc(h.evolution_mode)} ← ${esc(h.parents.join("+"))} · ` : ""}来源：${esc(h.by || "")}</span>
        ${dis ? "" : `<span class="cs-hacts">
          <button class="mini" data-cs-vote="${esc(h.id)}" data-vact="up" title="赞同">👍 ${hv.up || 0}</button>
          <button class="mini" data-cs-vote="${esc(h.id)}" data-vact="down" title="质疑">👎 ${hv.down || 0}</button>
        </span>`}
      </div>
    </article>`;
  }).join("");
  return `<div class="cs-split"><div class="cs-list">${cards}</div><aside class="cs-rail">${csInspector(p, W, sel)}</aside></div>`;
}

function csTournamentTab(p, W){
  const sug = W.suggested_matches || [], debs = (W.debates || []).slice().reverse();
  const byIdH = Object.fromEntries((W.hypotheses || []).map(h => [h.id, h]));
  const dis = STATIC || (S && S.readonly);
  let h = `<section class="card sec"><div class="hd"><h2>推荐下一轮辩论对阵 <small>Swiss + 跨聚类优先匹配</small></h2>
      ${dis ? "" : `<div class="hact"><button class="btn ghost sm" data-cs-act="tournament">运行实证自动锦标赛</button></div>`}</div>
    ${sug.length ? `<div class="cs-suglist">${sug.map(m => `<div class="cs-sug">
      <div><b>${esc(m.a)}</b> (${Number(m.a_elo).toFixed(0)}) ${esc(m.a_title)} <span class="c-acc">vs</span> <b>${esc(m.b)}</b> (${Number(m.b_elo).toFixed(0)}) ${esc(m.b_title)}
        <div class="sub xxs">Elo 差 ${m.elo_gap} · ${m.cross_cluster ? "跨聚类对决" : "同聚类对决"}</div></div>
      ${dis ? "" : `<button class="btn ghost sm" data-cs-judge="${esc(m.a)}:${esc(m.b)}">裁决对决</button>`}
    </div>`).join("")}</div>` : `<div class="empty">至少需要 2 条活跃假设才能组织 Elo 辩论锦标赛。</div>`}
  </section>`;

  if (CW.debatePair && !dis){
    const [a, b] = CW.debatePair;
    h += `<section class="card sec cform"><div class="hd"><h2>辩论裁决：${esc(a)} vs ${esc(b)}</h2><div class="hact"><button class="mini" data-cs-act="closedebate">取消</button></div></div>
      <div class="sub xs" style="margin-bottom:8px"><b>${esc(a)}</b>：${esc((byIdH[a] || {}).title || "")}<br><b>${esc(b)}</b>：${esc((byIdH[b] || {}).title || "")}</div>
      <form id="csDebateForm" data-a="${esc(a)}" data-b="${esc(b)}" class="cs-form">
        <select id="csDebWin"><option value="${esc(a)}">${esc(a)} 胜出</option><option value="${esc(b)}">${esc(b)} 胜出</option><option value="draw">平局 (draw)</option></select>
        <textarea id="csDebRat" rows="3" required placeholder="辩论裁决理由（机制说服力、可证伪性、证据强度、与实验目标契合度）"></textarea>
        <input id="csDebDiff" placeholder="关键分歧点（分号分隔，可选）">
        <button class="btn sm">提交裁决并更新 Elo</button>
      </form></section>`;
  }

  h += `<section class="card sec"><div class="hd"><h2>辩论记录 <small>debates.jsonl · 共 ${debs.length} 场</small></h2></div>
    ${debs.length ? debs.map(d => {
      const da = (d.delta || {})[d.a] || 0, db = (d.delta || {})[d.b] || 0;
      return `<div class="cs-deb">
        <div class="row" style="gap:8px;flex-wrap:wrap">
          <b>${esc(d.id)}</b><span class="chip">R${d.round || 1}</span>
          <span><b class="${d.winner === d.a ? "c-ok" : ""}">${esc(d.a)}</b> (${Number((d.elo_after || {})[d.a] || 1200).toFixed(1)} <small class="${da >= 0 ? "c-ok" : "c-bad"}">${da >= 0 ? "+" : ""}${da}</small>)</span>
          <span class="sub">vs</span>
          <span><b class="${d.winner === d.b ? "c-ok" : ""}">${esc(d.b)}</b> (${Number((d.elo_after || {})[d.b] || 1200).toFixed(1)} <small class="${db >= 0 ? "c-ok" : "c-bad"}">${db >= 0 ? "+" : ""}${db}</small>)</span>
          <span class="sub xs" style="margin-left:auto">${esc(d.judge || "")} · ${esc((d.at || "").slice(5, 16))}</span>
        </div>
        <div class="sub s125" style="margin-top:6px">${esc(d.rationale || "")}</div>
        ${(d.key_differences || []).length ? `<div class="sub xs" style="margin-top:4px">分歧：${esc(d.key_differences.join(" · "))}</div>` : ""}
      </div>`;
    }).join("") : `<div class="empty">还没有辩论记录。</div>`}
  </section>`;
  return h;
}

function csProximityTab(p, W){
  const prox = W.proximity || {clusters: [], pairs: [], near_duplicates: []};
  const hyps = W.hypotheses || [], byIdH = Object.fromEntries(hyps.map(h => [h.id, h]));
  const evolved = hyps.filter(h => (h.parents || []).length);
  const dis = STATIC || (S && S.readonly);
  let h = `<section class="card sec"><div class="hd"><h2>Proximity 相似聚类与去重 <small>${(prox.clusters || []).length} 个聚类 · ${(prox.near_duplicates || []).length} 对高相似</small></h2>
      ${dis ? "" : `<div class="hact"><button class="btn ghost sm" data-cs-act="proximity">重算聚类</button></div>`}</div>
    ${(prox.near_duplicates || []).length ? `<div class="dec n" style="margin-bottom:12px"><h4>检测到近重复假设</h4><div class="sub">${prox.near_duplicates.map(x => `${x.a} ≈ ${x.b}（相似度 ${Math.round(x.score * 100)}%）`).join(" · ")} — 建议合并或归档以保持探索多样性。</div></div>` : ""}
    ${(prox.clusters || []).length ? `<div class="grid">${prox.clusters.map(c => `<div class="card" style="padding:14px 16px">
      <div class="row" style="gap:8px"><span class="chip">聚类 C${c.id}</span><b>${esc(c.label)}</b><span class="sub xs" style="margin-left:auto">最高 Elo ${c.top_elo}</span></div>
      <ul class="cs-plist" style="margin-top:8px">${(c.members || []).map(mid => {
        const mh = byIdH[mid] || {title: mid, elo: 1200};
        return `<li><b>${esc(mid)}</b> (${Number(mh.elo || 1200).toFixed(0)}) · ${esc(mh.title)}</li>`;
      }).join("")}</ul></div>`).join("")}</div>` : `<div class="empty">点击「重算聚类」构建假设相似度图谱。</div>`}
  </section>`;

  h += `<section class="card sec"><div class="hd"><h2>假设演化谱系 <small>Evolution Lineage · ${evolved.length} 条演化假设</small></h2></div>
    ${evolved.length ? `<ul class="cs-plist">${evolved.map(x => `<li>${x.parents.map(pid => `<code>${esc(pid)}</code>`).join(" + ")} → <b>${esc(x.id)}</b>（${esc(x.evolution_mode)} · Elo ${Number(x.elo).toFixed(0)}）· ${esc(x.title)}</li>`).join("")}</ul>`
      : `<div class="empty">还没有演化假设。可在排行页选中高分假设后点「演化 / 细化」，或运行 Evolution Agent。</div>`}
  </section>`;
  return h;
}

function csMetaTab(p, W){
  const dis = STATIC || (S && S.readonly);
  let h = `<section class="card sec"><div class="hd"><h2>元评审综合（Meta-Review）<small>co_scientist/meta_review.md</small></h2>
      ${dis ? "" : `<div class="hact">
        <button class="btn ghost sm" data-cs-act="draftmeta">自动起草元评审</button>
        <button class="btn ghost sm" data-cs-act="togglemeta">${CW.editMeta ? "预览" : "编辑"}</button>
      </div>`}</div>`;
  if (CW.editMeta && !dis){
    h += `<form id="csMetaForm" class="cs-form"><textarea id="csMetaText" rows="16">${esc(W.meta_review || "")}</textarea>
      <div class="row" style="gap:8px"><button class="btn sm">保存元评审</button><button type="button" class="btn ghost sm" data-cs-act="togglemeta">取消</button></div></form>`;
  } else if ((W.meta_review || "").trim()){
    h += `<div class="md">${citeHtml(md(W.meta_review), W.refs)}</div>`;
  } else {
    h += `<div class="empty">还没有元评审。点击「自动起草元评审」综合当前排行榜、评审意见与实证核验，或由 Meta-Review Agent 撰写。</div>`;
  }
  h += `</section>`;

  h += `<section class="card sec"><div class="hd"><h2>6 角色多智能体协同协议 <small>Claude / Codex / Antigravity 共享命令行入口</small></h2></div>
    <div class="cs-agents">${CS_AGENTS.map(([id, name, desc]) => `<div class="cs-ag ${CW.briefRole === id ? "on" : ""}">
      <b>${name}</b><div class="sub xs">${desc}</div>
      <code>python -m bioflow cosci brief ${esc(p.name)} ${id}</code>
      ${STATIC ? "" : `<button class="mini" style="margin-top:6px" data-cs-brief="${id}">查看任务包</button>`}
    </div>`).join("")}</div>
    ${CW.briefData ? `<pre class="code" style="margin-top:12px;max-height:280px;overflow:auto">${esc(JSON.stringify(CW.briefData, null, 2))}</pre>` : ""}
  </section>`;
  return h;
}

async function workbenchPage(p){
  if (CW.key !== p.name){
    CW = {key: p.name, tab: "board", sel: "", addOpen: false, debatePair: null, evolveFrom: null, briefRole: "", briefData: null, editMeta: false};
    COSCI = null;
  }
  $("#crumb").innerHTML = `/ <a href="#/">全部项目</a> / <a href="#/g/${encodeURIComponent(p.program)}">${esc(p.program)}</a> / <a href="#/p/${encodeURIComponent(p.name)}">${esc(p.kind === "main" ? "主课题" : p.folder)}</a> / Co-Scientist 工作台`;
  if (STATIC){
    const cs = p.co_scientist;
    $("#app").innerHTML = `<section class="phead"><div><a class="back" href="#/p/${encodeURIComponent(p.name)}">← ${esc(p.topic)}</a><h1 style="margin-top:12px">Co-Scientist 工作台</h1></div></section>
      <section class="card sec"><div class="empty">只读静态快照仅显示摘要${cs ? `（${cs.n_hypotheses} 条假设 · ${cs.n_debates} 场辩论）` : ""}；运行 <code>python -m bioflow notebook</code> 打开完整交互工作台。</div></section>`;
    return;
  }
  if (!COSCI) $("#app").innerHTML = `<section class="phead"><h1>加载 Co-Scientist 工作台…</h1></section>`;
  try{
    await cosciFetch(p);
  }catch(e){
    $("#app").innerHTML = `<div class="card sec empty">加载失败：${esc(e.message)}</div>`;
    return;
  }
  renderWorkbench(p);
}

function renderWorkbench(p){
  const W = COSCI || {}, hyps = (W.hypotheses || []).filter(h => h.status !== "archived");
  const dis = STATIC || (S && S.readonly);
  const back = `<a class="back" href="#/p/${encodeURIComponent(p.name)}">← ${esc(p.topic)}</a>`;
  let h = `<section class="phead"><div style="flex:1;min-width:280px">${back}
    <div class="eyebrow" style="margin-top:10px">Co-Scientist Workbench</div>
    <h1>科学假设与辩论工作台</h1>
    <div class="pmeta"><b>${hyps.length}</b> 条活跃假设 · <b>${(W.reviews || []).length}</b> 份评审 · <b>${(W.debates || []).length}</b> 场 Elo 辩论 · <b>${((W.proximity || {}).clusters || []).length}</b> 个聚类 · 内联文献与数据溯源</div></div>
    ${dis ? "" : `<div class="pact">
      <button class="btn sm" data-cs-act="openadd">＋ 新假设</button>
      <button class="btn ghost sm" data-cs-act="seed">从结果表提炼</button>
      <button class="btn ghost sm" data-cs-act="verify">数据自动验证</button>
      <button class="btn ghost sm" data-cs-act="proximity">重算聚类</button>
    </div>`}</section>`;

  h += csSteeringBar(p, W);
  h += csAddForm();

  const tabs = [
    ["board", `假设排行 (${hyps.length})`],
    ["tournament", `锦标赛辩论 (${(W.debates || []).length})`],
    ["proximity", `聚类与演化 (${((W.proximity || {}).clusters || []).length})`],
    ["meta", "元评审与 Agent"],
  ];
  h += `<div class="tabs ptabs">${tabs.map(([id, lbl]) => `<button class="${CW.tab === id ? "on" : ""}" data-cs-tab="${id}">${lbl}</button>`).join("")}</div>`;

  if (CW.tab === "board") h += csBoardTab(p, W);
  else if (CW.tab === "tournament") h += csTournamentTab(p, W);
  else if (CW.tab === "proximity") h += csProximityTab(p, W);
  else h += csMetaTab(p, W);

  $("#app").innerHTML = h;
  document.title = `Co-Scientist 工作台 · ${p.topic}`;
}

/* ---------------- event delegation for Co-Scientist Workbench ---------------- */
document.addEventListener("click", async e => {
  const p = current();
  if (!p || !route().workbench) return;

  const tab = e.target.closest("[data-cs-tab]");
  if (tab){ CW.tab = tab.dataset.csTab; renderWorkbench(p); return; }

  const sel = e.target.closest("[data-cs-sel]");
  if (sel && !e.target.closest("button,a")){ CW.sel = sel.dataset.csSel; CW.evolveFrom = null; renderWorkbench(p); return; }

  const eff = e.target.closest("[data-cs-effort]");
  if (eff){
    if (await cosciPost(p, "steer", {effort: eff.dataset.csEffort})){ renderWorkbench(p); toast("已切换推理强度"); }
    return;
  }

  const nd = e.target.closest("[data-cs-note-done]");
  if (nd){
    if (await cosciPost(p, "note/status", {id: nd.dataset.csNoteDone, status: "addressed"})){ renderWorkbench(p); toast("已标为吸收"); }
    return;
  }

  const vbtn = e.target.closest("[data-cs-vote]");
  if (vbtn){
    if (await cosciPost(p, "vote", {id: vbtn.dataset.csVote, action: vbtn.dataset.vact})){ renderWorkbench(p); }
    return;
  }

  const prom = e.target.closest("[data-cs-promote]");
  if (prom){
    const r = await cosciPost(p, "promote", {id: prom.dataset.csPromote});
    if (r){ renderWorkbench(p); toast(`已采纳 ${prom.dataset.csPromote} 到 plan.yaml`); }
    return;
  }

  const sp = e.target.closest("[data-cs-spawn]");
  if (sp){
    const r = await cosciPost(p, "spawn", {id: sp.dataset.csSpawn});
    if (r){ renderSide(); renderWorkbench(current() || p); toast(`已派生小课题 ${r.topic_id || ""}`); }
    return;
  }

  const ev = e.target.closest("[data-cs-evolve]");
  if (ev){ CW.evolveFrom = ev.dataset.csEvolve; renderWorkbench(p); return; }

  const jg = e.target.closest("[data-cs-judge]");
  if (jg){ CW.debatePair = jg.dataset.csJudge.split(":"); renderWorkbench(p); return; }

  const br = e.target.closest("[data-cs-brief]");
  if (br){
    CW.briefRole = br.dataset.csBrief;
    const r = await fetch(`/api/cosci/brief?project=${encodeURIComponent(p.name)}&role=${encodeURIComponent(CW.briefRole)}`);
    if (r.ok){ CW.briefData = await r.json(); renderWorkbench(p); }
    return;
  }

  const act = e.target.closest("[data-cs-act]");
  if (!act) return;
  const a = act.dataset.csAct;
  if (a === "openadd"){ CW.addOpen = true; renderWorkbench(p); }
  else if (a === "closeadd"){ CW.addOpen = false; renderWorkbench(p); }
  else if (a === "closeevolve"){ CW.evolveFrom = null; renderWorkbench(p); }
  else if (a === "closedebate"){ CW.debatePair = null; renderWorkbench(p); }
  else if (a === "togglemeta"){ CW.editMeta = !CW.editMeta; renderWorkbench(p); }
  else if (a === "seed"){
    const r = await cosciPost(p, "seed", {n: 4});
    if (r){ renderWorkbench(p); toast(`已提炼 ${(r.seeded || []).length} 条数据驱动假设`); }
  } else if (a === "verify"){
    if (await cosciPost(p, "verify", {})){ renderWorkbench(p); toast("已完成数据实证核验"); }
  } else if (a === "proximity"){
    if (await cosciPost(p, "proximity", {})){ renderWorkbench(p); toast("已重算相似度聚类"); }
  } else if (a === "tournament"){
    const r = await cosciPost(p, "tournament", {});
    if (r){ renderWorkbench(p); toast(`完成 ${(r.matches || []).length} 场实证锦标赛`); }
  } else if (a === "draftmeta"){
    if (await cosciPost(p, "meta-review", {draft: true})){ CW.editMeta = false; renderWorkbench(p); toast("已起草元评审"); }
  }
});

document.addEventListener("change", async e => {
  const p = current();
  if (!p || !route().workbench) return;
  if (e.target.id === "csTier"){
    if (await cosciPost(p, "steer", {compute_tier: e.target.value})){ renderWorkbench(p); toast("已更新算力路由"); }
  }
});

document.addEventListener("submit", async e => {
  const p = current();
  if (!p || !route().workbench) return;
  if (e.target.id === "csGoalForm"){
    e.preventDefault();
    if (await cosciPost(p, "steer", {
      goal: $("#csGoalInput").value,
      focus_areas: $("#csFocusInput").value,
      constraints: $("#csConsInput").value,
      avoid: $("#csAvoidInput").value,
    })){ renderWorkbench(p); toast("引导配置已保存"); }
  } else if (e.target.id === "csNoteForm"){
    e.preventDefault();
    const txt = $("#csNoteText").value.trim();
    if (!txt) return;
    if (await cosciPost(p, "steer", {note: txt, role: $("#csNoteRole").value})){ renderWorkbench(p); toast("已注入团队引导"); }
  } else if (e.target.id === "csAddForm"){
    e.preventDefault();
    const preds = $("#csNewPred").value.split(";").map(x => x.trim()).filter(Boolean);
    const r = await cosciPost(p, "hypothesis", {
      title: $("#csNewTitle").value,
      statement: $("#csNewStmt").value,
      mechanism: $("#csNewMech").value,
      genes: $("#csNewGenes").value,
      pathways: $("#csNewPathways").value,
      cell_types: $("#csNewCells").value,
      predictions: preds,
    });
    if (r){ CW.addOpen = false; CW.sel = (r.hypothesis || {}).id || CW.sel; renderWorkbench(p); toast("已加入假设池"); }
  } else if (e.target.id === "csCmtForm"){
    e.preventDefault();
    const txt = $("#csCmtText").value.trim();
    if (!txt) return;
    if (await cosciPost(p, "comment", {id: e.target.dataset.hid, text: txt, role: $("#csCmtRole").value})){ renderWorkbench(p); toast("已发送讨论"); }
  } else if (e.target.id === "csRevForm"){
    e.preventDefault();
    const splitS = s => s.split(/[;；]/).map(x => x.trim()).filter(Boolean);
    if (await cosciPost(p, "review", {
      id: e.target.dataset.hid,
      novelty: $("#rvNov").value, plausibility: $("#rvPla").value,
      testability: $("#rvTes").value, grounding: $("#rvGrd").value,
      verdict: $("#rvVerd").value,
      strengths: splitS($("#rvStr").value),
      weaknesses: splitS($("#rvWeak").value),
      suggestions: splitS($("#rvSug").value),
    })){ renderWorkbench(p); toast("评审已记录"); }
  } else if (e.target.id === "csEvolveForm"){
    e.preventDefault();
    const parents = [e.target.dataset.parent];
    const ex = $("#csEvExtra").value.trim();
    if (ex) parents.push(ex);
    const r = await cosciPost(p, "evolve", {
      parents, mode: $("#csEvMode").value,
      title: $("#csEvTitle").value, statement: $("#csEvStmt").value,
    });
    if (r){ CW.evolveFrom = null; CW.sel = (r.hypothesis || {}).id || CW.sel; renderWorkbench(p); toast("已生成演化假设"); }
  } else if (e.target.id === "csDebateForm"){
    e.preventDefault();
    const diffs = $("#csDebDiff").value.split(/[;；]/).map(x => x.trim()).filter(Boolean);
    if (await cosciPost(p, "debate", {
      a: e.target.dataset.a, b: e.target.dataset.b,
      winner: $("#csDebWin").value, rationale: $("#csDebRat").value,
      key_differences: diffs,
    })){ CW.debatePair = null; renderWorkbench(p); toast("已记录辩论并更新 Elo"); }
  } else if (e.target.id === "csMetaForm"){
    e.preventDefault();
    if (await cosciPost(p, "meta-review", {text: $("#csMetaText").value})){ CW.editMeta = false; renderWorkbench(p); toast("元评审已保存"); }
  }
});
