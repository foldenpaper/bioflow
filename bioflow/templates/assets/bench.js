async function benchView(project,root){
  const data=await studioApi("/api/bench",project);
  const ctr=root.querySelector(".studio-controls"),panel=root.querySelector(".studio-results");
  ctr.innerHTML='<label>卡片状态 <select>'+studioOptions(["全部","verified","contract","draft"])+'</select></label>';
  function draw(){
    const status=ctr.querySelector("select").value;
    panel.innerHTML=data.cards.filter(c=>status==="全部"||c.status===status).map(c=>{
      const counts=["toy","trap","public"].map(t=>{const cases=c.cases.filter(x=>x.tier===t);
        return t+" "+cases.filter(x=>x.ok).length+"/"+cases.length;}).join(" · ");
      return `<details><summary>${esc(c.id)} · ${esc(c.status)} · ${esc(counts)}</summary>
        <p>${esc(c.history?.[0]?.date||"尚无记录")} ${esc(c.history?.[0]?.commit||"")}</p>
        ${c.cases.map(x=>`<div>${esc(x.case)} · ${esc(x.tier)}
        ${Object.entries(x.pass).map(([metric,rule])=>`<p><meter min="0" max="1" value="${x.metrics[metric]?.ok?1:0}"></meter>
          ${esc(metric)} ${esc(x.metrics[metric]?.value??"待测")} (${esc(rule)})</p>`).join("")}</div>`).join("")}</details>`;
    }).join("");
  }
  ctr.onchange=draw;draw();
}
load(); if (!STATIC){ setInterval(poll, 3000); loadColab(); setInterval(loadColab, 15000); }
