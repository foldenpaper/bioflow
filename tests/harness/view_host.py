"""本地模拟 Antigravity 宿主，用来在浏览器里测插件视图（ui/notebook.html）。

    python3 tests/view_host.py [端口]
    文件查看器：http://127.0.0.1:端口/?file=/绝对路径/Figure01.png（或 plan.yaml、decisions.yaml）

它启动插件的 MCP 服务（scripts/bioflow_mcp.py），按 MCP 协议取到视图 HTML，放进一个 iframe，
并像宿主一样回答视图的 ui/initialize、转发 tools/call；视图发出的 ui/message、ui/open-link
记在页面的 window.__sent 里并显示在页面底部。不是真的 Antigravity，只验证视图和服务能对上。
"""
import json
import os
import subprocess
import sys
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

HERE = os.path.dirname(os.path.abspath(__file__))
SERVER = os.path.join(HERE, "..", "..", "harness", "antigravity", "scripts", "bioflow_mcp.py")
proc = subprocess.Popen([sys.executable, SERVER], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
lock, ids = threading.Lock(), iter(range(1, 10**9))


def mcp(method, params=None):
    with lock:
        mid = next(ids)
        proc.stdin.write(json.dumps({"jsonrpc": "2.0", "id": mid, "method": method, "params": params or {}}) + "\n")
        proc.stdin.flush()
        return json.loads(proc.stdout.readline())


mcp("initialize", {"protocolVersion": "2025-06-18", "capabilities": {
    "extensions": {"io.modelcontextprotocol/ui": {"mimeTypes": ["text/html;profile=mcp-app"]}}}})

HOST = """<!DOCTYPE html><meta charset="utf-8"><title>模拟宿主</title>
<body style="margin:0;font:13px sans-serif">
<iframe id="v" sandbox="allow-scripts" style="width:100%;height:85vh;border:0"></iframe>
<div id="log" style="padding:6px 10px;background:#eee;height:15vh;overflow:auto;white-space:pre-wrap"></div>
<script>
window.__sent = [];
const v = document.getElementById("v"), log = t => document.getElementById("log").textContent += t + "\\n";
const FILE = new URLSearchParams(location.search).get("file");
fetch(FILE ? "/fileview" : "/view").then(r => r.text()).then(h => { v.srcdoc = h; });
const reply = (id, result, error) => v.contentWindow.postMessage(error ? {jsonrpc:"2.0", id, error} : {jsonrpc:"2.0", id, result}, "*");
window.addEventListener("message", async e => {
  const m = e.data; if (!m || m.jsonrpc !== "2.0" || !m.method) return;
  if (m.method === "ui/initialize"){
    reply(m.id, {protocolVersion:"2026-01-26", hostInfo:{name:"mock"}, hostCapabilities:{openLinks:{}, serverTools:{}}, hostContext:{theme:"light"}});
    if (FILE) setTimeout(() => v.contentWindow.postMessage({jsonrpc:"2.0", method:"ui/notifications/tool-input",
      params:{arguments:{file:{name: FILE.split("/").pop(), resourceUri:"antigravity-file://mock/" + encodeURIComponent(FILE)}}}}, "*"), 100);
    return;
  }
  if (m.method === "resources/read"){ const path = decodeURIComponent(m.params.uri.replace("antigravity-file://mock/", ""));
    const r = await fetch("/file?p=" + encodeURIComponent(path)); return reply(m.id, {contents:[{uri:m.params.uri, mimeType:"application/octet-stream", blob: await r.text()}]}); }
  if (m.method === "tools/call"){ const r = await fetch("/rpc", {method:"POST", body: JSON.stringify(m.params)}); const j = await r.json();
    return j.error ? reply(m.id, null, j.error) : reply(m.id, j.result); }
  if (m.method === "ui/message" || m.method === "ui/open-link" || m.method === "com.google.antigravity/toggle-aux-pane"){ window.__sent.push({method:m.method, params:m.params}); log(m.method + " " + JSON.stringify(m.params)); return reply(m.id, {}); }
  if (m.id != null) reply(m.id, null, {code:-32601, message:"mock: " + m.method});
});
</script>"""


class H(BaseHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def _send(self, body, ctype):
        b = body.encode("utf-8")
        self.send_response(200)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(b)))
        self.end_headers()
        self.wfile.write(b)

    def do_GET(self):
        if self.path == "/fileview":
            r = mcp("resources/read", {"uri": "ui://bioflow/fileview.html"})
            return self._send(r["result"]["contents"][0]["text"], "text/html; charset=utf-8")
        if self.path.startswith("/file?p="):
            import base64
            from urllib.parse import unquote
            with open(unquote(self.path[8:]), "rb") as f:
                return self._send(base64.b64encode(f.read()).decode(), "text/plain")
        if self.path == "/view":
            r = mcp("resources/read", {"uri": "ui://bioflow/notebook.html"})
            return self._send(r["result"]["contents"][0]["text"], "text/html; charset=utf-8")
        if self.path == "/" or self.path.startswith("/?"):
            return self._send(HOST, "text/html; charset=utf-8")
        self.send_response(404)
        self.end_headers()

    def do_POST(self):
        params = json.loads(self.rfile.read(int(self.headers["Content-Length"])))
        return self._send(json.dumps(mcp("tools/call", params), ensure_ascii=False), "application/json")


if __name__ == "__main__":
    port = int(sys.argv[1]) if len(sys.argv) > 1 else 8799
    print(f"模拟宿主: http://127.0.0.1:{port}/")
    ThreadingHTTPServer(("127.0.0.1", port), H).serve_forever()
