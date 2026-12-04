"""Local and Tailscale web view of the project notebook: python -m bioflow notebook [--port 8765].

Standard library only. Reads <base>/<project>/{datasets.yaml,progress.md,todo.md} on every
request, so edits by any agent, by hand, or by results synced back from Colab appear in the
open page within a few seconds (it polls /api/version). Defaults to 127.0.0.1; pass
--tailscale (or --host 0.0.0.0) with optional --token / --readonly for mobile access.
"""
from __future__ import annotations

import errno
import hmac
import ipaddress
import json
import math
import mimetypes
import re
import secrets
import shutil
import socket
import subprocess
import sys
import tempfile
import threading
import webbrowser
import xml.etree.ElementTree as ET
import zipfile
from http.cookies import SimpleCookie
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, quote, unquote, urlencode, urlparse

import yaml

from . import edits, notebook as nb
from .project import ROOT, default_base

PAGE = Path(__file__).resolve().parent / "templates" / "notebook.html"


def _style() -> dict:
    s = json.loads((ROOT / "style.json").read_text(encoding="utf-8"))
    return {"palettes": s.get("palettes", {})}


def _display_base(base: Path) -> str:
    shown = str(base.resolve())
    if "/CloudStorage/GoogleDrive-" in shown and "/" in shown.split("/CloudStorage/GoogleDrive-", 1)[1]:
        shown = "MyDrive/" + shown.split("/CloudStorage/GoogleDrive-", 1)[1].split("/", 2)[2]
    return shown.replace(str(Path.home()), "~")


def _state(base: Path, readonly: bool = False) -> dict:
    from . import library
    snap = nb.snapshot(base)
    snap["version"] = max(snap["version"], library.library_mtime(base))
    snap["base"] = _display_base(base)
    snap["style"] = _style()
    snap["steps"] = nb.STEPS
    snap["step_status"] = nb.STEP_STATUS
    snap["dataset_status"] = nb.DATASET_STATUS
    snap["readonly"] = bool(readonly)
    return snap


def tailscale_ip() -> str | None:
    """Return this machine's Tailscale IPv4 address (100.64.0.0/10) only when Tailscale is active."""
    candidates = [
        shutil.which("tailscale"),
        r"C:\Program Files\Tailscale\tailscale.exe",
        "/Applications/Tailscale.app/Contents/MacOS/Tailscale",
    ]
    for exe in candidates:
        if not exe or not Path(exe).exists():
            continue
        try:
            st_out = subprocess.check_output(
                [exe, "status", "--json"], text=True, encoding="utf-8", errors="replace",
                timeout=3, stderr=subprocess.DEVNULL,
            )
            data = json.loads(st_out)
            if isinstance(data, dict) and "BackendState" in data:
                if data.get("BackendState") != "Running":
                    return None
                for raw in (data.get("Self") or {}).get("TailscaleIPs") or []:
                    try:
                        ip = ipaddress.IPv4Address(str(raw).strip())
                        return str(ip)
                    except ValueError:
                        continue
                return None
        except Exception:  # noqa: BLE001
            pass
        try:
            out = subprocess.check_output(
                [exe, "ip", "-4"], text=True, encoding="utf-8", errors="replace",
                timeout=3, stderr=subprocess.DEVNULL,
            )
            for line in out.splitlines():
                line = line.strip()
                if line:
                    ip = ipaddress.IPv4Address(line)
                    return str(ip)
        except Exception:  # noqa: BLE001
            continue
    return None


def lan_ip() -> str | None:
    """Best-effort LAN IPv4 address (excluding loopback and common proxy TUN ranges)."""
    s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
    try:
        s.connect(("8.8.8.8", 80))
        ip = s.getsockname()[0]
        if ip.startswith(("127.", "198.18.", "198.19.")):
            return None
        return ip
    except OSError:
        return None
    finally:
        s.close()


def _stale() -> str:
    """The code on disk is newer than the running server (e.g. after `git pull`): the page is
    re-read from disk on every request but the Python modules are not, so new pages break."""
    from . import __version__
    import re
    m = re.search(r'__version__\s*=\s*"([^"]+)"', (ROOT / "bioflow" / "__init__.py").read_text(encoding="utf-8"))
    return m.group(1) if m and m.group(1) != __version__ else ""


ASSETS = PAGE.parent / "assets"
ASSET_ORDER = (
    "app.css",
    "core.js",
    "project.js",
    "paper.js",
    "workbench.js",
    "library.js",
    "studio.js",
    "tables.js",
)
ASSET_NAMES = set(ASSET_ORDER)


def _clean_json(obj):
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, dict):
        return {k: _clean_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_clean_json(v) for v in obj]
    return obj


def render_html(inline: bool = True) -> str:
    html = PAGE.read_text(encoding="utf-8")
    if inline:
        for name in ASSET_ORDER:
            content = (ASSETS / name).read_text(encoding="utf-8")
            if name.endswith(".css"):
                html = html.replace(f'<link rel="stylesheet" href="/assets/{name}">', f"<style>{content}</style>")
            else:
                html = html.replace(f'<script src="/assets/{name}"></script>', f"<script>{content}</script>")
    return html


def export_html(base, out) -> Path:
    """A single self-contained, read-only HTML snapshot (open it anywhere, e.g. on a phone)."""
    data = json.dumps(_clean_json(_state(Path(base))), ensure_ascii=False, allow_nan=False).replace("</", "<\\/")
    html = render_html(True).replace(
        "<!--STATIC-->", f"<script>window.__STATIC__ = {data};</script>")
    out = Path(out)
    out.write_text(html, encoding="utf-8")
    return out


def _todo_text(proj, line: int) -> str:
    f = Path(proj) / "todo.md"
    lines = f.read_text(encoding="utf-8").splitlines() if f.exists() else []
    return lines[line].strip() if 0 <= line < len(lines) else ""


def _step_status(proj, dataset: str, step: str) -> str:
    rows = nb.read_progress(proj)["datasets"].get(dataset, [])
    return next((r["status"] for r in rows if r["step"][:2] == str(step)[:2]), "")


_TOKEN_RE = re.compile(r"^[A-Za-z0-9._~-]{4,128}$")
_MAX_UPLOAD_BYTES = 512 * 1024 * 1024
_INLINE_LIB_EXTS = {".pdf", ".png", ".jpg", ".jpeg"}
_REPORT_MIME = {
    "md": "text/markdown; charset=utf-8",
    "docx": "application/vnd.openxmlformats-officedocument.wordprocessingml.document",
    "pdf": "application/pdf",
    "html": "text/html; charset=utf-8",
}


def _validate_token(token: str) -> str:
    if not isinstance(token, str) or not _TOKEN_RE.fullmatch(token):
        raise ValueError("invalid token: use 4-128 URL-safe characters [A-Za-z0-9._~-]")
    return token


def _sanitize_error(err: Exception | str, base: Path | None = None, proj: Path | None = None) -> str:
    """Strip host filesystem paths from error messages before returning them over HTTP."""
    if isinstance(err, subprocess.CalledProcessError):
        detail = err.stderr or err.stdout or ""
        if isinstance(detail, bytes):
            detail = detail.decode("utf-8", errors="replace")
        detail = detail.strip()
        cmd_str = " ".join(map(str, err.cmd)) if isinstance(err.cmd, (list, tuple)) else str(err.cmd or "")
        prefix = "pandoc export failed" if "pandoc" in cmd_str else "command failed"
        msg = f"{prefix} ({err.returncode})" + (f": {detail}" if detail else "")
    elif isinstance(err, FileNotFoundError) and getattr(err, "filename", None):
        msg = f"missing file: {Path(str(err.filename)).name}"
    else:
        msg = str(err)
    for root in (proj, base):
        if root is None:
            continue
        label = "<project>" if root is proj else "<base>"
        for cand in (str(root), str(root.resolve())):
            if cand:
                msg = msg.replace(cand, label)
    msg = re.sub(r"[A-Za-z]:[\\/][^\s'\",;)\]]+", "<path>", msg)
    msg = re.sub(r"/(?:Users|home|tmp|var|private|Volumes|mnt|root|opt|srv|etc)/[^\s'\",;)\]]+", "<path>", msg)
    return msg[-300:] if len(msg) > 300 else msg


def make_handler(base: Path, *, token: str | None = None, readonly: bool = False):
    if token is not None:
        token = _validate_token(token)

    class H(BaseHTTPRequestHandler):
        def log_message(self, *a):  # quiet
            pass

        def _check_auth(self) -> tuple[bool, str | None]:
            if not token:
                return True, None
            parsed = urlparse(self.path)
            q_tok = (parse_qs(parsed.query).get("token") or [None])[0]
            if q_tok and hmac.compare_digest(q_tok, token):
                return True, "set_cookie"
            raw_cookie = self.headers.get("Cookie", "")
            if raw_cookie:
                c = SimpleCookie()
                try:
                    c.load(raw_cookie)
                except Exception:  # noqa: BLE001
                    c = None
                if c and "bioflow_token" in c and hmac.compare_digest(c["bioflow_token"].value, token):
                    return True, None
            hdr = self.headers.get("X-BioFlow-Token") or ""
            if not hdr:
                auth = self.headers.get("Authorization") or ""
                if auth.lower().startswith("bearer "):
                    hdr = auth[7:].strip()
            if hdr and hmac.compare_digest(hdr, token):
                return True, None
            return False, None

        def _reject_unauth(self, path: str) -> None:
            if path.startswith("/api/"):
                return self._send(401, {"error": "unauthorized"})
            html = ("<!DOCTYPE html><meta charset='utf-8'><meta name='viewport' content='width=device-width,initial-scale=1'>"
                    "<body style='font-family:sans-serif;padding:28px;background:#F4F1EC;color:#24364F'>"
                    "<h3>需要访问口令</h3><p>请使用终端打印的带 <code>?token=...</code> 的完整链接打开项目笔记本。</p></body>")
            return self._send(401, html, "text/html; charset=utf-8")

        def _send(self, code, body, ctype="application/json; charset=utf-8",
                  headers: dict[str, str] | None = None):
            if isinstance(body, (dict, list)):
                body = json.dumps(_clean_json(body), ensure_ascii=False, allow_nan=False).encode("utf-8")
            elif isinstance(body, str):
                body = body.encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", ctype)
            self.send_header("Cache-Control", "no-store")
            for k, v in (headers or {}).items():
                self.send_header(k, v)
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def _project(self, name) -> Path:
            """A topic by id: '<program>' (main topic) or '<program>/<slug>' (sub-topic)."""
            from .project import resolve_topic
            p = resolve_topic(base, name)
            if p.parent.name == "topics":
                if p in nb.program_topics(p.parent.parent):
                    return p
            elif p in nb.list_projects(base):
                return p
            raise KeyError(name)

        def do_GET(self):
            parsed = urlparse(self.path)
            path = unquote(parsed.path)
            ok, act = self._check_auth()
            if not ok:
                return self._reject_unauth(path)
            if act == "set_cookie":
                q = parse_qs(parsed.query, keep_blank_values=True)
                q.pop("token", None)
                clean_q = urlencode(q, doseq=True)
                clean_path = "/" + parsed.path.lstrip("/")
                loc = clean_path + (f"?{clean_q}" if clean_q else "")
                sc = SimpleCookie()
                sc["bioflow_token"] = token
                sc["bioflow_token"]["path"] = "/"
                sc["bioflow_token"]["httponly"] = True
                sc["bioflow_token"]["samesite"] = "Lax"
                self.send_response(302)
                self.send_header("Location", loc or "/")
                self.send_header("Set-Cookie", sc["bioflow_token"].OutputString())
                self.send_header("Cache-Control", "no-store")
                self.send_header("Content-Length", "0")
                self.end_headers()
                return
            proj: Path | None = None
            try:
                if path in ("/", "/index.html"):
                    return self._send(200, render_html(False), "text/html; charset=utf-8")
                if path.startswith("/assets/"):
                    name = path.removeprefix("/assets/")
                    if name not in ASSET_NAMES:
                        raise ValueError("unknown asset")
                    kind = "text/css" if name.endswith(".css") else "text/javascript"
                    return self._send(200, (ASSETS / name).read_bytes(), kind + "; charset=utf-8")
                if path in ("/api/bench", "/api/tables", "/api/table", "/api/gene", "/api/palette", "/api/plan/check"):
                    from . import notebook_studio as studio
                    if path == "/api/bench":
                        return self._send(200, studio.benchmarks())
                    q = {k: v[0] for k, v in parse_qs(parsed.query).items()}
                    proj = self._project(q["project"])
                    if path == "/api/table" and q.get("download") == "1":
                        f = studio.table_path(proj, q["path"])
                        safe_name = re.sub(r"[^A-Za-z0-9._-]+", "_", f.name).strip("._") or "table.csv"
                        mime = "text/tab-separated-values" if f.suffix.lower() == ".tsv" else "text/csv"
                        return self._send(
                            200,
                            f.read_bytes(),
                            f"{mime}; charset=utf-8",
                            {
                                "Content-Disposition": f'attachment; filename="{safe_name}"',
                                "X-Content-Type-Options": "nosniff",
                            },
                        )
                    actions = {
                        "/api/tables": lambda: studio.tables(proj),
                        "/api/table": lambda: studio.table(proj, q),
                        "/api/gene": lambda: studio.gene(proj, q["symbol"]),
                        "/api/palette": lambda: studio.palette(proj),
                        "/api/plan/check": lambda: studio.check_plan(proj),
                    }
                    return self._send(200, actions[path]())
                if path == "/api/state":
                    return self._send(200, _state(base, readonly=readonly))
                if path == "/api/colab":
                    from . import colab_monitor
                    return self._send(200, colab_monitor.status(base))
                if path == "/api/kb":
                    from . import knowledge
                    return self._send(200, knowledge.index(base))
                if path == "/api/learn":
                    from . import learn
                    return self._send(200, learn.inbox())
                if path == "/api/method":
                    from . import knowledge
                    q = {k: v[0] for k, v in parse_qs(urlparse(self.path).query).items()}
                    return self._send(200, knowledge.method(base, q["id"]))
                if path == "/api/memory/search":
                    from . import memory
                    q = {k: v[0] for k, v in parse_qs(urlparse(self.path).query).items()}
                    try:
                        limit = max(1, min(100, int(q.get("limit") or 12)))
                    except (TypeError, ValueError):
                        return self._send(400, {"error": "limit must be an integer"})
                    hits = memory.search(
                        q.get("q", ""),
                        kind=q.get("kind") or None,
                        project=q.get("project") or None,
                        limit=limit,
                        base=base,
                        log_lesson_hits=False,
                    )
                    return self._send(200, {"hits": hits, "status": memory.status()})
                if path == "/api/memory/card":
                    from . import memory
                    q = {k: v[0] for k, v in parse_qs(urlparse(self.path).query).items()}
                    cid = (q.get("id") or "").strip()
                    if not cid:
                        return self._send(400, {"error": "id is required"})
                    return self._send(200, memory.card_profile(cid, base=base))
                if path == "/api/memory/lessons":
                    from . import memory
                    q = {k: v[0] for k, v in parse_qs(urlparse(self.path).query).items()}
                    try:
                        days = int(q.get("days") or 90)
                    except (TypeError, ValueError):
                        return self._send(400, {"error": "days must be a positive integer"})
                    if days < 1:
                        return self._send(400, {"error": "days must be >= 1"})
                    days = min(3650, days)
                    return self._send(200, {"lessons": memory.lesson_usage(base=base, stale_days=days),
                                            "stale_days": days})
                if path == "/api/step":
                    q = {k: v[0] for k, v in parse_qs(urlparse(self.path).query).items()}
                    return self._send(200, nb.step_detail(self._project(q["project"]), q["dataset"], q["step"]))
                if path in ("/api/run", "/api/trace"):
                    from . import provenance as pv
                    q = {k: v[0] for k, v in parse_qs(urlparse(self.path).query).items()}
                    proj = self._project(q["project"])
                    if path == "/api/trace":
                        return self._send(200, pv.trace(proj, q["file"]))
                    return self._send(200, pv.run_page(proj, q["id"]))
                if path == "/api/paper":
                    from . import paper
                    q = {k: v[0] for k, v in parse_qs(urlparse(self.path).query).items()}
                    proj = self._project(q["project"])
                    if not paper.exists(proj):
                        return self._send(200, {"exists": False, "has_report": (proj / "report" / "report.md").exists()})
                    return self._send(200, dict(paper.state(proj, q.get("v") or None, q.get("compare") or None),
                                                exists=True))
                if path == "/api/cosci":
                    from . import co_scientist as cs
                    q = {k: v[0] for k, v in parse_qs(parsed.query).items()}
                    proj = self._project(q["project"])
                    return self._send(200, cs.state(proj))
                if path == "/api/cosci/brief":
                    from . import co_scientist as cs
                    q = {k: v[0] for k, v in parse_qs(parsed.query).items()}
                    proj = self._project(q["project"])
                    return self._send(200, cs.agent_brief(proj, q.get("role") or "generate"))
                if path == "/api/report":
                    q = {k: v[0] for k, v in parse_qs(parsed.query).items()}
                    proj = self._project(q["project"])
                    return self._send(200, nb.report_detail(proj))
                if path == "/api/report/check":
                    from . import report as rp
                    q = {k: v[0] for k, v in parse_qs(parsed.query).items()}
                    proj = self._project(q["project"])
                    if nb._safe_report_file(proj, "report.md") is None:
                        return self._send(404, {"error": "report/report.md not found"})
                    res = rp.check_all(proj)
                    n_issues = sum(len(v) for k, v in res.items() if k != "warnings")
                    return self._send(200, {"ok": n_issues == 0, "n_issues": n_issues, "checks": res})
                if path == "/api/report/download":
                    from .project import topic_id
                    q = {k: v[0] for k, v in parse_qs(parsed.query).items()}
                    fmt = (q.get("fmt") or "md").strip().lower()
                    if fmt not in nb.REPORT_DOWNLOAD_FORMATS:
                        return self._send(400, {"error": "unsupported format"})
                    proj = self._project(q["project"])
                    fp = nb._safe_report_file(proj, f"report.{fmt}")
                    if fp is None:
                        return self._send(404, {"error": "not found"})
                    safe = re.sub(r"[^A-Za-z0-9._-]+", "_", topic_id(proj)).strip("._") or "bioflow"
                    return self._send(
                        200,
                        fp.read_bytes(),
                        _REPORT_MIME[fmt],
                        headers={
                            "Content-Disposition": f'attachment; filename="{safe}_report.{fmt}"',
                            "X-Content-Type-Options": "nosniff",
                        },
                    )
                if path == "/api/library":
                    from . import library
                    return self._send(200, {
                        "resources": library.list_resources(base=base),
                        "kinds": list(library.KINDS),
                        "base": _display_base(base),
                    })
                if path == "/api/library/item":
                    from . import library
                    q = {k: v[0] for k, v in parse_qs(parsed.query).items()}
                    return self._send(200, library.get_resource(q["id"], base=base))
                if path == "/api/library/geneset":
                    from . import library
                    q = {k: v[0] for k, v in parse_qs(parsed.query).items()}
                    genes = library.get_geneset(q["id"], q["set"], base=base)
                    return self._send(200, {"id": q["id"], "set": q["set"], "genes": genes, "n_genes": len(genes)})
                if path == "/api/library/search":
                    from . import library
                    q = {k: v[0] for k, v in parse_qs(parsed.query).items()}
                    return self._send(200, {
                        "query": q.get("q", ""),
                        "hits": library.search_genes(q.get("q", ""), base=base, rid=q.get("id") or None),
                    })
                if path == "/api/library/gmt":
                    from . import library
                    q = {k: v[0] for k, v in parse_qs(parsed.query).items()}
                    fp = library.safe_gmt_file(q["id"], base=base)
                    if fp is None:
                        return self._send(404, {"error": "not found"})
                    rid_safe = library.validate_id(q["id"])
                    return self._send(
                        200,
                        fp.read_bytes(),
                        "text/plain; charset=utf-8",
                        headers={
                            "Content-Disposition": f'attachment; filename="{rid_safe}.gmt"',
                            "X-Content-Type-Options": "nosniff",
                        },
                    )
                if path == "/api/library/file":
                    from . import library
                    q = {k: v[0] for k, v in parse_qs(parsed.query).items()}
                    fp = library.safe_resource_file(q["id"], q["path"], base=base)
                    if fp is None:
                        return self._send(404, {"error": "not found"})
                    mime = mimetypes.guess_type(fp.name)[0] or "application/octet-stream"
                    disp = "inline" if q.get("inline") == "1" and fp.suffix.lower() in _INLINE_LIB_EXTS else "attachment"
                    ascii_name = re.sub(r"[^A-Za-z0-9._-]+", "_", fp.name).strip("._") or ("file" + fp.suffix)
                    cd = f'{disp}; filename="{ascii_name}"; filename*=UTF-8\'\'{quote(fp.name)}'
                    self.send_response(200)
                    self.send_header("Content-Type", mime)
                    self.send_header("Content-Disposition", cd)
                    self.send_header("X-Content-Type-Options", "nosniff")
                    self.send_header("Cache-Control", "no-store")
                    self.send_header("Content-Length", str(fp.stat().st_size))
                    self.end_headers()
                    with fp.open("rb") as fh:
                        shutil.copyfileobj(fh, self.wfile, length=64 * 1024)
                    return
                if path == "/api/figure":
                    from . import figure_review
                    q = {k: v[0] for k, v in parse_qs(parsed.query).items()}
                    proj = self._project(q["project"])
                    v_arg = None
                    if q.get("v") not in (None, ""):
                        try:
                            v_arg = int(q["v"])
                        except ValueError:
                            return self._send(400, {"error": "v must be an integer"})
                        if v_arg < 1:
                            return self._send(400, {"error": "v must be >= 1"})
                    cmp_arg = None
                    if q.get("compare") not in (None, ""):
                        try:
                            cmp_arg = int(q["compare"])
                        except ValueError:
                            return self._send(400, {"error": "compare must be an integer"})
                        if cmp_arg < 1:
                            return self._send(400, {"error": "compare must be >= 1"})
                    return self._send(200, figure_review.state(proj, q["figure"], v=v_arg, compare=cmp_arg))
                if path == "/api/figure/file":
                    from . import figure_review
                    q = {k: v[0] for k, v in parse_qs(parsed.query).items()}
                    proj = self._project(q["project"])
                    stem = figure_review.validate_figure(q["figure"])
                    v_raw = q.get("v")
                    vn = None
                    if v_raw not in (None, ""):
                        try:
                            vn = int(v_raw)
                        except ValueError:
                            return self._send(400, {"error": "v must be a positive integer"})
                        if vn < 1:
                            return self._send(400, {"error": "v must be a positive integer"})
                        fp = figure_review.safe_version_png(proj, stem, vn)
                        ext = "png"
                    else:
                        ext = (q.get("fmt") or "png").strip().lower()
                        if ext not in figure_review.DOWNLOAD_FORMATS:
                            return self._send(400, {"error": "unsupported format"})
                        fp = figure_review.safe_figure_file(proj, f"{stem}.{ext}")
                    if fp is None:
                        return self._send(404, {"error": "not found"})
                    ctype = {
                        "png": "image/png",
                        "pdf": "application/pdf",
                        "svg": "image/svg+xml; charset=utf-8",
                    }[ext]
                    hdrs = {"X-Content-Type-Options": "nosniff"}
                    if q.get("download") == "1":
                        safe = re.sub(r"[^A-Za-z0-9._-]+", "_", stem).strip("._") or "figure"
                        ver_tag = f"_v{vn:03d}" if vn is not None else ""
                        hdrs["Content-Disposition"] = f'attachment; filename="{safe}{ver_tag}.{ext}"'
                    return self._send(200, fp.read_bytes(), ctype, headers=hdrs)
                if path == "/api/figure/plotdata":
                    from . import figure_review
                    q = {k: v[0] for k, v in parse_qs(parsed.query).items()}
                    proj = self._project(q["project"])
                    fp = figure_review.safe_plot_data_file(proj, q["path"])
                    if fp is None:
                        return self._send(404, {"error": "not found"})
                    hdrs = {"X-Content-Type-Options": "nosniff"}
                    if q.get("download") == "1":
                        safe = re.sub(r"[^A-Za-z0-9._-]+", "_", fp.name).strip("._") or "plot_data.csv"
                        hdrs["Content-Disposition"] = f'attachment; filename="{safe}"'
                    return self._send(200, fp.read_bytes(), "text/csv; charset=utf-8", headers=hdrs)
                if path == "/api/version":
                    from . import library
                    ver = max(nb.version_mtime(base), library.library_mtime(base))
                    return self._send(200, {"version": ver, "stale": _stale()})
                if path.startswith("/fig/"):
                    from . import figure_review
                    name, fname = path[len("/fig/"):].rsplit("/", 1)  # topic ids may hold a '/'
                    if Path(fname).suffix.lower() != ".png":
                        return self._send(404, {"error": "not found"})
                    p = figure_review.safe_figure_file(self._project(name), fname)
                    if p is None:
                        return self._send(404, {"error": "not found"})
                    return self._send(200, p.read_bytes(), "image/png", headers={"X-Content-Type-Options": "nosniff"})
                return self._send(404, {"error": "not found"})
            except (KeyError, ValueError, FileNotFoundError):
                return self._send(404, {"error": "not found"})
            except Exception as e:  # noqa: BLE001
                return self._send(500, {"error": _sanitize_error(e, base, proj)})

        def _paper(self, proj, path, req) -> dict:
            from . import paper
            act = path[len("/api/paper/"):]
            if act == "draft":
                paper.draft(proj, title=req.get("title") or None)
                edits.record(proj, "论文", "", "v001 由报告起草", "起草", "paper/versions/v001.md", by="user")
            elif act == "comment":
                c = paper.add_comment(proj, int(req["para"]), str(req["text"]), str(req.get("quote", "")))
                edits.record(proj, "论文批注", "", (f"“{c['quote']}” → " if c["quote"] else "") + c["text"], "新增",
                             f"paper v{c['v']:03d} 第 {c['para'] + 1} 段 · {c['id']}")
            elif act == "comment/status":
                before = next(c for c in paper.comments(proj) if c["id"] == req["id"])
                c = paper.set_comment(proj, str(req["id"]), status=req.get("status"), text_=req.get("text"))
                edits.record(proj, "论文批注", f"{before['status']} · {before['text']}", f"{c['status']} · {c['text']}",
                             where=f"paper/comments.json {c['id']}")
            elif act == "request":
                r = paper.request_revision(proj)
                edits.record(proj, "论文", "", f"请 AI 按 {len(r['comments'])} 条批注修改", "请求修改",
                             f"paper v{paper.meta(proj)['current']:03d}")
            elif act == "para":
                i = int(req["para"])
                v = paper.edit_paragraph(proj, i, str(req["expect"]), str(req["text"]))
                edits.record(proj, "论文正文", str(req["expect"]), str(req["text"]),
                             where=f"paper v{v['v'] - 1:03d} → v{v['v']:03d} 第 {i + 1} 段")
            elif act == "cite":
                i = int(req["para"])
                ids = [x for x in re.split(r"[\s,;]+", str(req.get("ids", ""))) if x]
                v = paper.cite(proj, i, ids, str(req.get("after", "")), by="user", expect=str(req["expect"]))
                edits.record(proj, "论文引用", "", v["note"], "插入引用",
                             f"paper v{v['v'] - 1:03d} → v{v['v']:03d} 第 {i + 1} 段")
            elif act == "verify":
                from . import refs
                keys = refs.order(paper.text(proj))
                refs.verify(proj, keys, only_unchecked=True)
            else:
                raise KeyError(act)
            return dict(paper.state(proj), exists=True, ok=True)

        def _figure(self, proj, path, req) -> dict:
            from . import figure_review
            act = path[len("/api/figure/"):]
            stem = figure_review.validate_figure(str(req["figure"]))
            if act == "comment":
                c = figure_review.add_comment(
                    proj, stem, str(req["text"]), req.get("box"), label=str(req.get("label", "")),
                )
                reg = figure_review.box_region_label(c.get("box"), zh=True)
                msg = f"[{reg}] " + (f"{c['label']}：" if c.get("label") else "") + c["text"]
                edits.record(proj, "图表批注", "", msg, "新增", f"{stem} v{c['v']:03d} · {c['id']}")
            elif act == "comment/status":
                cid = str(req["id"])
                before = next((c for c in figure_review.comments(proj, stem) if c["id"] == cid), None)
                if before is None:
                    raise KeyError(cid)
                c = figure_review.set_comment(
                    proj, stem, cid, status=req.get("status"), text_=req.get("text"), label=req.get("label"),
                )
                edits.record(
                    proj, "图表批注", f"{before['status']} · {before['text']}",
                    f"{c['status']} · {c['text']}",
                    where=f"results/figures/review/{stem}/comments.json {c['id']}",
                )
            elif act == "comment/delete":
                removed = figure_review.delete_comment(proj, stem, str(req["id"]))
                edits.record(
                    proj, "图表批注", f"{removed['status']} · {removed['text']}", "",
                    "删除", f"results/figures/review/{stem}/comments.json {removed['id']}",
                )
            elif act == "request":
                r = figure_review.request_revision(proj, stem, note=str(req.get("note", "")))
                cur_v = figure_review.meta(proj, stem).get("current", 1)
                edits.record(
                    proj, "图表", "", f"请 AI 按 {len(r['comments'])} 条批注改图",
                    "请求改图", f"{stem} v{cur_v:03d}", note=r.get("note", ""),
                )
            elif act == "snapshot":
                ver = figure_review.snapshot(
                    proj, stem, by="user", note=str(req.get("note", "")),
                    force=bool(req.get("force", False)),
                )
                edits.record(
                    proj, "图表", "", f"v{ver['v']:03d}" + (f" · {ver['note']}" if ver.get("note") else ""),
                    "保存版本", f"{stem} v{ver['v']:03d}",
                )
            else:
                raise KeyError(act)
            return dict(figure_review.state(proj, stem), ok=True, state=_state(base, readonly=readonly))

        def _cosci(self, proj, path, req) -> dict:
            from . import co_scientist as cs
            from .project import topic_id
            act = path[len("/api/cosci/"):]
            extra: dict = {}
            if act == "init":
                wb = cs.init_workbench(
                    proj, str(req.get("goal") or ""),
                    effort=str(req.get("effort") or "standard"),
                    compute_tier=str(req.get("compute_tier") or "auto"),
                    constraints=req.get("constraints"),
                    focus_areas=req.get("focus_areas"),
                    avoid=req.get("avoid"),
                )
                edits.record(proj, "Co-Scientist 工作台", "", wb["goal"], "初始化", "co_scientist/workbench.yaml")
            elif act == "steer":
                before = cs.load_workbench(proj)
                wb = cs.update_steering(
                    proj,
                    goal=req.get("goal"),
                    effort=req.get("effort"),
                    compute_tier=req.get("compute_tier"),
                    constraints=req.get("constraints"),
                    focus_areas=req.get("focus_areas"),
                    avoid=req.get("avoid"),
                )
                note = None
                if str(req.get("note") or "").strip():
                    note = cs.add_steering_note(
                        proj, str(req["note"]),
                        by=str(req.get("by") or "user"),
                        role=str(req.get("role") or "wet_lab"),
                    )
                    extra["note"] = note
                    edits.record(proj, "工作台引导", "", f"[{note['role']}] {note['text']}", "新增引导",
                                 f"co_scientist/workbench.yaml {note['id']}")
                else:
                    edits.record(
                        proj, "工作台引导",
                        f"effort={before['effort']} tier={before['compute_tier']}",
                        f"effort={wb['effort']} tier={wb['compute_tier']} goal={wb['goal'][:60]}",
                        where="co_scientist/workbench.yaml",
                    )
            elif act == "note/status":
                note = cs.set_steering_note_status(proj, str(req["id"]), str(req["status"]))
                edits.record(proj, "工作台引导", "", f"{note['id']} -> {note['status']}", "更新状态",
                             f"co_scientist/workbench.yaml {note['id']}")
            elif act == "hypothesis":
                h = cs.add_hypothesis(
                    proj, str(req["title"]), str(req["statement"]),
                    mechanism=str(req.get("mechanism") or ""),
                    genes=req.get("genes"),
                    pathways=req.get("pathways"),
                    cell_types=req.get("cell_types"),
                    predictions=req.get("predictions"),
                    evidence=req.get("evidence"),
                    citations=req.get("citations"),
                    evolution_mode=str(req.get("evolution_mode") or "human"),
                    by=str(req.get("by") or "user"),
                )
                cs.compute_proximity(proj)
                extra["hypothesis"] = h
                edits.record(proj, "科学假设", "", f"{h['id']}: {h['title']}", "新增", "co_scientist/hypotheses.json")
            elif act == "vote":
                h = cs.vote_hypothesis(proj, str(req["id"]), str(req["action"]))
                extra["hypothesis"] = h
                edits.record(proj, "科学假设", "", f"{h['id']} {req['action']}", "评价",
                             f"co_scientist/hypotheses.json {h['id']}")
            elif act == "comment":
                c = cs.comment_hypothesis(
                    proj, str(req["id"]), str(req["text"]),
                    by=str(req.get("by") or "user"),
                    role=str(req.get("role") or "wet_lab"),
                )
                extra["comment"] = c
                edits.record(proj, "假设协作讨论", "", f"{req['id']} [{c['role']}]: {c['text']}", "新增",
                             f"co_scientist/hypotheses.json {req['id']}")
            elif act == "review":
                r = cs.add_review(
                    proj, str(req["id"]),
                    novelty=float(req["novelty"]),
                    plausibility=float(req["plausibility"]),
                    testability=float(req["testability"]),
                    grounding=float(req["grounding"]),
                    verdict=str(req.get("verdict") or "revise"),
                    strengths=req.get("strengths"),
                    weaknesses=req.get("weaknesses"),
                    flaws=req.get("flaws"),
                    suggestions=req.get("suggestions"),
                    evidence=req.get("evidence"),
                    reviewer=str(req.get("reviewer") or "user"),
                )
                extra["review"] = r
                edits.record(proj, "假设评审", "", f"{r['hypothesis_id']} {r['scores']['overall']}/5 ({r['verdict']})",
                             "评审", f"co_scientist/reviews.jsonl {r['id']}")
            elif act == "debate":
                d = cs.record_debate(
                    proj, str(req["a"]), str(req["b"]), str(req["winner"]), str(req["rationale"]),
                    key_differences=req.get("key_differences"),
                    decisive_evidence=req.get("decisive_evidence"),
                    judge=str(req.get("judge") or "user"),
                )
                extra["debate"] = d
                edits.record(proj, "假设锦标赛", "", f"{d['a']} vs {d['b']} -> {d['winner']}", "辩论裁决",
                             f"co_scientist/debates.jsonl {d['id']}")
            elif act == "evolve":
                parents = req.get("parents") or ([req["parent"]] if req.get("parent") else [])
                h = cs.evolve_hypothesis(
                    proj, [str(x) for x in parents], str(req["title"]), str(req["statement"]),
                    mode=str(req.get("mode") or "refine"),
                    mechanism=str(req.get("mechanism") or ""),
                    genes=req.get("genes"),
                    pathways=req.get("pathways"),
                    cell_types=req.get("cell_types"),
                    predictions=req.get("predictions"),
                    evidence=req.get("evidence"),
                    citations=req.get("citations"),
                    by=str(req.get("by") or "user"),
                )
                cs.compute_proximity(proj)
                extra["hypothesis"] = h
                edits.record(proj, "假设演化", ",".join(h["parents"]), f"{h['id']}: {h['title']}", h["evolution_mode"],
                             "co_scientist/hypotheses.json")
            elif act == "proximity":
                extra["proximity"] = cs.compute_proximity(proj, threshold=float(req.get("threshold") or 0.28))
            elif act == "verify":
                cs.verify_empirical(proj, hid=req.get("id") or None)
            elif act == "seed":
                extra["seeded"] = cs.seed_from_results(proj, max_hypotheses=int(req.get("n") or 4))
            elif act == "tournament":
                extra["matches"] = cs.run_empirical_tournament(proj, n_matches=req.get("n"))
            elif act == "meta-review":
                if req.get("draft"):
                    cs.draft_meta_review(proj)
                else:
                    cs.write_meta_review(proj, str(req.get("text") or ""))
                edits.record(proj, "元评审", "", "更新 Co-Scientist Meta-Review", "保存", "co_scientist/meta_review.md")
            elif act == "promote":
                extra["promoted"] = cs.promote_to_plan(proj, str(req["id"]), by="user")
                edits.record(proj, "采纳假设到方案", "", f"{req['id']} -> plan.yaml", "采纳", "plan.yaml")
            elif act == "spawn":
                t = cs.spawn_subtopic(
                    proj, str(req["id"]),
                    question=req.get("question") or None,
                    datasets=req.get("datasets") or None,
                    note=str(req.get("note") or ""),
                )
                extra["topic_id"] = topic_id(t)
                edits.record(proj, "假设派生小课题", str(req["id"]), topic_id(t), "派生", f"topics/{t.name}")
            else:
                raise KeyError(act)
            return dict(cs.state(proj), ok=True, state=_state(base, readonly=readonly), **extra)

        def do_POST(self):
            path = urlparse(self.path).path
            ok, _ = self._check_auth()
            if not ok:
                return self._send(401, {"error": "unauthorized"})
            origin = self.headers.get("Origin")
            if origin:
                host_hdr = (self.headers.get("Host") or "").strip().lower()
                if urlparse(origin).netloc.lower() != host_hdr:
                    return self._send(403, {"error": "cross-origin POST forbidden"})
            ctype = (self.headers.get("Content-Type") or "").split(";")[0].strip().lower()
            if path == "/api/library/upload":
                if ctype != "application/octet-stream":
                    return self._send(415, {"error": "Content-Type must be application/octet-stream"})
            elif ctype != "application/json":
                return self._send(415, {"error": "Content-Type must be application/json"})
            if readonly:
                return self._send(403, {"error": "只读模式（--readonly），不能修改"})
            proj: Path | None = None
            try:
                if path == "/api/library/upload":
                    from . import library
                    try:
                        raw_len = self.headers.get("Content-Length")
                        try:
                            n = int(raw_len) if raw_len is not None else -1
                        except ValueError:
                            n = -1
                        if n <= 0:
                            return self._send(400, {"error": "Content-Length must be a positive integer"})
                        if n > _MAX_UPLOAD_BYTES:
                            return self._send(413, {"error": "file too large (max 512 MB)"})
                        q = {k: v[0] for k, v in parse_qs(urlparse(self.path).query).items()}
                        raw_fn = str(q.get("filename") or "").replace("\\", "/")
                        filename = Path(raw_fn).name
                        if not filename or filename in (".", ".."):
                            return self._send(400, {"error": "filename is required"})
                        with tempfile.TemporaryDirectory() as tmpdir:
                            tmp_file = Path(tmpdir) / filename
                            rem = n
                            with tmp_file.open("wb") as out:
                                while rem > 0:
                                    chunk = self.rfile.read(min(64 * 1024, rem))
                                    if not chunk:
                                        return self._send(400, {"error": "incomplete upload body"})
                                    out.write(chunk)
                                    rem -= len(chunk)
                            is_true = lambda v: str(v or "").lower() in ("1", "true", "yes")
                            if is_true(q.get("append")):
                                rid = q.get("id") or ""
                                if not rid:
                                    return self._send(400, {"error": "id is required when append=1"})
                                res = library.add_files(
                                    rid, tmp_file, base=base, subdir=q.get("subdir") or "", source_names=[filename]
                                )
                            else:
                                tags = [t.strip() for t in str(q.get("tags") or "").split(",") if t.strip()]
                                res = library.add_resource(
                                    tmp_file,
                                    base=base,
                                    rid=q.get("id") or None,
                                    title=q.get("title") or None,
                                    kind=q.get("kind") or None,
                                    organism=q.get("organism") or None,
                                    tags=tags or None,
                                    description=q.get("description") or "",
                                    overwrite=is_true(q.get("overwrite")),
                                    source_name=filename,
                                )
                        return self._send(200, {"ok": True, "resource": res, "resources": library.list_resources(base=base)})
                    except (zipfile.BadZipFile, ET.ParseError, OSError, yaml.YAMLError) as e:
                        return self._send(400, {"error": _sanitize_error(e, base, proj)})
                n = int(self.headers.get("Content-Length", 0))
                req = json.loads(self.rfile.read(n) or b"{}")
                if path == "/api/library/update":
                    from . import library
                    try:
                        tags = req.get("tags")
                        if isinstance(tags, str):
                            tags = [t.strip() for t in tags.split(",") if t.strip()]
                        res = library.update_resource(
                            str(req["id"]),
                            base=base,
                            title=req.get("title"),
                            kind=req.get("kind"),
                            organism=req.get("organism"),
                            tags=tags,
                            description=req.get("description"),
                            readme=req.get("readme"),
                        )
                        return self._send(200, {
                            "ok": True,
                            "resource": library.get_resource(res["id"], base=base),
                            "resources": library.list_resources(base=base),
                        })
                    except (zipfile.BadZipFile, ET.ParseError, OSError, yaml.YAMLError) as e:
                        return self._send(400, {"error": _sanitize_error(e, base, proj)})
                if path == "/api/library/delete":
                    from . import library
                    try:
                        library.delete_resource(str(req["id"]), base=base)
                        return self._send(200, {"ok": True, "resources": library.list_resources(base=base)})
                    except (zipfile.BadZipFile, ET.ParseError, OSError, yaml.YAMLError) as e:
                        return self._send(400, {"error": _sanitize_error(e, base, proj)})
                if path.startswith("/api/colab/"):
                    from . import colab_monitor
                    if path == "/api/colab/stop":
                        name = str(req["name"])
                        if name not in {x["name"] for x in colab_monitor.status(base)["sessions"]}:
                            return self._send(404, {"error": "no such session"})
                        out = colab_monitor.stop(name)
                        colab_monitor.finish(base, name)
                    elif path == "/api/colab/release":
                        out = "\n".join(colab_monitor.orphans(release=True))
                    else:
                        return self._send(404, {"error": "not found"})
                    return self._send(200, {"ok": True, "output": out[-500:],
                                            "colab": colab_monitor.status(base, 0)})
                if path == "/api/learn":
                    from . import knowledge, learn, memory
                    kind, iid = str(req["kind"]), str(req["id"])
                    if req["action"] == "accept":
                        out = learn.accept(kind, iid, note=str(req.get("note", "")))
                    elif req["action"] == "reject":
                        out = learn.reject(kind, iid, str(req.get("reason", "")))
                    else:
                        return self._send(400, {"error": "action must be accept or reject"})
                    if memory.default_db_path().exists():
                        try:
                            memory.build_index(base=base)
                        except Exception:  # noqa: BLE001
                            pass
                    return self._send(200, {"ok": True, "written": out, "inbox": learn.inbox(),
                                            "kb": knowledge.index(base)})
                if path == "/api/memory/index":
                    from . import memory
                    info = memory.build_index(base=base)
                    return self._send(200, {"ok": True, **info})
                if path == "/api/memory/prune":
                    from . import learn, memory
                    try:
                        days = int(req.get("days") or 90)
                    except (TypeError, ValueError):
                        return self._send(400, {"error": "days must be a positive integer"})
                    if days < 1:
                        return self._send(400, {"error": "days must be >= 1"})
                    days = min(3650, days)
                    proposed = memory.propose_prune_lessons(base=base, stale_days=days)
                    return self._send(200, {"ok": True, "proposed": len(proposed), "inbox": learn.inbox()})
                if path == "/api/topic":
                    from .project import new_topic
                    prog = self._project(req["program"])
                    t = new_topic(prog, str(req["question"]).strip(), slug=req.get("slug") or None,
                                  datasets=req.get("datasets") or None, derived_from=req.get("from") or None,
                                  result=req.get("result") or None, note=str(req.get("note", "")))
                    from .project import topic_id
                    edits.record(t, "小课题", "", str(req["question"]).strip(), "新建",
                                 where=f"topics/{t.name}", note=str(req.get("note", "")))
                    return self._send(200, {"ok": True, "id": topic_id(t), "state": _state(base, readonly=readonly)})
                proj = self._project(req["project"])
                if path in ("/api/palette", "/api/figures/redraw", "/api/plan/update"):
                    from . import notebook_studio as studio
                    actions = {
                        "/api/palette": lambda: studio.set_palette(proj, req["palette"]),
                        "/api/figures/redraw": lambda: studio.redraw(proj, req.get("style", "default")),
                        "/api/plan/update": lambda: studio.update_plan(proj, req),
                    }
                    res = actions[path]()
                    return self._send(200, {**res, "state": _state(base, readonly=readonly)})
                if path.startswith("/api/paper/"):
                    return self._send(200, self._paper(proj, path, req))
                if path.startswith("/api/figure/"):
                    return self._send(200, self._figure(proj, path, req))
                if path.startswith("/api/cosci/"):
                    return self._send(200, self._cosci(proj, path, req))
                if path == "/api/report/draft":
                    from . import draft
                    rdir = proj.resolve() / "report"
                    if (
                        rdir.is_symlink()
                        or (rdir.exists() and (rdir.resolve() != rdir or not rdir.is_dir()))
                        or (rdir / "report.md").is_symlink()
                        or (rdir / "report.draft.md").is_symlink()
                    ):
                        return self._send(400, {"error": "invalid report path"})
                    has_import = (proj / "import_manifest.json").is_file()
                    has_plan = (proj / "plan.yaml").is_file()
                    has_sums = any((proj / "results" / "summary").glob("*.json"))
                    if not (has_import or (has_plan and has_sums)):
                        return self._send(409, {"error": "还没有完成分析的结果（需先确认 plan.yaml 并运行 bioflow run）"})
                    out = draft.draft_report(proj)
                    edits.record(proj, "报告", "", f"生成 {out.name}", "起草", f"report/{out.name}", by="user")
                    return self._send(200, {"ok": True, "file": out.name,
                                            "report": nb.report_detail(proj), "state": _state(base, readonly=readonly)})
                if path == "/api/report/export":
                    from . import draft
                    fmt = str(req.get("to") or "docx").strip().lower()
                    if fmt not in nb.REPORT_EXPORT_FORMATS:
                        return self._send(400, {"error": "to must be docx, pdf, or html"})
                    if nb._safe_report_file(proj, "report.md") is None:
                        return self._send(404, {"error": "report/report.md not found"})
                    try:
                        out = draft.export(proj, to=fmt)
                    except (RuntimeError, subprocess.CalledProcessError) as e:
                        return self._send(400, {"error": _sanitize_error(e, base, proj)})
                    edits.record(proj, "报告", "", f"导出 {out.name}", "导出", f"report/{out.name}", by="user")
                    return self._send(200, {"ok": True, "file": out.name, "fmt": fmt,
                                            "report": nb.report_detail(proj), "state": _state(base, readonly=readonly)})
                if path == "/api/todo":
                    act = req["action"]
                    if act == "add":
                        nb.add_todo(proj, req["text"], req.get("due", ""), bool(req.get("important")))
                        edits.record(proj, "待办", "", nb._todo_line(req["text"], False, req.get("due", ""),
                                                                  bool(req.get("important"))), "新增", "todo.md")
                        ok = True
                    else:
                        before = _todo_text(proj, int(req["line"]))
                        ok = nb.edit_todo(proj, int(req["line"]), req["expect"],
                                          done=req.get("done"), delete=act == "delete",
                                          text=req.get("text"), due=req.get("due"),
                                          important=req.get("important"))
                        if ok:
                            after = "" if act == "delete" else _todo_text(proj, int(req["line"]))
                            edits.record(proj, "待办", before, after, "删除" if act == "delete" else "修改",
                                         f"todo.md 第 {int(req['line']) + 1} 行")
                elif path == "/api/step":
                    before = _step_status(proj, req["dataset"], req["step"])
                    nb.set_step(proj, req["dataset"], req["step"], req["status"])
                    edits.record(proj, "步骤状态", before, req["status"],
                                 where=f"progress.md {req['dataset']} · {req['step']}")
                    ok = True
                elif path == "/api/decision":
                    from . import decisions
                    d = decisions.find(proj, req["key"]) or {}
                    if req.get("seen"):
                        decisions.mark_seen(proj, [req["key"]])
                        edits.record(proj, "决策", "", d.get("title", req["key"]), "知道了",
                                     f"decisions.yaml {req['key']}")
                    else:
                        decisions.resolve(proj, req["key"], str(req["chosen"]), by="user")
                        edits.record(proj, "决策", d.get("chosen") or "（未定）", str(req["chosen"]),
                                     where=f"decisions.yaml {req['key']}", note=d.get("title", ""))
                    ok = True
                elif path == "/api/plan/step":
                    from . import plan as pl
                    d = next(x for x in pl.load(proj)["datasets"] if x["id"] == req["dataset"])
                    before = next((st.get("card") for st in d.get("steps", []) if st["step"] == req["step"]), None)
                    pl.set_step_card(proj, req["dataset"], req["step"], req.get("card") or None)
                    edits.record(proj, "方案方法", before or "skip", req.get("card") or "skip",
                                 where=f"plan.yaml {req['dataset']} · {req['step']}")
                    ok = True
                elif path == "/api/plan/approve":
                    from . import decisions, plan as pl
                    bad = [b for b in pl.check(pl.load(proj), proj) if "approved" not in b]
                    if bad:
                        return self._send(409, {"ok": False, "error": "；".join(bad)})
                    raw = pl.load(proj)
                    edits.record(proj, "方案", raw.get("status") or "draft", "approved", "确认方案", "plan.yaml status")
                    raw["status"] = "approved"
                    pl.plan_path(proj).write_text(yaml.safe_dump(raw, sort_keys=False, allow_unicode=True,
                                                                 width=100), encoding="utf-8")
                    decisions.record(proj, "plan:approved", "auto", "Plan approved", "approved in the notebook",
                                     step="plan", chosen="approved")
                    decisions.resolve(proj, "plan:approved", "approved", by="user")
                    ok = True
                elif path == "/api/dataset":
                    allowed = {"status", "role", "notes"}
                    cur = next((d for d in nb.read_datasets(proj) if str(d.get("id")) == str(req["id"])), {})
                    new = {k: v for k, v in req.items() if k in allowed}
                    nb.upsert_dataset(proj, req["id"], **new)
                    for k, v in new.items():
                        edits.record(proj, "数据集", cur.get(k, ""), v, where=f"datasets.yaml {req['id']} · {k}")
                    ok = True
                else:
                    return self._send(404, {"error": "not found"})
                return self._send(200 if ok else 409, {"ok": ok, "state": _state(base, readonly=readonly)})
            except (KeyError, ValueError, FileNotFoundError, FileExistsError, json.JSONDecodeError) as e:
                return self._send(400, {"error": _sanitize_error(e, base, proj)})
            except Exception as e:  # noqa: BLE001  (colab CLI failures)
                return self._send(502, {"error": _sanitize_error(e, base, proj)})

    return H


def _bind_server(addr: str, port: int, handler) -> ThreadingHTTPServer:
    try:
        return ThreadingHTTPServer((addr, port), handler)
    except OSError as e:
        if e.errno in (errno.EADDRINUSE, 48, 98, 10048):  # address in use (macOS, Linux, Windows)
            kill_hint = (
                f"Get-NetTCPConnection -LocalPort {port} -State Listen | "
                f"ForEach-Object {{ Stop-Process -Id $_.OwningProcess -Force }}"
                if sys.platform == "win32"
                else f"lsof -ti tcp:{port} | xargs kill"
            )
            raise SystemExit(f"端口 {port} 已被占用：多半是旧的笔记本服务还开着。\n"
                             f"关掉它：{kill_hint}  然后重新打开；"
                             f"或者换个端口：python -m bioflow notebook --port {port + 1}")
        raise


def serve(base=None, port: int = 8765, open_browser: bool = True, host: str = "127.0.0.1",
          tailscale: bool = False, token: str | None = None, readonly: bool = False,
          no_token: bool = False) -> None:
    base = Path(base) if base else default_base()
    is_non_loopback = bool(tailscale or host not in ("127.0.0.1", "localhost", "::1"))
    if is_non_loopback and token is None and not no_token:
        token = "auto"
    if token == "auto":
        token = secrets.token_urlsafe(18)
    elif token is not None:
        token = _validate_token(token)
    handler = make_handler(base, token=token, readonly=readonly)
    qs = f"?token={token}" if token else ""
    local_srv = None

    if tailscale or host == "tailscale":
        ts_ip = tailscale_ip()
        if not ts_ip:
            raise SystemExit("未检测到运行中的 Tailscale IPv4：请先打开并登录 Tailscale，或改用 --host 0.0.0.0")
        srv = _bind_server(ts_ip, port, handler)
        local_err = ""
        try:
            local_srv = ThreadingHTTPServer(("127.0.0.1", port), handler)
            threading.Thread(target=local_srv.serve_forever, daemon=True).start()
        except OSError as e:
            local_srv = None
            local_err = str(e)
        open_url = f"http://127.0.0.1:{port}/{qs}" if local_srv else f"http://{ts_ip}:{port}/{qs}"
        print("BioFlow 项目笔记本（Tailscale 模式，不对公共 Wi-Fi 开放）")
        print(f"  手机 / Tailscale: http://{ts_ip}:{port}/{qs}")
        if local_srv:
            print(f"  本机浏览器:       http://127.0.0.1:{port}/{qs}")
        elif local_err:
            print(f"  提示: 本机 127.0.0.1:{port} 绑定失败 ({local_err})，请使用上方 Tailscale 地址打开")
        print(f"  课题目录: {base}" + (" · 只读模式（--readonly）" if readonly else "") + " · Ctrl+C 退出")
        if sys.platform == "win32":
            print(f"  若手机打不开，请在管理员 PowerShell 放行端口: New-NetFirewallRule "
                  f'-DisplayName "BioFlow Notebook (Tailscale)" -Direction Inbound -Protocol TCP '
                  f"-LocalPort {port} -LocalAddress {ts_ip} -Action Allow")
    else:
        srv = _bind_server(host, port, handler)
        open_url = f"http://127.0.0.1:{port}/{qs}" if host in ("0.0.0.0", "") else f"http://{host}:{port}/{qs}"
        print(f"BioFlow 项目笔记本: {open_url}  (课题目录 {base}"
              + (" · 只读模式" if readonly else "") + "; Ctrl+C 退出)")
        if host == "0.0.0.0":
            ts_ip = tailscale_ip()
            lip = lan_ip()
            if ts_ip:
                print(f"  Tailscale 访问: http://{ts_ip}:{port}/{qs}")
            if lip:
                print(f"  局域网访问:    http://{lip}:{port}/{qs}")
            if not token:
                print("  提示: 监听 0.0.0.0 未设访问口令，如在公共网络建议加 --token 或改用 --tailscale")

    if open_browser:
        threading.Timer(0.6, lambda: webbrowser.open(open_url)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        if local_srv is not None:
            local_srv.shutdown()
            local_srv.server_close()
        srv.server_close()
