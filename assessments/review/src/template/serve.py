#!/usr/bin/env python3
"""Phase B de l'outil de correction générique : serveur local du synoptique.

    python serve.py --data out/<session> [--port 8765] [--no-browser]

Sert l'interface (web/) et les images de la session, expose :
    GET  /api/data    → data.json (lecture seule)
    GET  /api/grades  → grades.json
    POST /api/grades  → sauvegarde des notes (écriture atomique sur disque)
    POST /api/export-pdf → copies annotées (notes + commentaires) dans
                        out/<session>/export_pdf/ (voir export_pdf.py)

Stdlib uniquement : fonctionne sous Linux et Windows.
"""

import argparse
import datetime
import json
import shutil
import sys
import threading
import webbrowser
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

HERE = Path(__file__).resolve().parent
WEB_DIR = HERE / "web"

MIME = {".html": "text/html; charset=utf-8",
        ".js": "text/javascript; charset=utf-8",
        ".css": "text/css; charset=utf-8",
        ".png": "image/png", ".jpg": "image/jpeg", ".jpeg": "image/jpeg",
        ".json": "application/json; charset=utf-8",
        ".pdf": "application/pdf",
        ".svg": "image/svg+xml"}


def atomic_write_json(path, obj):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, ensure_ascii=False, indent=2),
                   encoding="utf-8")
    tmp.replace(path)


class State:
    def __init__(self, data_dir):
        self.data_dir = Path(data_dir).resolve()
        self.grades_file = self.data_dir / "grades.json"
        self.lock = threading.Lock()
        self.backup_done = False
        data = json.loads((self.data_dir / "data.json").read_text(encoding="utf-8"))
        self.student_ids = {s["id"] for s in data["students"]}
        self.leaf_ids = set()
        for part in data["parts"]:
            for ex in part["exercises"]:
                if ex.get("subs"):
                    self.leaf_ids.update(s["id"] for s in ex["subs"])
                else:
                    self.leaf_ids.add(ex["id"])


class Handler(BaseHTTPRequestHandler):
    state: State = None  # injecté au démarrage

    def log_message(self, fmt, *args):
        pass  # silencieux

    def _send(self, code, body, ctype="application/json; charset=utf-8"):
        if isinstance(body, (dict, list)):
            body = json.dumps(body, ensure_ascii=False).encode("utf-8")
        elif isinstance(body, str):
            body = body.encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _send_file(self, root, rel):
        path = (root / rel).resolve()
        if not str(path).startswith(str(root.resolve())) or not path.is_file():
            self._send(HTTPStatus.NOT_FOUND, {"error": "not found"})
            return
        ctype = MIME.get(path.suffix.lower(), "application/octet-stream")
        body = path.read_bytes()
        self.send_response(HTTPStatus.OK)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        # no-store everywhere: images are regenerated when prepare.py is rerun
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        st = self.state
        path = self.path.split("?", 1)[0]
        if path == "/":
            self._send_file(WEB_DIR, Path("index.html"))
        elif path == "/api/data":
            self._send_file(st.data_dir, Path("data.json"))
        elif path == "/api/grades":
            with st.lock:
                self._send_file(st.data_dir, Path("grades.json"))
        elif path.startswith("/images/") or path.startswith("/export_pdf/"):
            self._send_file(st.data_dir, Path(path.lstrip("/")))
        else:
            self._send_file(WEB_DIR, Path(path.lstrip("/")))

    def _export_pdf(self):
        st = self.state
        try:
            import export_pdf   # PyMuPDF : présent dans l'environnement
            with st.lock:
                out_dir, files = export_pdf.export(st.data_dir, HERE)
        except Exception as e:
            self._send(HTTPStatus.INTERNAL_SERVER_ERROR,
                       {"ok": False, "error": f"{type(e).__name__}: {e}"})
            return
        self._send(HTTPStatus.OK, {"ok": True, "folder": str(out_dir),
                                   "files": files})

    def do_POST(self):
        st = self.state
        if self.path.split("?", 1)[0] == "/api/export-pdf":
            self._export_pdf()
            return
        if self.path.split("?", 1)[0] != "/api/grades":
            self._send(HTTPStatus.NOT_FOUND, {"error": "not found"})
            return
        try:
            length = int(self.headers.get("Content-Length", 0))
            payload = json.loads(self.rfile.read(length).decode("utf-8"))
            grades = payload["grades"]
            assert isinstance(grades, dict)
            for sid, g in grades.items():
                if sid not in st.student_ids:
                    raise ValueError(f"étudiant inconnu : {sid}")
                if not isinstance(g, dict):
                    raise ValueError(f"notes invalides pour {sid}")
                for lid, val in g.items():
                    if lid not in st.leaf_ids:
                        raise ValueError(f"exercice inconnu : {lid}")
                    if val is not None and not isinstance(val, (int, float)):
                        raise ValueError(f"note non numérique : {sid}/{lid}")
            # Réponses QCM corrigées manuellement (optionnel)
            qcm_answers = payload.get("qcm_answers") or {}
            if not isinstance(qcm_answers, dict):
                raise ValueError("qcm_answers doit être un objet")
            for sid, ans in qcm_answers.items():
                if sid not in st.student_ids:
                    raise ValueError(f"étudiant inconnu (qcm) : {sid}")
                if not isinstance(ans, dict):
                    raise ValueError(f"réponses QCM invalides pour {sid}")
                for q, v in ans.items():
                    if not isinstance(v, str):
                        raise ValueError(f"réponse QCM non textuelle : {sid}/Q{q}")
            # Commentaires par question : {sid: {leaf: texte}}
            comments = payload.get("comments") or {}
            # Réponses vrai/faux saisies : {sid: {leaf: {item: "T"|"F"|""}}}
            tf_answers = payload.get("tf_answers") or {}
            # Notes proposées à vérifier : {sid: {leaf: true}}
            proposed = payload.get("proposed") or {}
            for sid, per in proposed.items():
                if sid not in st.student_ids or not isinstance(per, dict) or \
                        any(l not in st.leaf_ids for l in per):
                    raise ValueError(f"proposed invalide : {sid}")
            for name, obj in (("comments", comments), ("tf_answers", tf_answers)):
                if not isinstance(obj, dict):
                    raise ValueError(f"{name} doit être un objet")
                for sid, per in obj.items():
                    if sid not in st.student_ids or not isinstance(per, dict):
                        raise ValueError(f"{name} : étudiant inconnu {sid}")
                    for lid, val in per.items():
                        if lid not in st.leaf_ids:
                            raise ValueError(f"{name} : exercice inconnu {lid}")
                        ok = (isinstance(val, str) if name == "comments" else
                              isinstance(val, dict) and all(
                                  isinstance(a, str) for a in val.values()))
                        if not ok:
                            raise ValueError(f"{name} invalide : {sid}/{lid}")
            # Formule de correction de la note (optionnelle)
            correction_formula = payload.get("correction_formula", "")
            if not isinstance(correction_formula, str):
                raise ValueError("correction_formula doit être une chaîne")
        except Exception as e:
            self._send(HTTPStatus.BAD_REQUEST, {"ok": False, "error": str(e)})
            return

        now = datetime.datetime.now()
        with st.lock:
            if not st.backup_done and st.grades_file.exists():
                stamp = now.strftime("%Y%m%d-%H%M%S")
                shutil.copy2(st.grades_file,
                             st.grades_file.with_name(
                                 f"grades.backup.{stamp}.json"))
                st.backup_done = True
            doc = {"version": 1,
                   "updated": now.isoformat(timespec="seconds"),
                   "grades": grades,
                   "qcm_answers": qcm_answers,
                   "correction_formula": correction_formula,
                   "comments": comments,
                   "tf_answers": tf_answers,
                   "proposed": proposed}
            atomic_write_json(st.grades_file, doc)
        self._send(HTTPStatus.OK, {"ok": True, "updated": doc["updated"]})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", required=True,
                        help="répertoire de session produit par prepare.py run")
    parser.add_argument("--port", type=int, default=8765)
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--no-browser", action="store_true",
                        help="ne pas ouvrir le navigateur automatiquement")
    args = parser.parse_args()

    data_dir = Path(args.data)
    if not (data_dir / "data.json").exists():
        sys.exit(f"{data_dir}/data.json introuvable : lancer prepare.py run "
                 f"d'abord")

    Handler.state = State(data_dir)
    server = ThreadingHTTPServer((args.host, args.port), Handler)
    url = f"http://{args.host}:{args.port}/"
    print(f"Synoptique de correction : {url}  (Ctrl-C pour arrêter)")
    if not args.no_browser:
        threading.Timer(0.5, webbrowser.open, args=(url,)).start()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nArrêt.")


if __name__ == "__main__":
    main()
