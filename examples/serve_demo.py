import json
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path
import subprocess
import sys


class DemoHandler(BaseHTTPRequestHandler):
    def respond(self, status, content_type, body):
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        if self.path != "/":
            self.send_error(404)
            return
        self.respond(200, "text/html; charset=utf-8",
                     (self.server.build_dir / "plots.html").read_bytes())

    def do_POST(self):
        if self.path != "/calculate":
            self.send_error(404)
            return
        if self.headers.get_content_type() != "application/json":
            self.send_error(415)
            return
        try:
            length = int(self.headers.get("Content-Length", "0"))
            if not 0 < length <= 8192:
                raise ValueError
            args = json.loads(self.rfile.read(length))
            if not isinstance(args, list) or not 1 <= len(args) <= 4 or not all(
                isinstance(arg, str) and "\0" not in arg for arg in args
            ):
                raise ValueError
        except ValueError:
            self.respond(400, "application/json", b'{"error":"Invalid calculation inputs."}')
            return

        try:
            result = subprocess.run(
                [self.server.build_dir / "math_engine_calculate", *args],
                capture_output=True, text=True, timeout=5,
            )
            response = (
                {"error": result.stderr.strip() or "Calculation failed."} if result.returncode
                else {"result": result.stdout.strip()}
            )
            if result.returncode == 0 and args[0] in {"binomial", "geometric", "expected", "simulate"}:
                selected, *rows = result.stdout.strip().splitlines()
                if args[0] == "expected":
                    points = [list(map(float, row.split())) for row in rows]
                else:
                    start = 1 if args[0] == "geometric" else 0
                    points = [[index, float(row)] for index, row in enumerate(rows, start)]
                response = {"result": selected, "points": points}
        except subprocess.TimeoutExpired:
            response = {"error": "Calculation timed out. Try smaller inputs."}
        self.respond(422 if "error" in response else 200, "application/json",
                     json.dumps(response).encode())


def main():
    build_dir = Path(sys.argv[1]).resolve()
    with HTTPServer(("127.0.0.1", 0), DemoHandler) as server:
        server.build_dir = build_dir
        url = f"http://127.0.0.1:{server.server_port}/"
        print(f"Math Engine is running at {url}\nPress Ctrl+C to stop.", flush=True)
        if subprocess.run([*sys.argv[2:], url], check=False).returncode:
            print("Open the address above in your browser.", file=sys.stderr)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass


if __name__ == "__main__":
    main()
