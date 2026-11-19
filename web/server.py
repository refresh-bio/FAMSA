"""
Local dev server for FAMSA WebAssembly.
Adds COOP/COEP headers required for SharedArrayBuffer (pthreads).

Usage:  python web/server.py
Then open: http://localhost:7890
"""
import http.server
import os

PORT = 7890
WEB_DIR = os.path.dirname(os.path.abspath(__file__))


class FAMSAHandler(http.server.SimpleHTTPRequestHandler):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=WEB_DIR, **kwargs)

    def end_headers(self):
        self.send_header("Cross-Origin-Opener-Policy", "same-origin")
        self.send_header("Cross-Origin-Embedder-Policy", "require-corp")
        super().end_headers()

    def log_message(self, fmt, *args):
        print(f"  {self.address_string()} {fmt % args}")


if __name__ == "__main__":
    os.chdir(WEB_DIR)
    with http.server.HTTPServer(("", PORT), FAMSAHandler) as srv:
        print(f"FAMSA web server running at http://localhost:{PORT}")
        print("Press Ctrl+C to stop.\n")
        srv.serve_forever()
