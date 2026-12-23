"""Development server: static files with caching disabled, so a normal reload always runs the latest code.

Python's plain `http.server` sends no Cache-Control header; browsers then reuse cached ES modules
on reload and keep running old code after an edit.
"""
import sys
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path


class NoCacheHandler(SimpleHTTPRequestHandler):
    def end_headers(self):
        self.send_header('Cache-Control', 'no-store')
        super().end_headers()


if __name__ == '__main__':
    port = int(sys.argv[1]) if len(sys.argv) > 1 else 8000
    handler = partial(NoCacheHandler, directory=str(Path(__file__).parent))
    print(f'Serving on http://localhost:{port}')
    ThreadingHTTPServer(('', port), handler).serve_forever()
