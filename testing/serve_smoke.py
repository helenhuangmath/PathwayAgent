"""Start the web app as a user does and check that it answers. Runs on Windows, macOS and Linux.

Three cases of `pathwayagent serve`:
  1. a free port: the app answers the health check and serves the form;
  2. a second start on the same port: it reports the running app and exits with code 0;
  3. a port held by another program: it moves to the next free port.

No gene-set library is needed. Usage: python testing/serve_smoke.py
"""
from __future__ import annotations

import json
import os
import socket
import subprocess
import sys
import tempfile
import time
import urllib.request
from pathlib import Path


def free_port() -> int:
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


def get(url: str, timeout: float = 2) -> bytes:
    with urllib.request.urlopen(url, timeout=timeout) as r:
        return r.read()


def wait_health(port: int, proc: subprocess.Popen, seconds: float = 90) -> dict:
    end = time.time() + seconds
    while time.time() < end:
        if proc.poll() is not None:
            raise AssertionError(f"server exited with code {proc.returncode}")
        try:
            return json.loads(get(f"http://127.0.0.1:{port}/api/v1/health"))
        except OSError:
            time.sleep(0.5)
    raise AssertionError(f"no answer on port {port} within {seconds} s")


def start(port: int, env: dict, log: Path) -> subprocess.Popen:
    return subprocess.Popen([sys.executable, "-m", "pathwayagent", "serve", "--port", str(port), "--no-browser"],
                            env=env, stdout=open(log, "w", encoding="utf-8"), stderr=subprocess.STDOUT)


def stop(proc: subprocess.Popen):
    proc.terminate()
    try:
        proc.wait(timeout=20)
    except subprocess.TimeoutExpired:
        proc.kill()
        proc.wait(timeout=20)


def main():
    with tempfile.TemporaryDirectory(prefix="pathwayagent-serve-", ignore_cleanup_errors=True) as tmp:
        root = Path(tmp)
        env = dict(os.environ, PATHWAYAGENT_LIBRARY=str(root / "library"), PATHWAYAGENT_RESULTS=str(root / "results"),
                   MPLCONFIGDIR=str(root / "matplotlib"), PYTHONUNBUFFERED="1")

        # 1. a free port
        port = free_port()
        first = start(port, env, root / "first.log")
        try:
            health = wait_health(port, first)
            assert health["ok"] is True, health
            assert b"PathwayAgent" in get(f"http://127.0.0.1:{port}/")
            options = json.loads(get(f"http://127.0.0.1:{port}/api/v1/options"))
            assert "local_ora" in options["tools"], list(options)
            print(f"1. serving on port {port}: version {health['version']}, {len(options['tools'])} tools")

            # 2. a second start on the same port
            second = subprocess.run([sys.executable, "-m", "pathwayagent", "serve", "--port", str(port),
                                     "--no-browser"], env=env, capture_output=True, text=True, timeout=120)
            assert second.returncode == 0, second.stdout + second.stderr
            assert "already running" in second.stdout, second.stdout + second.stderr
            print("2. second start:", second.stdout.strip())
        finally:
            stop(first)

        # A restart straight after a stop gets the same port back.
        again = start(port, env, root / "again.log")
        try:
            assert wait_health(port, again)["ok"] is True
            print(f"   restart: serving on port {port} again")
        finally:
            stop(again)

        # 3. a port held by another program
        with socket.socket() as other:
            other.bind(("127.0.0.1", 0))
            other.listen(1)
            taken = other.getsockname()[1]
            third = start(taken, env, root / "third.log")
            try:
                line, end = "", time.time() + 90
                while "using" not in line and time.time() < end:
                    assert third.poll() is None, (root / "third.log").read_text(encoding="utf-8")
                    line = (root / "third.log").read_text(encoding="utf-8")
                    time.sleep(0.5)
                moved = int(line.split("using ")[1].split()[0])
                assert moved != taken
                assert wait_health(moved, third)["ok"] is True
                print(f"3. port {taken} was taken: serving on {moved}")
            finally:
                stop(third)
    print("Serve smoke passed")


if __name__ == "__main__":
    main()
