#!/usr/bin/env python3
"""Download one pinned tool from config/tools.yaml into a directory and verify it.

Usage: install_tool.py TOOLS_YAML TOOL_ID DEST_DIR

Writes DEST_DIR/<binary> (path as in tools.yaml) and DEST_DIR/INSTALLED.txt
(source, date, SHA-256). Fails if a checksum differs from the pin.
"""
import datetime
import hashlib
import os
import subprocess
import sys
import zipfile

import yaml


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def fetch(url, dest):
    subprocess.run(["curl", "-sSfL", "--retry", "3", "-o", dest, url], check=True)


def main():
    tools_yaml, tool_id, dest = sys.argv[1:4]
    pin = yaml.safe_load(open(tools_yaml))[tool_id]
    os.makedirs(dest, exist_ok=True)
    binary = os.path.join(dest, pin["binary"])

    if tool_id == "cpgisle":
        tarball = os.path.join(dest, os.path.basename(pin["url"]))
        sums = os.path.join(dest, "SHA256SUMS")
        fetch(pin["url"], tarball)
        fetch(pin["checksums_url"], sums)
        expected = {line.split()[1].lstrip("*"): line.split()[0] for line in open(sums) if line.strip()}
        got = sha256(tarball)
        if expected.get(os.path.basename(tarball)) != got:
            sys.exit(f"{tarball}: SHA-256 {got} not in SHA256SUMS")
        subprocess.run(["tar", "xzf", tarball, "-C", dest], check=True)
    elif "repo" in pin:
        repo = os.path.join(dest, "repo")
        if not os.path.isdir(repo):
            subprocess.run(["git", "clone", "-q", pin["repo"], repo], check=True)
        subprocess.run(["git", "-C", repo, "checkout", "-q", pin["commit"]], check=True)
    elif pin["url"].endswith(".zip"):
        archive = os.path.join(dest, os.path.basename(pin["url"]))
        fetch(pin["url"], archive)
        with zipfile.ZipFile(archive) as z:
            z.extract(pin["binary"], dest)
    else:
        fetch(pin["url"], binary)

    got = sha256(binary)
    if got != pin["binary_sha256"]:
        sys.exit(f"{binary}: SHA-256 {got}, pinned {pin['binary_sha256']}")
    os.chmod(binary, 0o755)
    with open(os.path.join(dest, "INSTALLED.txt"), "w") as f:
        f.write(f"tool\t{tool_id}\nsource\t{pin.get('url') or pin.get('repo')}\n")
        f.write(f"date\t{datetime.date.today().isoformat()}\nsha256\t{got}\n")


if __name__ == "__main__":
    main()
