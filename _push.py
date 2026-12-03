"""Push the current commit to GitHub through the REST API.

`git push` over HTTPS to github.com is unreliable on this network, while
api.github.com works. This script rebuilds the working tree as a GitHub tree
object from the files in this directory and moves `main` to a new commit.
Delete it after use; it is not part of the repository.
"""
import base64
import json
import os
import subprocess
import urllib.error
import urllib.request

REPO = "summus-kong/HEOSCHMA"
BRANCH = "main"
TOKEN = subprocess.check_output(["gh", "auth", "token"], text=True).strip()
API = "https://api.github.com"
SKIP_DIRS = {".git"}


def call(method, path, payload=None):
    data = json.dumps(payload).encode() if payload is not None else None
    req = urllib.request.Request(
        f"{API}{path}",
        data=data,
        method=method,
        headers={
            "Authorization": f"Bearer {TOKEN}",
            "Accept": "application/vnd.github+json",
            "X-GitHub-Api-Version": "2022-11-28",
            "Content-Type": "application/json",
        },
    )
    try:
        with urllib.request.urlopen(req, timeout=90) as resp:
            body = resp.read()
            return json.loads(body) if body else None
    except urllib.error.HTTPError as err:
        raise RuntimeError(f"{method} {path} -> {err.code}: {err.read().decode()[:800]}")


def desired_files():
    """Every tracked file in the working directory, as POSIX paths."""
    out = []
    for root, dirs, files in os.walk("."):
        dirs[:] = [d for d in dirs if d not in SKIP_DIRS]
        for name in files:
            rel = os.path.relpath(os.path.join(root, name), ".")
            out.append(rel.replace(os.sep, "/"))
    return sorted(out)


ref = call("GET", f"/repos/{REPO}/git/ref/heads/{BRANCH}")
head_sha = ref["object"]["sha"]
head = call("GET", f"/repos/{REPO}/git/commits/{head_sha}")
print("remote head:", head_sha)

current = call("GET", f"/repos/{REPO}/git/trees/{head['tree']['sha']}?recursive=1")
remote_paths = {e["path"]: e for e in current["tree"] if e["type"] == "blob"}

local_paths = desired_files()
print("local files :", local_paths)

entries = []
for path in local_paths:
    with open(path, "rb") as handle:
        content = handle.read()
    blob = call(
        "POST",
        f"/repos/{REPO}/git/blobs",
        {"content": base64.b64encode(content).decode(), "encoding": "base64"},
    )
    entries.append({"path": path, "mode": "100644", "type": "blob", "sha": blob["sha"]})
    print("  blob", path, len(content))

for path in sorted(set(remote_paths) - set(local_paths)):
    entries.append({"path": path, "mode": "100644", "type": "blob", "sha": None})
    print("  delete", path)

tree = call(
    "POST",
    f"/repos/{REPO}/git/trees",
    {"base_tree": head["tree"]["sha"], "tree": entries},
)
print("tree:", tree["sha"])

message = subprocess.check_output(
    ["git", "log", "-1", "--format=%B"], text=True
).strip()

commit = call(
    "POST",
    f"/repos/{REPO}/git/commits",
    {"message": message, "tree": tree["sha"], "parents": [head_sha]},
)
print("commit:", commit["sha"])

call("PATCH", f"/repos/{REPO}/git/refs/heads/{BRANCH}", {"sha": commit["sha"], "force": False})
print("done")
