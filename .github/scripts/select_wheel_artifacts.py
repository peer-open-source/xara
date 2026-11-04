import json
import os
import re
import subprocess

def api(path):
    return json.loads(subprocess.check_output(["gh", "api", path]))
repo = os.environ["GITHUB_REPOSITORY"]
ids = re.split(r"[,\s]+", os.environ["BUILD_RUN_IDS"].strip())
if not all(re.fullmatch(r"[1-9][0-9]*", rid) for rid in ids) or len(ids) != len(set(ids)):
    raise ValueError("Provide unique numeric build run IDs separated by commas or whitespace")
platforms = {
    "linux-x86_64": "ubuntu-24.04",
    "macos-arm64": "macos-15",
    "macos-x86_64": "macos-15-intel",
    "windows-x86_64": "windows-2022",
}
chosen = os.environ["SELECTED_PLATFORM"]
if chosen != "all" and chosen not in platforms:
    raise ValueError(f"Unknown platform {chosen}")
pattern = re.compile(r"wheels-(linux-x86_64|macos-arm64|macos-x86_64|windows-x86_64)-attempt-([1-9][0-9]*)")
selected = {}
for rid in ids:
    run = api(f"repos/{repo}/actions/runs/{rid}")
    if run["path"].split("@", 1)[0] != ".github/workflows/build-wheels.yml" or run["event"] != "workflow_dispatch" or run["status"] != "completed":
        raise ValueError(f"Run {rid} must be a completed manual build-wheels.yml run")
    candidates = {}
    page = 1
    while True:
        artifacts = api(f"repos/{repo}/actions/runs/{rid}/artifacts?per_page=100&page={page}")["artifacts"]
        for artifact in artifacts:
            match = pattern.fullmatch(artifact["name"])
            if not match:
                continue
            platform, attempt = match.groups()
            record = (int(attempt), artifact["id"], artifact)
            if platform not in candidates or record[:2] > candidates[platform][:2]:
                candidates[platform] = record
        if len(artifacts) < 100:
            break
        page += 1
    if not candidates:
        raise ValueError(f"Build run {rid} has no candidate wheel artifacts")
    for platform, (attempt, artifact_id, artifact) in candidates.items():
        selected[platform] = {"platform": platform, "os": platforms[platform],
                              "artifact_id": artifact_id, "build_run_id": int(rid),
                              "build_run_attempt": attempt, "build_workflow_sha": run["head_sha"],
                              "expired": artifact["expired"]}
matrix = [value for key, value in selected.items() if chosen in ("all", key)]
if not matrix:
    raise ValueError(f"No candidate artifact found for {chosen}")
if any(row["expired"] for row in matrix):
    raise ValueError("A selected candidate artifact expired; rebuild that platform")
with open(os.environ["GITHUB_OUTPUT"], "a") as out:
    out.write("matrix=" + json.dumps({"include": matrix}) + "\n")
with open(os.environ["GITHUB_STEP_SUMMARY"], "a") as summary:
    summary.write(f"Testing {len(matrix)} candidate wheel(s) from build runs {', '.join(ids)}.\n")
