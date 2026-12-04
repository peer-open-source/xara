import hashlib
import json
import os
import subprocess
from pathlib import Path

directory = Path("wheelhouse")
manifest = json.loads((directory / "manifest.json").read_text())
wheel = directory / manifest["filename"]
digest = hashlib.sha256(wheel.read_bytes()).hexdigest()
assert digest == manifest["sha256"], "Wheel changed during tests"
benchmark_sha = subprocess.check_output(
    ["git", "-C", "benchmarks", "rev-parse", "HEAD"], text=True
).strip()
result = {
    "schema": 3,
    "repository": os.environ["GITHUB_REPOSITORY"],
    "platform": manifest["platform"],
    "source_sha": manifest["source_sha"],
    "wheel_sha256": digest,
    "build_run_id": manifest["run_id"],
    "build_run_attempt": manifest["run_attempt"],
    "python_tags": ["cp310", "cp311", "cp312", "cp313"],
    "smoke_test": "passed",
    "benchmarks": "passed",
    "benchmark_python": "3.12",
    "benchmark_ignored_files": [] if os.environ["WHEEL_PLATFORM"] == "linux-x86_64" else [
        "frame-0302/test_frame_0302.py",
        "frame-0303/test_fiber_0303.py",
        "frame-1301/test_frame_1301.py",
    ],
    "benchmark_sha": benchmark_sha,
    "test_run_id": int(os.environ["GITHUB_RUN_ID"]),
    "test_run_attempt": int(os.environ["GITHUB_RUN_ATTEMPT"]),
    "test_workflow_sha": os.environ["GITHUB_SHA"],
}
(directory / "test.json").write_text(json.dumps(result, indent=2) + "\n")
with open(os.environ["GITHUB_STEP_SUMMARY"], "a") as summary:
    summary.write(f"Tested `{wheel.name}` from build run `{manifest['run_id']}`.\n\n")
    summary.write(f"Use test run ID `{result['test_run_id']}` in Publish wheels.\n")
