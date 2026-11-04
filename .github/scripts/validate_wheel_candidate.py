import hashlib
import json
import os
from pathlib import Path

directory = Path("wheelhouse")
manifest = json.loads((directory / "manifest.json").read_text())
wheels = list(directory.glob("*.whl"))
assert len(wheels) == 1 and wheels[0].name == manifest["filename"], "Invalid wheel artifact"
# Schema 2 is the earlier one-wheel-per-platform build format; it
# can be retested here even though it previously contained test data.
assert manifest["schema"] in (2, 3) and manifest["repository"] == os.environ["GITHUB_REPOSITORY"]
assert manifest["platform"] == os.environ["WHEEL_PLATFORM"]
assert manifest["run_id"] == int(os.environ["BUILD_RUN_ID"])
assert manifest["run_attempt"] == int(os.environ["BUILD_RUN_ATTEMPT"])
assert manifest["workflow_sha"] == os.environ["BUILD_WORKFLOW_SHA"]
assert hashlib.sha256(wheels[0].read_bytes()).hexdigest() == manifest["sha256"], "Wheel checksum mismatch"
