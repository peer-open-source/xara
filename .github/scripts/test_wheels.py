import os
import subprocess
import tempfile
from pathlib import Path

root = Path.cwd()
wheels = list((root / "wheelhouse").glob("*.whl"))
assert len(wheels) == 1, f"Expected one retagged wheel: {wheels}"

wheel = wheels[0]
test_env = os.environ.copy()
# Always test the runtime included in this wheel.
test_env.pop("XARA_RT", None)
test_env.pop("OPENSEESRT_LIB", None)

smoke = ("from opensees.tcl import _create_interp; t = _create_interp(); "
         "t.eval('model BasicBuilder -ndm 1 -ndf 1'); t.eval('node 1 0.0'); "
         "assert t.eval('getNodeTags').split() == ['1']")

with tempfile.TemporaryDirectory(prefix="opensees-wheel-tests-") as temp:
    for tag in ("310", "311", "312", "313"):
        print(f"Testing {wheel.name} on Python {tag}", flush=True)
        envdir = Path(temp) / tag
        subprocess.run([os.environ["TEST_PY" + tag], "-m", "venv", str(envdir)], check=True, env=test_env)
        python = envdir / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
        subprocess.run([str(python), "-m", "pip", "install", str(wheel)], check=True, cwd=temp, env=test_env)
        try:
            subprocess.run([str(python), "-c", smoke], check=True, cwd=temp, env=test_env)
        except subprocess.CalledProcessError:
            if os.name == "nt":
                # Diagnose separately so probing DLLs cannot make the smoke test pass.
                diagnostic = Path(__file__).resolve().with_name("diagnose_windows_wheel.py")
                subprocess.run([str(python), str(diagnostic)], cwd=temp, env=test_env,
                               check=False, timeout=60)
            raise
        if tag == "312":
            linux = os.environ["WHEEL_PLATFORM"] == "linux-x86_64"
            dependencies = ["pytest", "xara", "xara_prism"]
            if linux:
                dependencies.append("jax")
            subprocess.run([str(python), "-m", "pip", "install", *dependencies], check=True, env=test_env)
            subprocess.run([str(python), "-m", "pip", "check"], check=True, env=test_env)
            library = subprocess.check_output([
                str(python), "-c", "from opensees.tcl import resolve_library; print(resolve_library()[1])"
            ], cwd=temp, text=True, env=test_env).strip()
            assert Path(library).is_file(), f"Missing native runtime: {library}"

            env = {**test_env, "OPENSEESRT_LIB": library, "XARA_RT": library}
            pytest_args = ["-s", "-vvv", "-x", "-k", "not test_solve_1001 and not test_frame_1010"]
            if not linux:
                # Ignore before collection: these modules import JAX at module scope.
                pytest_args += ["--ignore=frame-0302/test_frame_0302.py",
                                "--ignore=frame-0303/test_fiber_0303.py",
                                "--ignore=frame-1301/test_frame_1301.py"]
            subprocess.run([str(python), "-X", "faulthandler", "-m", "pytest", *pytest_args],
                           cwd=root / "benchmarks/benchmarks", env=env, check=True)
