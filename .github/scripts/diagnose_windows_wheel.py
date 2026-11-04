"""Inspect DLL loading after a failed Windows smoke test."""

import ctypes
import os
import sys
from importlib.metadata import distributions
from pathlib import Path

from opensees.tcl import _build_extension_env, resolve_library, tkinter


def main():
    print("\nWindows DLL diagnostics (separate process)", flush=True)
    print(f"Python: {sys.executable}")
    print(f"Environment: {sys.prefix}; base: {sys.base_prefix}")
    print(f"CONDA_PREFIX: {os.environ.get('CONDA_PREFIX')}")
    print(f"PATH: {os.environ.get('PATH')}")

    library = Path(resolve_library()[1]).resolve()
    print(f"Runtime: {library}; exists: {library.is_file()}")
    interp = tkinter.Tcl()
    print(f"Tcl: {interp.eval('info patchlevel')}")
    try:
        with _build_extension_env():
            interp.tk.call("load", str(library))
    except tkinter.TclError as error:
        print(f"Tcl load: {error}")
        print(f"Tcl errorCode: {interp.tk.call('set', 'errorCode')}")
    else:
        print("Tcl load succeeded in diagnostic process")

    # Match Tcl's LOAD_WITH_ALTERED_SEARCH_PATH, rather than ctypes' default flags.
    try:
        with _build_extension_env():
            handle = ctypes.WinDLL(str(library), winmode=0x00000008)
    except OSError as error:
        print(f"Native load: WinError {error.winerror}: {error}")
    else:
        print(f"Native load succeeded: {handle._handle}")

    # RECORD tells us where pip actually put the DLLs, including .data files.
    # Report locations without adding them to PATH or preloading dependencies.
    for dist in sorted(distributions(), key=lambda d: d.metadata['Name'].lower()):
        name = dist.metadata['Name']
        if name.lower() != 'opensees' and not name.lower().startswith(('intel-', 'mkl', 'tbb', 'tcmlib', 'umf')):
            continue
        print(f"\n{name} {dist.version}:")
        for entry in dist.files or ():
            if str(entry).lower().endswith('.dll'):
                path = Path(dist.locate_file(entry)).resolve()
                print(f"  {path} (exists: {path.is_file()})")


if __name__ == '__main__':
    main()
