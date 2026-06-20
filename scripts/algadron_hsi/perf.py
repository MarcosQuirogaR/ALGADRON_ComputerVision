"""Wall-clock and peak-memory instrumentation for the pipeline stages.

The framework claims a working-memory envelope governed by the spectral
dimension rather than the scene extent. That claim is only worth making if it is
measured, so every stage records its wall time and the peak resident set size of
the process into a single CSV that the manuscript's performance table is built
from.

Two figures are recorded, and the distinction matters for the memory claim:

* **Peak private** is the peak private commit charge: the memory the process
  actually requires. This is what the bounded-envelope claim is about, and it is
  the figure to quote.
* **Peak working set** additionally counts the pages of the memory-mapped cube
  that the operating system currently holds resident. Those pages are clean and
  evictable, so a working set approaching the file size reflects the OS using
  otherwise-idle RAM as cache, not a memory requirement of the pipeline. Quoting
  it alone would misrepresent the method as needing tens of gigabytes.

No third-party dependency is required.
"""

from __future__ import annotations

import csv
import platform
import sys
import time
from contextlib import contextmanager
from pathlib import Path


def peak_memory_bytes() -> tuple[int | None, int | None]:
    """(peak private commit, peak working set) for this process, in bytes.

    Either element is None where the platform cannot report it.
    """
    if platform.system() == "Windows":
        try:
            import ctypes
            from ctypes import wintypes

            class _Counters(ctypes.Structure):
                _fields_ = [
                    ("cb", wintypes.DWORD),
                    ("PageFaultCount", wintypes.DWORD),
                    ("PeakWorkingSetSize", ctypes.c_size_t),
                    ("WorkingSetSize", ctypes.c_size_t),
                    ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                    ("PagefileUsage", ctypes.c_size_t),
                    ("PeakPagefileUsage", ctypes.c_size_t),
                ]

            kernel32 = ctypes.windll.kernel32
            # HANDLE is pointer-sized; without an explicit restype ctypes would
            # truncate the current-process pseudo-handle on 64-bit Windows and
            # every call would fail.
            kernel32.GetCurrentProcess.restype = wintypes.HANDLE
            handle = kernel32.GetCurrentProcess()

            counters = _Counters()
            counters.cb = ctypes.sizeof(_Counters)

            # Modern Windows forwards this from kernel32; older builds only
            # export it from psapi.dll.
            for dll, symbol in ((kernel32, "K32GetProcessMemoryInfo"),
                                (ctypes.windll.psapi, "GetProcessMemoryInfo")):
                try:
                    fn = getattr(dll, symbol)
                except (AttributeError, OSError):
                    continue
                fn.argtypes = [wintypes.HANDLE, ctypes.POINTER(_Counters),
                               wintypes.DWORD]
                fn.restype = wintypes.BOOL
                if fn(handle, ctypes.byref(counters), counters.cb):
                    # PeakPagefileUsage is the peak private commit charge: it
                    # excludes the mapped pages of the cube, which is exactly the
                    # separation the memory claim needs.
                    return (int(counters.PeakPagefileUsage),
                            int(counters.PeakWorkingSetSize))
        except Exception:
            return (None, None)
        return (None, None)

    try:
        import resource
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        # Linux reports kilobytes, macOS reports bytes.
        working_set = int(peak if sys.platform == "darwin" else peak * 1024)
        # POSIX offers no cheap private-commit equivalent here.
        return (None, working_set)
    except Exception:
        return (None, None)


def _megabytes(value: int | None) -> str:
    return f"{value / (1024 ** 2):.1f}" if value is not None else ""


@contextmanager
def stage_timer(stage: str, out_dir: Path, scene: str = ""):
    """Time a stage and append its wall time and peak memory to `perf.csv`."""
    start = time.perf_counter()
    try:
        yield
    finally:
        elapsed = time.perf_counter() - start
        private, working_set = peak_memory_bytes()
        path = Path(out_dir) / "perf.csv"
        path.parent.mkdir(parents=True, exist_ok=True)
        new = not path.exists()
        with open(path, "a", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh)
            if new:
                writer.writerow(["stage", "scene", "seconds",
                                 "peak_private_mb", "peak_working_set_mb"])
            writer.writerow([stage, scene, f"{elapsed:.2f}",
                             _megabytes(private), _megabytes(working_set)])
        print(f"[perf] {stage}: {elapsed:.1f} s, "
              f"peak private {_megabytes(private) or 'n/a'} MB "
              f"(working set {_megabytes(working_set) or 'n/a'} MB)")
