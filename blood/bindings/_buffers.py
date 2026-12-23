"""Borrow contiguous NumPy buffers for a single call to a Blood export."""

import ctypes as ct
import sys
import threading
import weakref
from pathlib import Path

import numpy as np

_SUFFIX = {"darwin": "dylib", "win32": "dll"}.get(sys.platform, "so")
_lib = ct.CDLL(str(Path(__file__).with_name(f"libjkopt.{_SUFFIX}")))
_TYPES = {"u8": np.uint8, "f64": np.float64, "u64": np.uint64}
_lib.blood_last_trap_msg.restype = ct.c_char_p
_lib.blood_thread_leave.restype = None


_lib.jkopt_session_new.argtypes = [ct.POINTER(ct.c_void_p)]
_lib.jkopt_solver_free.argtypes = [ct.c_void_p]
_lib.jkopt_solver_free.restype = None
_lib.jkopt_simplex_reuses.argtypes = [ct.c_void_p]
_lib.jkopt_simplex_reuses.restype = ct.c_uint64
_lib.jkopt_direct_factorizations.argtypes = [ct.c_void_p]
_lib.jkopt_direct_factorizations.restype = ct.c_uint64


class SolverCache:
    """Own a Blood factor until the last Python reference goes away."""

    def __init__(self):
        handle = ct.c_void_p()
        if _lib.jkopt_session_new(ct.byref(handle)) or not handle.value:
            raise RuntimeError("could not create solver session")
        self._lock = threading.Lock()
        self._handle = handle
        weakref.finalize(self, _lib.jkopt_solver_free, handle)

    def __copy__(self):
        # Only the original owner has a finalizer for the native allocation.
        return self

    @property
    def reuses(self):
        with self._lock:
            return _lib.jkopt_simplex_reuses(self._handle)

    @property
    def factorizations(self):
        with self._lock:
            return _lib.jkopt_direct_factorizations(self._handle)


def bind(symbol, result, kinds):
    fn = getattr(_lib, symbol)
    single = {"scalar": [ct.c_double], "session": [ct.c_void_p]}
    fn.argtypes = [
        t for arg in kinds for t in single.get(arg, (ct.c_void_p, ct.c_size_t))
    ]
    fn.restype = ct.c_int64 if result == "i64" else ct.c_int32
    return lambda *buffers: _call(fn, kinds, buffers)


def _call(fn, kinds, buffers):
    # ctypes releases the GIL. Keep each buffer alive and check the exact
    # element type from Blood's generated signature before borrowing memory.
    args = []
    for buf, kind in zip(buffers, kinds, strict=True):
        if kind == "session":
            if not isinstance(buf, SolverCache):
                raise ValueError("expected a solver session")
            args.append(buf._handle)
            continue
        if kind == "scalar":
            args.append(float(buf))
            continue
        dtype = np.dtype(_TYPES[kind.removeprefix("out_")])
        if (
            buf.dtype != dtype
            or buf.ndim != 1
            or not buf.flags.c_contiguous
            or not buf.flags.aligned
            or buf.nbytes != buf.size * dtype.itemsize
            or (kind.startswith("out_") and not buf.flags.writeable)
        ):
            raise ValueError(f"expected a contiguous aligned {dtype} vector")
        args.extend((buf.ctypes.data, buf.size))
    try:
        if kinds[0] == "session":
            with buffers[0]._lock:
                result = fn(*args)
        else:
            result = fn(*args)
        if _lib.blood_cdylib_last_trap():
            raise RuntimeError(_lib.blood_last_trap_msg() or b"Blood runtime error")
        return result
    finally:
        _lib.blood_thread_leave()
