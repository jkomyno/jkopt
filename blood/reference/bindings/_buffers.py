"""Marshalling for the generated reference binding."""

import ctypes as ct
from pathlib import Path
import sys

_lib = ct.CDLL(str(Path(__file__).with_name(
    "libreference.dylib" if sys.platform == "darwin" else "libreference.so")))
_lib.blood_thread_leave.restype = None
_lib.blood_cdylib_last_trap.restype = ct.c_int32


def bind(symbol, result, kinds):
    if result != "i64" or kinds != ["u8", "u64", "out_u8"]:
        raise TypeError("incompatible reference ABI")
    fn = getattr(_lib, symbol)
    fn.argtypes = [ct.c_char_p, ct.c_size_t, ct.POINTER(ct.c_uint64), ct.c_size_t,
                   ct.c_void_p, ct.c_size_t]
    fn.restype = ct.c_int64

    def call(data, config, output):
        if not isinstance(data, bytes) or type(output) is not bytearray:
            raise TypeError("expected bytes input and bytearray output")
        values = tuple(config)
        if any(type(x) is not int or not 0 <= x < (1 << 64) for x in values):
            raise ValueError("config must contain unsigned 64-bit integers")
        args = (ct.c_uint64 * len(values))(*values)
        dest = (ct.c_ubyte * len(output)).from_buffer(output)
        try:
            n = fn(data, len(data), args, len(args), dest, len(dest))
            if _lib.blood_cdylib_last_trap():
                raise RuntimeError("Blood reference solver trapped")
            return n
        finally:
            _lib.blood_thread_leave()

    return call
