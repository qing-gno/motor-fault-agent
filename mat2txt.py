#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
mat2txt.py -- 把 CWRU 轴承数据集的 .mat (MATLAB v5) 转成"每行一个采样值"的 txt

只依赖 Python 标准库（struct + zlib），不需要 scipy / numpy。

用法:
    python mat2txt.py <mat目录> <输出目录>

说明:
    这是数据准备工具，只在导入数据时用一次。
    作品运行阶段（bearing_diag.exe）完全是纯 C，不依赖 Python。
"""

import os
import struct
import sys
import zlib

MI_INT8, MI_UINT8, MI_INT16, MI_UINT16 = 1, 2, 3, 4
MI_INT32, MI_UINT32, MI_SINGLE, MI_DOUBLE = 5, 6, 7, 9
MI_MATRIX, MI_COMPRESSED = 14, 15

FMT = {
    MI_INT8: ("b", 1), MI_UINT8: ("B", 1),
    MI_INT16: ("h", 2), MI_UINT16: ("H", 2),
    MI_INT32: ("i", 4), MI_UINT32: ("I", 4),
    MI_SINGLE: ("f", 4), MI_DOUBLE: ("d", 8),
}


def read_element(buf, off, endian):
    """读一个数据元素，返回 (类型, 载荷字节, 下一个元素偏移)"""
    w0 = struct.unpack_from(endian + "I", buf, off)[0]
    hi = w0 >> 16
    if hi != 0:
        # 短格式: 高 16 位是字节数，低 16 位是类型
        dtype = w0 & 0xFFFF
        nbytes = hi
        payload = buf[off + 4: off + 4 + nbytes]
        return dtype, payload, off + 8

    dtype = w0
    nbytes = struct.unpack_from(endian + "I", buf, off + 4)[0]
    payload = buf[off + 8: off + 8 + nbytes]
    nxt = off + 8 + nbytes
    if nxt % 8:
        nxt += 8 - (nxt % 8)
    return dtype, payload, nxt


def read_top_element(buf, off, endian):
    """读顶层元素，若为压缩元素则先解压"""
    dtype, payload, nxt = read_element(buf, off, endian)
    if dtype == MI_COMPRESSED:
        inner = zlib.decompress(payload)
        d2, p2, _ = read_element(inner, 0, endian)
        return d2, p2, nxt
    return dtype, payload, nxt


def parse_matrix(payload, endian):
    """解析 miMATRIX 载荷，返回 (变量名, 类别, 维度, 数据类型, 数据字节)"""
    off = 0

    _, flags, off = read_element(payload, off, endian)
    w1 = struct.unpack_from(endian + "I", flags, 0)[0]
    mxclass = w1 & 0xFF
    is_complex = bool(w1 & (1 << 12))

    _, dims_bytes, off = read_element(payload, off, endian)
    dims = struct.unpack(endian + "%di" % (len(dims_bytes) // 4), dims_bytes)

    _, name_bytes, off = read_element(payload, off, endian)
    name = name_bytes.decode("ascii", "replace").rstrip("\x00")

    dtype, data, off = read_element(payload, off, endian)

    return name, mxclass, dims, dtype, data, is_complex


def to_floats(dtype, data, endian):
    if dtype not in FMT:
        return None
    code, size = FMT[dtype]
    count = len(data) // size
    return struct.unpack(endian + "%d%s" % (count, code), data[:count * size])


def convert_file(path, out_dir):
    with open(path, "rb") as f:
        buf = f.read()

    if not buf.startswith(b"MATLAB 5.0"):
        print("[SKIP] %s: not a MATLAB v5 file" % os.path.basename(path))
        return

    endian = "<" if buf[126:128] == b"IM" else ">"
    off = 128
    base = os.path.splitext(os.path.basename(path))[0]
    written = 0

    while off < len(buf) - 8:
        dtype, payload, nxt = read_top_element(buf, off, endian)
        if dtype == MI_MATRIX:
            name, mxclass, dims, ddt, data, is_complex = parse_matrix(payload, endian)
            if is_complex:
                off = nxt
                continue
            if name.endswith("_DE_time") or name.endswith("_FE_time"):
                vals = to_floats(ddt, data, endian)
                if vals is None:
                    off = nxt
                    continue
                out_name = os.path.join(out_dir, "%s_%s.txt" % (base, name))
                with open(out_name, "w") as fo:
                    fo.write("%.6f\n" % 0.0)  # 占位，下面整块重写
                    fo.seek(0)
                    fo.truncate()
                    fo.write("\n".join("%.6f" % v for v in vals))
                    fo.write("\n")
                print("  %s -> %s  (%d samples, dims=%s)"
                      % (name, os.path.basename(out_name), len(vals), dims))
                written += 1
            elif name.upper().endswith("RPM"):
                vals = to_floats(ddt, data, endian)
                if vals:
                    print("  [rpm] %s = %s" % (name, vals[:4]))
        off = nxt

    if written == 0:
        print("[WARN] %s: no _DE_time / _FE_time variable found" % os.path.basename(path))


def main():
    if len(sys.argv) < 3:
        print("usage: python mat2txt.py <mat_dir> <out_dir>")
        return 1

    src_dir, out_dir = sys.argv[1], sys.argv[2]
    if not os.path.isdir(src_dir):
        print("[ERROR] not a directory: %s" % src_dir)
        return 1
    if not os.path.isdir(out_dir):
        os.makedirs(out_dir)

    files = sorted(f for f in os.listdir(src_dir) if f.lower().endswith(".mat"))
    if not files:
        print("[ERROR] no .mat files in %s" % src_dir)
        return 1

    print("found %d mat files in %s" % (len(files), src_dir))
    for fn in files:
        print("== %s" % fn)
        convert_file(os.path.join(src_dir, fn), out_dir)
    print("done. txt files in %s" % out_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
