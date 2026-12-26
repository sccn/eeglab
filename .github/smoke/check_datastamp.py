#!/usr/bin/env python3
"""Cross-language verification of EEGLAB STUDY measure file datastamps (version 1).

Rebuilds dataset and option lines directly from the .set/.fdt fixtures in
.github/smoke/datastamp/ using only NumPy, SciPy, and h5py, and compares them
against the stamps written by MATLAB in both MAT v6 and MAT v7.3 (HDF5) files.
"""

from __future__ import annotations

import io
import math
import os
import posixpath
import urllib.parse
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import scipy.io
from scipy.io.matlab import MatlabOpaque


# ---------------------------------------------------------------------------
# Portable polynomial checksum (std_datasum)
# ---------------------------------------------------------------------------
def std_datasum(b: bytes) -> str:
    nbytes = len(b)
    if nbytes == 0:
        return "0-0-0"
    if nbytes % 2:
        b = b + b"\x00"
    w = np.frombuffer(b, dtype="<u2").astype(np.int64)
    L = 1024
    pad = (-len(w)) % L
    if pad:
        w_padded = np.concatenate([np.zeros(pad, dtype=np.int64), w])
    else:
        w_padded = w
    W = w_padded.reshape((-1, L))  # blocks of L words

    hashes = []
    for p, r in ((67108859, 31415926), (67108837, 27182818)):
        k = np.ones(L, dtype=np.int64)
        for j in range(L - 2, -1, -1):
            k[j] = (k[j + 1] * r) % p
        rL = int((k[0] * r) % p)
        h = 0
        for row in W:
            block_sum = int(np.dot(k, row) % p)
            h = (h * rL + block_sum) % p
        hashes.append(h)
    return f"{nbytes}-{hashes[0]}-{hashes[1]}"


def round_half_away(x: np.ndarray) -> np.ndarray:
    arr = np.asarray(x, dtype=np.float64)
    return np.sign(arr) * np.floor(np.abs(arr) + 0.5)


# ---------------------------------------------------------------------------
# Value encoding (Section 1)
# ---------------------------------------------------------------------------
def encode_text(s: str) -> str:
    return "'" + urllib.parse.quote(s.encode("utf-8"), safe="/")


def encode_num(x: float) -> str:
    v = float(x)
    if v == 0.0:
        v = 0.0
    return f"{v:.10g}".lower()


def encode_val(v: Any) -> str:
    if v is None:
        return ""
    if isinstance(v, str):
        return "" if len(v) == 0 else encode_text(v)
    if isinstance(v, (bool, np.bool_)):
        return "1" if bool(v) else "0"
    if isinstance(v, (int, float, np.integer, np.floating)):
        if isinstance(v, complex) or np.iscomplexobj(v):
            return "?"
        return encode_num(float(v))
    if isinstance(v, list):
        # Cell array
        if len(v) == 0:
            return ""
        return "{" + ";".join(encode_val(item) for item in v) + "}"
    if isinstance(v, dict):
        # Scalar struct
        if len(v) == 0:
            return "<>"
        keys = sorted(v.keys())
        return "<" + ";".join(f"{k}:{encode_val(v[k])}" for k in keys) + ">"
    if isinstance(v, tuple) and len(v) == 2 and v[0] == "struct_array":
        elems: list[dict[str, Any]] = v[1]
        if len(elems) == 0:
            return ""
        return "|".join(encode_val(el) for el in elems)
    if isinstance(v, np.ndarray):
        if v.dtype.kind in ("c",):
            return "?"
        if v.ndim > 2:
            return "?"
        if v.size == 0:
            return ""
        flat = v.ravel(order="F").astype(np.float64)
        body = ",".join(encode_num(x) for x in flat)
        if v.ndim == 2 and v.shape[0] > 1 and v.shape[1] > 1:
            return f"{v.shape[0]}x{v.shape[1]}:" + body
        return body
    return "?"


# ---------------------------------------------------------------------------
# Reading MAT v6 / v7.3 files
# ---------------------------------------------------------------------------
def is_hdf5(path: Path) -> bool:
    return bool(h5py.is_hdf5(path))  # MATLAB puts a 512-byte header first


def read_datastamp(path: Path) -> str:
    if is_hdf5(path):
        with h5py.File(path, "r") as f:
            arr = np.asarray(f["datastamp"]).ravel()
            return "".join(chr(int(c)) for c in arr)
    mat = scipy.io.loadmat(path, squeeze_me=False)
    raw = mat["datastamp"]
    if raw.size == 0:
        return ""
    return str(raw.ravel()[0])


UNKNOWN = object()  # encoded as '?'


def _decode_mcos_string(ref: np.ndarray, cells: list[np.ndarray]) -> Any:
    """Text of a MATLAB string scalar (UNKNOWN for a missing string or a string array).

    ref is the variable, of which element 5 is the object number. cells is the MCOS cell array
    that MATLAB adds to the file: its first cell tells which other cell holds the characters.
    """
    meta = cells[0].tobytes()

    def word(pos: int) -> int:
        return int.from_bytes(meta[pos : pos + 4], "little")

    prop = word(word(16) + 24 * int(ref.ravel(order="F")[4]) + 12)
    pos = word(12)
    for _ in range(prop):  # each entry: count, then name, flag and value of each property, padded to 8 bytes
        pos += 8 * ((4 + 12 * word(pos) + 7) // 8)
    data = cells[2 + word(pos + 12)].ravel(order="F")  # version, ndims, size, lengths, UTF-16 characters
    start = 2 + int(data[1])
    length = int(data[start]) if np.prod(data[2:start]) == 1 else -1
    if length < 0 or length == 2**64 - 1:
        return UNKNOWN
    return data[start + 1 :].tobytes()[: 2 * length].decode("utf-16-le")


def _h5_decode_item(f: h5py.File, obj: Any) -> Any:
    if isinstance(obj, h5py.Reference):
        if not obj:
            return None
        return _h5_decode_item(f, f[obj])
    if isinstance(obj, h5py.Group):
        keys = [k for k in obj.keys() if not k.startswith("#")]
        if not keys:
            return ("struct_array", [])
        first = obj[keys[0]]
        if isinstance(first, h5py.Dataset) and first.dtype == h5py.ref_dtype and "MATLAB_class" not in first.attrs:
            n = first.size
            if first.attrs.get("MATLAB_empty", 0):
                return ("struct_array", [])
            elems = []
            for idx in range(n):
                el = {}
                for k in keys:
                    refs = np.asarray(obj[k]).ravel(order="F")
                    el[k] = _h5_decode_item(f, refs[idx])
                elems.append(el)
            return ("struct_array", elems)
        el = {k: _h5_decode_item(f, obj[k]) for k in keys}
        return ("struct_array", [el])

    assert isinstance(obj, h5py.Dataset)
    mclass = obj.attrs.get("MATLAB_class", b"")
    if isinstance(mclass, bytes):
        mclass_str = mclass.decode("ascii", errors="ignore")
    else:
        mclass_str = str(mclass)
    is_empty = bool(obj.attrs.get("MATLAB_empty", 0))
    arr = np.asarray(obj)
    if mclass_str == "string":
        return _decode_mcos_string(arr, [np.asarray(f[r]) for r in np.asarray(f["#subsystem#/MCOS"]).ravel()])
    if is_empty:
        return "" if mclass_str == "char" else np.zeros((0,), dtype=np.float64)
    if mclass_str == "char":
        return "".join(chr(int(c)) for c in arr.ravel(order="F"))
    if mclass_str == "cell":
        refs = arr.ravel(order="F")
        return [_h5_decode_item(f, r) for r in refs]
    # HDF5 stores MATLAB arrays transposed (C order vs Fortran order)
    if arr.ndim >= 2:
        arr = np.transpose(arr)
    if mclass_str == "logical":
        return arr.astype(bool)
    return arr


def load_eeg_set(set_path: Path) -> dict[str, Any]:
    if is_hdf5(set_path):
        with h5py.File(set_path, "r") as f:
            root = f["EEG"] if "EEG" in f and isinstance(f["EEG"], h5py.Group) else f
            _, elems = _h5_decode_item(f, root)
            eeg = elems[0]
    else:
        mat = scipy.io.loadmat(set_path, struct_as_record=False, squeeze_me=False, uint16_codec="latin1")
        if "EEG" in mat:
            eeg = _scipy_struct_to_dict(mat["EEG"][0, 0])
        else:
            eeg = {k: _scipy_conv(v) for k, v in mat.items() if not k.startswith("__")}
        if "__function_workspace__" in mat:
            eeg = _replace_mat5_strings(eeg, mat["__function_workspace__"].tobytes())
    eeg["_set_path"] = set_path
    return eeg


def _replace_mat5_strings(v: Any, workspace: bytes) -> Any:
    """Replace the MATLAB strings of a MAT v6 or v7 file by their text."""
    if isinstance(v, MatlabOpaque):
        if v[0][-2] not in ("string", b"string"):  # the names of the fields depend on the SciPy version
            return UNKNOWN
        end = 16 + int.from_bytes(workspace[12:16], "little")  # the first variable, without the ones after it
        inner = scipy.io.loadmat(io.BytesIO(b" " * 124 + workspace[:4] + workspace[8:end]))
        cells = inner["__function_workspace__"]["MCOS"][0, 0][0][-1]
        return _decode_mcos_string(v[0][-1], list(cells.ravel(order="F")))
    if isinstance(v, dict):
        return {k: _replace_mat5_strings(x, workspace) for k, x in v.items()}
    if isinstance(v, list):
        return [_replace_mat5_strings(x, workspace) for x in v]
    if isinstance(v, tuple):
        return (v[0], [_replace_mat5_strings(x, workspace) for x in v[1]])
    return v


def _scipy_struct_to_dict(s: Any) -> dict[str, Any]:
    out = {}
    for name in s._fieldnames:
        out[name] = _scipy_conv(getattr(s, name))
    return out


def _scipy_conv(v: Any) -> Any:
    if isinstance(v, MatlabOpaque):
        return v
    if isinstance(v, scipy.io.matlab.mat_struct):
        return ("struct_array", [_scipy_struct_to_dict(v)])
    if isinstance(v, np.ndarray):
        if v.dtype.kind in ("U", "S"):
            if v.size == 0:
                return ""
            return "".join(str(x) for x in v.ravel())
        if v.dtype == object:
            if v.size == 0:
                return []
            flat = v.ravel(order="F")
            if all(isinstance(x, scipy.io.matlab.mat_struct) for x in flat):
                return ("struct_array", [_scipy_struct_to_dict(x) for x in flat])
            return [_scipy_conv(x) for x in flat]
        return v
    return v


def _scalar_float(v: Any, default: float = 0.0) -> float:
    if v is None or (isinstance(v, str) and v == ""):
        return default
    arr = np.asarray(v)
    if arr.size == 0:
        return default
    return float(arr.ravel()[0])


def _struct_list(v: Any) -> list[dict[str, Any]]:
    if isinstance(v, tuple) and len(v) == 2 and v[0] == "struct_array":
        return v[1]
    if isinstance(v, dict):
        return [v]
    return []


# ---------------------------------------------------------------------------
# Building datastamp in Python (Section 1)
# ---------------------------------------------------------------------------
def chanlocs_labels_sum(chanlocs: list[dict[str, Any]]) -> str:
    if not chanlocs or "labels" not in chanlocs[0]:
        return "0-0-0"
    joined = ",".join(encode_val(ch.get("labels", "")) for ch in chanlocs)
    return std_datasum(joined.encode("ascii"))


def chanlocs_locs_sum(chanlocs: list[dict[str, Any]]) -> str:
    if not chanlocs:
        return "0-0-0"
    n = len(chanlocs)
    M = np.zeros((n, 5), dtype=np.float64, order="F")
    for col, fname in enumerate(("X", "Y", "Z", "theta", "radius")):
        for row, ch in enumerate(chanlocs):
            raw = ch.get(fname, None)
            if raw is None or isinstance(raw, (str, list, dict, tuple)):
                continue
            arr = np.asarray(raw, dtype=np.float64)
            if arr.size == 1 and np.isfinite(arr.item()):
                M[row, col] = arr.item()
    L = round_half_away(1e4 * M).astype("<i4")
    return std_datasum(L.tobytes(order="F"))


def float32_sum(arr: np.ndarray) -> str:
    if arr.size == 0:
        return "0-0-0"
    f = np.asarray(arr, dtype=np.float32) + np.float32(0.0)
    flat = f.ravel(order="F")
    nan_mask = np.isnan(flat)
    u = flat.view(np.uint32).copy() if nan_mask.any() else flat.view(np.uint32)
    if nan_mask.any():
        u[nan_mask] = np.uint32(2143289344)
    return std_datasum(u.astype("<u4", copy=False).tobytes())


def load_eeg_data(eeg: dict[str, Any], nbchan: int, pnts: int, trials: int) -> tuple[np.ndarray, str]:
    set_path: Path = eeg["_set_path"]
    dat_name = ""
    raw_datfile = eeg.get("datfile", "")
    raw_data = eeg.get("data", None)
    if isinstance(raw_datfile, str) and raw_datfile:
        dat_name = Path(raw_datfile.replace("\\", "/")).name
    elif isinstance(raw_data, str) and raw_data and raw_data.lower() not in ("in set file", "eegdata"):
        dat_name = Path(raw_data.replace("\\", "/")).name

    F = pnts * trials
    if dat_name:
        dat_path = set_path.parent / dat_name
        raw = np.fromfile(dat_path, dtype="<f4")
        if dat_name.lower().endswith(".dat"):
            data = raw.reshape((F, nbchan), order="F").T
        else:
            data = raw.reshape((nbchan, F), order="F")
        return data, dat_name
    assert isinstance(raw_data, np.ndarray)
    return raw_data.reshape((nbchan, F), order="F"), ""


def relpath_posix(target: Path, base_dir: Path) -> str:
    t_abs = os.path.abspath(target).replace("\\", "/")
    b_abs = os.path.abspath(base_dir).replace("\\", "/")
    try:
        rel = os.path.relpath(t_abs, b_abs).replace("\\", "/")
    except ValueError:
        rel = t_abs
    return posixpath.normpath(rel)


def build_datastamp(
    measure_file: Path,
    eegs: list[dict[str, Any]],
    rows: list[str] | list[int],
    opts: dict[str, Any] | None = None,
    extra_opts: list[tuple[str, Any]] | None = None,
) -> str:
    opts = dict(opts or {})
    extra_opts = list(extra_opts or [])
    measure = measure_file.suffix.lstrip(".").lower()
    measure_dir = measure_file.parent

    if len(rows) == 0:
        rows_str = ""
    elif isinstance(rows[0], str):
        rows_str = ",".join(encode_val(r) for r in rows)
    else:
        rows_str = encode_val(np.asarray(rows, dtype=np.float64))

    lines = [
        "eeglab-datastamp=1",
        f"measure={measure}",
        f"rows={rows_str}",
        f"datasets={len(eegs)}",
    ]

    for idx, eeg in enumerate(eegs, 1):
        p = f"set{idx}."
        set_path: Path = eeg["_set_path"]
        nbchan = int(_scalar_float(eeg["nbchan"]))
        pnts = int(_scalar_float(eeg["pnts"]))
        trials = int(_scalar_float(eeg["trials"]))
        srate = _scalar_float(eeg["srate"])
        xmin = _scalar_float(eeg.get("xmin", 0.0))

        data_mat, dat_name = load_eeg_data(eeg, nbchan, pnts, trials)
        set_stat = set_path.stat()
        set_mtime = int(math.floor(set_stat.st_mtime))
        lines.append(f"{p}path={encode_text(relpath_posix(set_path, measure_dir))}")
        lines.append(f"{p}setfile={set_stat.st_size},{set_mtime}")
        if dat_name:
            dat_stat = (set_path.parent / dat_name).stat()
            dat_mtime = int(math.floor(dat_stat.st_mtime))
            lines.append(f"{p}datafile={encode_text(dat_name)},{dat_stat.st_size},{dat_mtime}")
        else:
            lines.append(f"{p}datafile=")

        dims_arr = np.array([nbchan, pnts, trials, srate, xmin], dtype=np.float64)
        lines.append(f"{p}dims={encode_val(dims_arr)}")

        chanlocs = _struct_list(eeg.get("chanlocs"))
        lines.append(f"{p}labels={chanlocs_labels_sum(chanlocs)}")
        lines.append(f"{p}locs={chanlocs_locs_sum(chanlocs)}")

        events = _struct_list(eeg.get("event"))
        if events:
            lats = np.array([_scalar_float(ev.get("latency", 0.0)) for ev in events], dtype=np.float64)
            lats = round_half_away(100.0 * lats)
            lats[lats == 0.0] = 0.0
            lat_sum = std_datasum(lats.astype("<f8").tobytes())
            types_joined = ",".join(encode_val(ev.get("type", None)) for ev in events)
            type_sum = std_datasum(types_joined.encode("ascii"))
            lines.append(f"{p}events={len(events)},{lat_sum},{type_sum}")
        else:
            lines.append(f"{p}events=0,0-0-0,0-0-0")

        icaw = eeg.get("icaweights")
        icas = eeg.get("icasphere")
        if isinstance(icaw, np.ndarray) and isinstance(icas, np.ndarray) and icaw.size > 0 and icas.size > 0:
            with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
                U = icaw.astype(np.float64) @ icas.astype(np.float64)
            mx = np.max(np.abs(U), axis=1, keepdims=True)
            mx[(mx == 0.0) | ~np.isfinite(mx)] = 1.0
            U = U / mx
            U[~np.isfinite(U)] = 0.0
            Q = 1e7 * np.hstack([U, np.log(mx)])
            sums = [std_datasum(round_half_away(Q + shift).astype("<i4").tobytes(order="F")) for shift in (0, 0.25)]
            lines.append(f"{p}ica={','.join(sums)}")
        else:
            lines.append(f"{p}ica=0-0-0,0-0-0")

        icachans = eeg.get("icachansind")
        if isinstance(icachans, np.ndarray) and icachans.size > 0:
            lines.append(f"{p}icachans={encode_val(icachans.ravel(order='F'))}")
        else:
            lines.append(f"{p}icachans=")

        if measure == "icatopo":
            chaninfo = (_struct_list(eeg.get("chaninfo")) or [{}])[0]
            nosedir = chaninfo.get("nosedir", "+X")
            settings = [
                nosedir.lower() if isinstance(nosedir, str) else nosedir,
                chaninfo.get("shrink"),
                chaninfo.get("topoplot"),
            ]
            lines.append(f"{p}topoplot={encode_val(settings)}")

        rej_structs = _struct_list(eeg.get("reject"))
        gcomp = rej_structs[0].get("gcompreject") if rej_structs else None
        if isinstance(gcomp, np.ndarray) and gcomp.size > 0:
            rej_idx = np.flatnonzero(gcomp.ravel(order="F") != 0) + 1
            lines.append(f"{p}rejected={encode_val(rej_idx) if rej_idx.size > 0 else ''}")
        else:
            lines.append(f"{p}rejected=")

        F = pnts * trials
        if F > 0 and nbchan > 0:
            denom = max(1, 262144 // nbchan)
            s = int(math.ceil(F / denom))
            if pnts > 1:
                while math.gcd(s, pnts) != 1:
                    s += 1
            sample_mat = data_mat[:, 0:F:s]
            lines.append(f"{p}sample={float32_sum(sample_mat)}")
            lines.append(f"{p}data={float32_sum(data_mat)}")
        else:
            lines.append(f"{p}sample=0-0-0")
            lines.append(f"{p}data=0-0-0")

    if measure != "icatopo":
        is_comp = measure.startswith("ica")
        kv: dict[str, str] = {}

        interp_locs = _struct_list(opts.get("interp"))
        if is_comp or not interp_locs:
            kv["interp"] = ""
        else:
            parts = [encode_val(ch.get("labels", "")) for ch in interp_locs]
            parts.append(chanlocs_locs_sum(interp_locs))
            kv["interp"] = ",".join(parts)

        # empty when the option is not given, "{}" when it is given with nothing to remove
        rmcomps = opts.get("rmcomps", [])
        kv["rmcomps"] = "" if is_comp or not rmcomps else encode_val(list(rmcomps))

        default_st = "on" if measure in ("daterpim", "icaerpim") else "off"
        kv["savetrials"] = encode_val(str(opts.get("savetrials", default_st)).lower())

        tinds = opts.get("trialindices", [])
        if not tinds:
            kv["trialindices"] = ""
        else:
            all_def = True
            for d, c in enumerate(tinds[: len(eegs)]):
                ntri = int(_scalar_float(eegs[d]["trials"]))
                arr = np.asarray(c).ravel() if c is not None else np.zeros((0,))
                if arr.size > 0 and not np.array_equal(arr, np.arange(1, ntri + 1)):
                    all_def = False
                    break
            kv["trialindices"] = "" if all_def else encode_val(list(tinds[: len(eegs)]))

        if measure in ("daterp", "icaerp"):
            kv["rmbase"] = encode_val(opts.get("rmbase", None))
            allow_extra = False
        elif measure in ("datspec", "icaspec"):
            specmode = str(opts.get("specmode", "psd")).lower()
            logtrials = str(opts.get("logtrials", "notset")).lower()
            if logtrials == "notset":
                logtrials = "on" if specmode == "fft" else "off"
            kv["burgorder"] = encode_val(opts.get("burgorder", 20))
            kv["continuous"] = encode_val(str(opts.get("continuous", "off")).lower())
            kv["epochlim"] = encode_val(np.asarray(opts.get("epochlim", [0, 1]), dtype=np.float64))
            kv["epochrecur"] = encode_val(opts.get("epochrecur", 0.5))
            kv["ft_freqanalysis_opt"] = encode_val(opts.get("ft_freqanalysis_opt", []))
            kv["ft_method"] = encode_val(str(opts.get("ft_method", "mtmfft")).lower())
            kv["ft_output"] = encode_val(str(opts.get("ft_output", "pow")).lower())
            kv["logtrials"] = encode_val(logtrials)
            kv["nfft"] = encode_val(opts.get("nfft", None))
            kv["nw"] = encode_val(opts.get("nw", 4))
            kv["output"] = encode_val(str(opts.get("output", "power")).lower())
            kv["specmode"] = encode_val(specmode)
            kv["timerange"] = encode_val(opts.get("timerange", None))
            allow_extra = True
        elif measure in ("dattimef", "icatimef"):
            srate0 = _scalar_float(eegs[0]["srate"])
            xmin0 = _scalar_float(eegs[0]["xmin"])
            xmax0 = _scalar_float(eegs[0]["xmax"])
            kv["alpha"] = encode_val(opts.get("alpha", float("nan")))
            kv["baseline"] = encode_val(opts.get("baseline", 0))
            kv["cycles"] = encode_val(np.asarray(opts.get("cycles", [3, 0.5]), dtype=np.float64))
            kv["freqs"] = encode_val(np.asarray(opts.get("freqs", [0, srate0 / 2.0]), dtype=np.float64))
            kv["freqscale"] = encode_val(str(opts.get("freqscale", "log")).lower())
            kv["padratio"] = encode_val(opts.get("padratio", 1))
            kv["timelimits"] = encode_val(
                np.asarray(opts.get("timelimits", [xmin0 * 1000.0, xmax0 * 1000.0]), dtype=np.float64)
            )
            allow_extra = True
        elif measure in ("daterpim", "icaerpim"):
            kv["concatenate"] = encode_val(str(opts.get("concatenate", "on")).lower())
            kv["erpimageopt"] = encode_val(opts.get("erpimageopt", []))
            kv["nlines"] = encode_val(opts.get("nlines", 10))
            kv["smoothing"] = encode_val(opts.get("smoothing", 10))
            kv["sortfield"] = encode_val(opts.get("sortfield", "latency"))
            kv["sorttype"] = encode_val(opts.get("sorttype", ""))
            kv["sortwin"] = encode_val(opts.get("sortwin", None))
            allow_extra = True
        else:
            allow_extra = False

        for name in sorted(kv.keys()):
            lines.append(f"opt.{name}={kv[name]}")

        if allow_extra and extra_opts:
            skip = {"plot", "plotersp", "plotitc", "plotphase", "verbose", "title"}
            xmap: dict[str, str] = {}
            for k, val in extra_opts:
                kl = k.lower()
                if kl not in skip:
                    xmap[kl] = encode_val(val)
            for kl in sorted(xmap.keys()):
                lines.append(f"opt.x.{kl}={xmap[kl]}")

    return "\n".join(lines) + "\n"


def same_stamp(stamp1: str, stamp2: str) -> bool:
    """Same lines, except the file dates. The ICA lines agree when one of their two sums does."""
    lines1, lines2 = strip_file_dates(stamp1), strip_file_dates(stamp2)
    if len(lines1) != len(lines2):
        return False
    for line1, line2 in zip(lines1, lines2):
        (key1, _, val1), (key2, _, val2) = line1.partition("="), line2.partition("=")
        if key1 != key2:
            return False
        if key1.startswith("set") and key1.endswith(".ica"):
            if not any(a == b for a, b in zip(val1.split(","), val2.split(","))):
                return False
        elif val1 != val2:
            return False
    return True


def strip_file_dates(stamp: str) -> list[str]:
    """Compare every line except the file date in setfile and datafile (Git changes mtimes)."""
    out = []
    for line in stamp.splitlines():
        key, sep, val = line.partition("=")
        assert sep == "=", f"Malformed stamp line: {line!r}"
        if key.endswith(".setfile") and val:
            parts = val.split(",")
            assert len(parts) == 2
            out.append(f"{key}={parts[0]},<DATE>")
        elif key.endswith(".datafile") and val:
            parts = val.split(",")
            assert len(parts) == 3
            out.append(f"{key}={parts[0]},{parts[1]},<DATE>")
        else:
            out.append(line)
    return out


def verify_test_vectors(repo_root: Path) -> None:
    assert std_datasum(b"") == "0-0-0"
    assert std_datasum(b"abc") == "3-63757658-22025192"
    vec = (np.arange(5000, dtype=np.float32) / np.float32(7)).astype("<f4")
    assert std_datasum(vec.tobytes()) == "20000-35913868-55900857"

    sample_set = repo_root / "sample_data" / "eeglab_data_epochs_ica.set"
    eeg_ep = load_eeg_set(sample_set)
    stamp = build_datastamp(sample_set.parent / "S01.daterp", [eeg_ep], ["Fz", "Cz"])
    assert "\nset1.ica=4224-11828229-12931907,4224-13625943-58637786\n" in stamp


def verify_fixtures(fixture_dir: Path) -> None:
    set1 = fixture_dir / "S01.set"  # one-file .set (data inside), accented channel label, NaN sample
    set2 = fixture_dir / "S02.set"    # two-file .set + S02.fdt, NaN sample, rejected comp
    fdt2 = fixture_dir / "S02.fdt"
    assert set1.is_file(), f"Missing fixture {set1}"
    assert set2.is_file() and fdt2.is_file(), f"Missing fixture {set2} or {fdt2}"

    eeg1 = load_eeg_set(set1)
    eeg2 = load_eeg_set(set2)
    chan_rows = [ch["labels"] for ch in _struct_list(eeg1["chanlocs"])]
    assert any("é" in lbl for lbl in chan_rows), "Expected accented channel label in fixture"
    d1, dat1 = load_eeg_data(eeg1, int(_scalar_float(eeg1["nbchan"])), int(_scalar_float(eeg1["pnts"])), int(_scalar_float(eeg1["trials"])))
    d2, dat2 = load_eeg_data(eeg2, int(_scalar_float(eeg2["nbchan"])), int(_scalar_float(eeg2["pnts"])), int(_scalar_float(eeg2["trials"])))
    assert dat1 == "" and np.isnan(d1).any(), "Expected in-set data with NaN in S01.set"
    assert dat2 == "S02.fdt" and np.isnan(d2).any(), "Expected .fdt data with NaN in S02.set"

    erp_opts = {
        "interp": eeg1["chanlocs"],
        "rmbase": np.array([-100.0, 0.0]),
        "rmcomps": [np.zeros((0,)), np.array([2.0])],
        "savetrials": "on",
    }

    # Check both MAT v6 (SciPy) and MAT v7.3 (h5py) stamped ERP files
    for fname, expect_h5 in (("sub_v6.daterp", False), ("sub_v73.daterp", True)):
        mpath = fixture_dir / fname
        assert is_hdf5(mpath) == expect_h5, f"Unexpected MAT version for {mpath}"
        matlab_stamp = read_datastamp(mpath)
        python_stamp = build_datastamp(mpath, [eeg1, eeg2], chan_rows, erp_opts)
        assert same_stamp(python_stamp, matlab_stamp), (
            f"Mismatch on {fname}:\nPYTHON:\n{python_stamp}\nMATLAB:\n{matlab_stamp}"
        )

    # Check MAT v6 spectrum stamp with nested struct/cell option and pass-through option
    spec_path = fixture_dir / "sub_v6.datspec"
    assert not is_hdf5(spec_path)
    spec_opts = {
        "rmcomps": [np.zeros((0,))],
        "specmode": "fft",
        "savetrials": "on",
        "ft_freqanalysis_opt": ["fooof", {"power_line": "60"}],
    }
    py_spec = build_datastamp(spec_path, [eeg1], chan_rows, spec_opts, extra_opts=[("winsize", 8)])
    mat_spec = read_datastamp(spec_path)
    assert same_stamp(py_spec, mat_spec), (
        f"Mismatch on sub_v6.datspec:\nPYTHON:\n{py_spec}\nMATLAB:\n{mat_spec}"
    )

    # Check MAT v7.3 component topography stamp
    topo_path = fixture_dir / "S02.icatopo"
    assert is_hdf5(topo_path)
    py_topo = build_datastamp(topo_path, [eeg2], [1, 2, 3])
    assert "\nset1.topoplot={'%2Bx;;{'plotchans;1,2,3;'gridscale;40}}\n" in py_topo
    mat_topo = read_datastamp(topo_path)
    assert same_stamp(py_topo, mat_topo), (
        f"Mismatch on S02.icatopo:\nPYTHON:\n{py_topo}\nMATLAB:\n{mat_topo}"
    )

    # Settings given as MATLAB strings: "+X" and "on" are written as '+x' and 'on'
    for name, expect_h5 in (("S03", False), ("S04", True)):
        assert is_hdf5(fixture_dir / f"{name}.set") == expect_h5
        eeg = load_eeg_set(fixture_dir / f"{name}.set")
        assert _struct_list(eeg["chaninfo"])[0]["nosedir"] == "+X"
        py_text = build_datastamp(fixture_dir / f"{name}.icatopo", [eeg], [1])
        assert "\nset1.topoplot={'%2Bx;;{'conv;'on;'gridscale;32}}\n" in py_text
        mat_text = read_datastamp(fixture_dir / f"{name}.icatopo")
        assert same_stamp(py_text, mat_text), (
            f"Mismatch on {name}.icatopo:\nPYTHON:\n{py_text}\nMATLAB:\n{mat_text}"
        )


def main() -> None:
    smoke_dir = Path(__file__).resolve().parent
    repo_root = smoke_dir.parent.parent
    verify_test_vectors(repo_root)
    verify_fixtures(smoke_dir / "datastamp")
    print("check_datastamp.py: all MATLAB v6/v7.3 and Python datastamp checks passed.")


if __name__ == "__main__":
    main()
