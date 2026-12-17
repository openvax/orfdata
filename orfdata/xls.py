"""Pure-Python BIFF8 Excel (``.xls``) workbook reader using only the standard library.

Supports legacy OLE2 Compound Binary File Format (CFBF) workbooks written in
BIFF8 (Excel 97–2003), avoiding an external ``xlrd`` runtime dependency when
importing older supplementary spreadsheets.
"""

import struct
from pathlib import Path
from typing import Any

OLE2_MAGIC = b"\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1"
END_OF_CHAIN = 0xFFFFFFFE
FREE_SECTOR = 0xFFFFFFFF

REC_BOF = 0x0809
REC_EOF = 0x000A
REC_CONTINUE = 0x003C
REC_BOUNDSHEET = 0x0085
REC_SST = 0x00FC
REC_LABELSST = 0x00FD
REC_LABEL = 0x0204
REC_RSTRING = 0x00D6
REC_NUMBER = 0x0203
REC_RK = 0x027E
REC_MULRK = 0x00BD
REC_BOOLERR = 0x0205
REC_FORMULA = 0x0006
REC_STRING = 0x0207
REC_BLANK = 0x0201
REC_MULBLANK = 0x00BE

BIFF_ERROR_CODES = {
    0x00: "#NULL!",
    0x07: "#DIV/0!",
    0x0F: "#VALUE!",
    0x17: "#REF!",
    0x1D: "#NAME?",
    0x24: "#NUM!",
    0x2A: "#N/A",
}


def decode_rk_value(rk):
    """Decode a 32-bit BIFF8 RK packed numeric value into a Python float.

    Parameters
    ----------
    rk : int
        Unsigned 32-bit RK field from an ``RK`` or ``MULRK`` record.

    Returns
    -------
    float
        Decoded numeric value.
    """
    is_div100 = bool(rk & 0x01)
    is_int = bool(rk & 0x02)
    if is_int:
        signed = rk >> 2
        if rk & 0x80000000:
            signed -= 1 << 30
        val = float(signed)
    else:
        raw = struct.pack("<II", 0, rk & 0xFFFFFFFC)
        val = struct.unpack("<d", raw)[0]
    return val / 100.0 if is_div100 else val


def extract_ole2_workbook_stream(data):
    """Extract the ``Workbook`` (or ``Book``) stream from raw OLE2 CFBF bytes.

    Parameters
    ----------
    data : bytes
        Complete binary contents of a ``.xls`` file.

    Returns
    -------
    bytes
        Concatenated ``Workbook`` BIFF stream bytes.
    """
    if len(data) < 512 or data[:8] != OLE2_MAGIC:
        raise ValueError("Not a valid OLE2 .xls compound file")
    sector_shift, mini_shift = struct.unpack_from("<HH", data, 30)
    sector_size = 1 << sector_shift
    mini_size = 1 << mini_shift
    first_dir_sector = struct.unpack_from("<I", data, 48)[0]
    mini_cutoff = struct.unpack_from("<I", data, 56)[0]
    first_minifat_sector = struct.unpack_from("<I", data, 60)[0]
    num_minifat_sectors = struct.unpack_from("<I", data, 64)[0]
    first_difat_sector = struct.unpack_from("<I", data, 68)[0]
    num_difat_sectors = struct.unpack_from("<I", data, 72)[0]

    def sector_bytes(sec_id):
        offset = (sec_id + 1) * sector_size
        return data[offset : offset + sector_size]

    # Collect FAT sector IDs from header DIFAT (109 entries) plus any DIFAT chain
    fat_sectors = [
        sid for sid in struct.unpack_from("<109I", data, 76) if sid != FREE_SECTOR
    ]
    difat_sec = first_difat_sector
    for _ in range(num_difat_sectors):
        if difat_sec in (FREE_SECTOR, END_OF_CHAIN):
            break
        block = sector_bytes(difat_sec)
        count = sector_size // 4 - 1
        entries = struct.unpack_from(f"<{count}I", block, 0)
        fat_sectors.extend(sid for sid in entries if sid != FREE_SECTOR)
        difat_sec = struct.unpack_from("<I", block, count * 4)[0]

    fat = []
    entries_per_sector = sector_size // 4
    for sid in fat_sectors:
        fat.extend(struct.unpack_from(f"<{entries_per_sector}I", sector_bytes(sid), 0))

    def read_chain(start_sector, max_size=None):
        chunks = []
        seen = set()
        sec = start_sector
        while sec not in (END_OF_CHAIN, FREE_SECTOR):
            if sec in seen or sec >= len(fat):
                raise ValueError("Corrupted OLE2 FAT sector chain")
            seen.add(sec)
            chunks.append(sector_bytes(sec))
            sec = fat[sec]
        raw = b"".join(chunks)
        return raw if max_size is None else raw[:max_size]

    dir_raw = read_chain(first_dir_sector)
    entries = []
    for off in range(0, len(dir_raw), 128):
        entry = dir_raw[off : off + 128]
        if len(entry) < 128:
            break
        name_len = struct.unpack_from("<H", entry, 64)[0]
        obj_type = entry[66]
        if obj_type == 0 or name_len < 2:
            continue
        name = entry[: name_len - 2].decode("utf-16-le", errors="replace")
        start_sec = struct.unpack_from("<I", entry, 116)[0]
        stream_size = struct.unpack_from("<I", entry, 120)[0]
        entries.append((name, obj_type, start_sec, stream_size))

    root_entry = next((e for e in entries if e[1] == 5), None)
    target = next(
        (e for e in entries if e[1] == 2 and e[0].lower() in ("workbook", "book")),
        None,
    )
    if target is None:
        raise ValueError("OLE2 container does not contain a Workbook stream")
    _, _, start_sec, stream_size = target
    if stream_size >= mini_cutoff:
        return read_chain(start_sec, stream_size)

    if root_entry is None or num_minifat_sectors == 0:
        raise ValueError("OLE2 mini-stream required for Workbook but absent")
    mini_stream = read_chain(root_entry[2], root_entry[3])
    minifat_raw = read_chain(first_minifat_sector)
    minifat = struct.unpack(f"<{len(minifat_raw) // 4}I", minifat_raw)
    chunks = []
    seen = set()
    sec = start_sec
    while sec not in (END_OF_CHAIN, FREE_SECTOR):
        if sec in seen or sec >= len(minifat):
            raise ValueError("Corrupted OLE2 mini-FAT chain")
        seen.add(sec)
        pos = sec * mini_size
        chunks.append(mini_stream[pos : pos + mini_size])
        sec = minifat[sec]
    return b"".join(chunks)[:stream_size]


def iter_biff_records(stream, start_offset=0):
    """Yield ``(offset, opcode, payload)`` records from a BIFF8 workbook stream.

    Parameters
    ----------
    stream : bytes
        Raw BIFF8 stream bytes.
    start_offset : int, default 0
        Byte offset into ``stream`` where iteration begins.

    Yields
    ------
    tuple[int, int, bytes]
        ``(record_offset, opcode, payload_bytes)``.
    """
    pos = start_offset
    end = len(stream)
    while pos + 4 <= end:
        opcode, length = struct.unpack_from("<HH", stream, pos)
        payload_start = pos + 4
        payload_end = payload_start + length
        if payload_end > end:
            raise ValueError(f"Truncated BIFF8 record 0x{opcode:04x} at offset {pos}")
        yield pos, opcode, stream[payload_start:payload_end]
        pos = payload_end


def decode_short_unicode(buf, pos):
    """Decode a BIFF8 1-byte-length unicode string (used by ``BOUNDSHEET``)."""
    nchars = buf[pos]
    flags = buf[pos + 1]
    pos += 2
    if flags & 0x01:
        text = buf[pos : pos + 2 * nchars].decode("utf-16-le")
        return text, pos + 2 * nchars
    text = buf[pos : pos + nchars].decode("latin-1")
    return text, pos + nchars


def decode_long_unicode(buf, pos):
    """Decode a BIFF8 2-byte-length unicode string without CONTINUE spans."""
    nchars = struct.unpack_from("<H", buf, pos)[0]
    flags = buf[pos + 2]
    pos += 3
    rich_runs = 0
    ext_bytes = 0
    if flags & 0x08:
        rich_runs = struct.unpack_from("<H", buf, pos)[0]
        pos += 2
    if flags & 0x04:
        ext_bytes = struct.unpack_from("<I", buf, pos)[0]
        pos += 4
    if flags & 0x01:
        text = buf[pos : pos + 2 * nchars].decode("utf-16-le")
        pos += 2 * nchars
    else:
        text = buf[pos : pos + nchars].decode("latin-1")
        pos += nchars
    return text, pos + 4 * rich_runs + ext_bytes


def parse_sst_chunks(chunks):
    """Parse a BIFF8 ``SST`` record plus its trailing ``CONTINUE`` payloads.

    Parameters
    ----------
    chunks : sequence of bytes
        Payloads starting with the ``SST`` record followed by zero or more
        immediately contiguous ``CONTINUE`` record payloads.

    Returns
    -------
    list[str]
        Shared string table entries in index order.
    """
    chunk_idx = 0
    pos = 8  # skip total-count (4) and unique-count (4)
    unique_count = struct.unpack_from("<I", chunks[0], 4)[0]

    def read_raw(n):
        nonlocal chunk_idx, pos
        out = bytearray()
        while len(out) < n:
            cur = chunks[chunk_idx]
            avail = len(cur) - pos
            if avail == 0:
                chunk_idx += 1
                pos = 0
                cur = chunks[chunk_idx]
                avail = len(cur)
            take = min(n - len(out), avail)
            out.extend(cur[pos : pos + take])
            pos += take
        return bytes(out)

    def read_chars(nchars, is_utf16):
        nonlocal chunk_idx, pos
        parts = []
        remaining = nchars
        while remaining > 0:
            cur = chunks[chunk_idx]
            avail = len(cur) - pos
            if avail == 0:
                chunk_idx += 1
                pos = 0
                cur = chunks[chunk_idx]
                # A CONTINUE splitting character data starts with a 1-byte encoding flag
                is_utf16 = bool(cur[0] & 0x01)
                pos = 1
                avail = len(cur) - 1
            char_size = 2 if is_utf16 else 1
            take_chars = min(remaining, avail // char_size)
            byte_len = take_chars * char_size
            raw = cur[pos : pos + byte_len]
            parts.append(raw.decode("utf-16-le" if is_utf16 else "latin-1"))
            pos += byte_len
            remaining -= take_chars
        return "".join(parts)

    strings = []
    for _ in range(unique_count):
        nchars, flags = struct.unpack("<HB", read_raw(3))
        is_utf16 = bool(flags & 0x01)
        rich_runs = struct.unpack("<H", read_raw(2))[0] if (flags & 0x08) else 0
        ext_bytes = struct.unpack("<I", read_raw(4))[0] if (flags & 0x04) else 0
        strings.append(read_chars(nchars, is_utf16))
        skip = 4 * rich_runs + ext_bytes
        if skip:
            read_raw(skip)
    return strings


def parse_biff8_worksheet(stream, start_offset, sst):
    """Parse one BIFF8 worksheet substream into a dense list of row lists.

    Parameters
    ----------
    stream : bytes
        Full BIFF8 workbook stream.
    start_offset : int
        Byte offset of the worksheet ``BOF`` record from ``BOUNDSHEET``.
    sst : sequence of str
        Workbook shared string table.

    Returns
    -------
    list[list[Any]]
        Dense 2D row table (empty cells filled with ``""``).
    """
    cells: dict[tuple[int, int], Any] = {}
    max_row = -1
    max_col = -1
    pending_formula: tuple[int, int] | None = None
    depth = 0

    for _, opcode, payload in iter_biff_records(stream, start_offset):
        if opcode == REC_BOF:
            depth += 1
            continue
        if opcode == REC_EOF:
            depth -= 1
            if depth <= 0:
                break
            continue
        if depth != 1:
            continue

        if opcode == REC_STRING and pending_formula is not None:
            text, _ = decode_long_unicode(payload, 0)
            cells[pending_formula] = text
            pending_formula = None
            continue
        pending_formula = None

        if opcode == REC_LABELSST:
            row, col, _, sst_idx = struct.unpack_from("<HHHI", payload, 0)
            cells[(row, col)] = sst[sst_idx]
            max_row = max(max_row, row)
            max_col = max(max_col, col)
        elif opcode in (REC_LABEL, REC_RSTRING):
            row, col, _ = struct.unpack_from("<HHH", payload, 0)
            text, _ = decode_long_unicode(payload, 6)
            cells[(row, col)] = text
            max_row = max(max_row, row)
            max_col = max(max_col, col)
        elif opcode == REC_NUMBER:
            row, col, _, value = struct.unpack_from("<HHHd", payload, 0)
            cells[(row, col)] = value
            max_row = max(max_row, row)
            max_col = max(max_col, col)
        elif opcode == REC_RK:
            row, col, _, rk = struct.unpack_from("<HHHI", payload, 0)
            cells[(row, col)] = decode_rk_value(rk)
            max_row = max(max_row, row)
            max_col = max(max_col, col)
        elif opcode == REC_MULRK:
            row, first_col = struct.unpack_from("<HH", payload, 0)
            last_col = struct.unpack_from("<H", payload, len(payload) - 2)[0]
            pos = 4
            for col in range(first_col, last_col + 1):
                _, rk = struct.unpack_from("<HI", payload, pos)
                cells[(row, col)] = decode_rk_value(rk)
                pos += 6
            max_row = max(max_row, row)
            max_col = max(max_col, last_col)
        elif opcode == REC_BOOLERR:
            row, col, _, val, is_err = struct.unpack_from("<HHHBB", payload, 0)
            cells[(row, col)] = BIFF_ERROR_CODES.get(val, "#ERR") if is_err else bool(val)
            max_row = max(max_row, row)
            max_col = max(max_col, col)
        elif opcode == REC_FORMULA:
            row, col, _ = struct.unpack_from("<HHH", payload, 0)
            res = payload[6:14]
            if res[6] == 0xFF and res[7] == 0xFF:
                kind = res[0]
                if kind == 0:
                    pending_formula = (row, col)
                elif kind == 1:
                    cells[(row, col)] = bool(res[2])
                elif kind == 2:
                    cells[(row, col)] = BIFF_ERROR_CODES.get(res[2], "#ERR")
                else:
                    cells[(row, col)] = ""
            else:
                cells[(row, col)] = struct.unpack("<d", res)[0]
            max_row = max(max_row, row)
            max_col = max(max_col, col)
        elif opcode in (REC_BLANK, REC_MULBLANK):
            # Blank records carry cell formatting only, not values.
            continue

    if max_row < 0 or max_col < 0:
        return []
    rows = [[""] * (max_col + 1) for _ in range(max_row + 1)]
    for (r, c), value in cells.items():
        rows[r][c] = value
    return rows


def read_xls_sheets(path):
    """Read all worksheets from a BIFF8 ``.xls`` workbook into plain Python lists.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to a legacy BIFF8 Excel ``.xls`` file.

    Returns
    -------
    dict[str, list[list[Any]]]
        Ordered mapping from sheet name to dense list of row lists.
    """
    stream = extract_ole2_workbook_stream(Path(path).read_bytes())
    records = list(iter_biff_records(stream, 0))
    if not records or records[0][1] != REC_BOF:
        raise ValueError("BIFF8 stream missing initial BOF record")
    biff_version = struct.unpack_from("<H", records[0][2], 0)[0]
    if biff_version != 0x0600:
        raise ValueError(f"Unsupported Excel BIFF version 0x{biff_version:04x}; expected BIFF8 (0x0600)")

    sheets: list[tuple[str, int]] = []
    sst: list[str] = []
    idx = 0
    while idx < len(records):
        _, opcode, payload = records[idx]
        if opcode == REC_EOF:
            break
        if opcode == REC_BOUNDSHEET:
            sheet_offset = struct.unpack_from("<I", payload, 0)[0]
            name, _ = decode_short_unicode(payload, 6)
            sheets.append((name, sheet_offset))
        elif opcode == REC_SST:
            chunks = [payload]
            while idx + 1 < len(records) and records[idx + 1][1] == REC_CONTINUE:
                idx += 1
                chunks.append(records[idx][2])
            sst = parse_sst_chunks(chunks)
        idx += 1

    return {
        name: parse_biff8_worksheet(stream, sheet_offset, sst)
        for name, sheet_offset in sheets
    }
