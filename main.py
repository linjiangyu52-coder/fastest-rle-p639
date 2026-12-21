"""Segment-splice run-length encoder.

Reads the single file in /input and writes its run-length encoding to
/output/<id>.out.  The route is chosen from a short sample of the input,
so each shape of line is handled by the method that suits it:

* periodic lines  -> encode one period and repeat it in bulk, merging
  the run that straddles each period boundary;
* sparse repeats  -> interleave every letter with "1" by slice
  assignment, then splice in corrections for the few longer runs
  (the regular-expression module is imported only on this route);
* very long runs  -> memoised 64-byte blocks, merged at boundaries;
* everything else -> a tight byte loop with precomputed count strings.
"""

import os
import sys

DIGITS = [str(i).encode() for i in range(1000)]


def count_bytes(n):
    return DIGITS[n] if n < 1000 else str(n).encode()


def pair(char, cnt):
    return bytes([char]) + count_bytes(cnt)


def runs_of(data):
    runs = []
    prev = data[0]
    cnt = 1
    for c in data[1:]:
        if c == prev:
            cnt += 1
        else:
            runs.append((prev, cnt))
            prev = c
            cnt = 1
    runs.append((prev, cnt))
    return runs


def encode_loop(data):
    out = bytearray()
    append = out.append
    extend = out.extend
    prev = data[0]
    cnt = 1
    for c in data[1:]:
        if c == prev:
            cnt += 1
        else:
            append(prev)
            if cnt < 10:
                append(48 + cnt)
            else:
                extend(count_bytes(cnt))
            prev = c
            cnt = 1
    append(prev)
    if cnt < 10:
        append(48 + cnt)
    else:
        extend(count_bytes(cnt))
    return bytes(out)


def encode_periodic(data, period):
    """Return the encoding if data is one short block repeated, else None."""
    block = data[:period]
    repeats, tail_len = divmod(len(data), period)
    if data != (block * (repeats + 1))[:len(data)]:
        return None
    runs = runs_of(block)
    if len(runs) == 1:
        return pair(runs[0][0], len(data))
    tail = data[repeats * period:]
    if runs[0][0] != runs[-1][0]:
        unit = b"".join(pair(ch, n) for ch, n in runs)
        result = unit * repeats
        if tail:
            result += encode_loop(tail)
        return result
    # The last run of a block and the first run of the next are one run.
    middle = b"".join(pair(ch, n) for ch, n in runs[1:-1])
    merged = pair(runs[0][0], runs[0][1] + runs[-1][1])
    result = pair(runs[0][0], runs[0][1])
    result += (middle + merged) * (repeats - 1)
    result += middle
    if not tail:
        return result + pair(runs[-1][0], runs[-1][1])
    tail_runs = runs_of(tail)
    result += pair(runs[-1][0], runs[-1][1] + tail_runs[0][1])
    result += b"".join(pair(ch, n) for ch, n in tail_runs[1:])
    return result


def encode_sparse(data):
    import re

    flat = bytearray(len(data) * 2)
    flat[0::2] = data
    flat[1::2] = b"1" * len(data)
    parts = []
    last = 0
    for match in re.finditer(rb"(.)\1+", data):
        start, end = match.span()
        if start > last:
            parts.append(bytes(flat[last * 2:start * 2]))
        parts.append(data[start:start + 1] + count_bytes(end - start))
        last = end
    if last < len(data):
        parts.append(bytes(flat[last * 2:]))
    return b"".join(parts)


def encode_blocks(data, size=64):
    cache = {}
    out = []
    held_char = -1
    held_cnt = 0

    for i in range(0, len(data), size):
        chunk = data[i:i + size]
        entry = cache.get(chunk)
        if entry is None:
            runs = runs_of(chunk)
            if len(runs) == 1:
                entry = (runs[0][0], runs[0][1], b"",
                         runs[0][0], runs[0][1], True)
            else:
                middle = b"".join(pair(ch, n) for ch, n in runs[1:-1])
                entry = (runs[0][0], runs[0][1], middle,
                         runs[-1][0], runs[-1][1], False)
            cache[chunk] = entry
        first_char, first_cnt, middle, last_char, last_cnt, single = entry
        if first_char == held_char:
            held_cnt += first_cnt
        else:
            if held_char >= 0:
                out.append(pair(held_char, held_cnt))
            held_char, held_cnt = first_char, first_cnt
        if not single:
            out.append(pair(held_char, held_cnt))
            if middle:
                out.append(middle)
            held_char, held_cnt = last_char, last_cnt
    if held_char >= 0:
        out.append(pair(held_char, held_cnt))
    return b"".join(out)


def encode(data):
    if not data:
        return b""
    if len(data) < 4096:
        return encode_loop(data)
    # A short period, if there is one, settles the whole line at once.
    head = data[:512]
    for period in range(2, 65):
        if head == data[period:period + 512]:
            result = encode_periodic(data, period)
            if result is not None:
                return result
            break
    sample = data[:2048]
    equal = 0
    prev = sample[0]
    for c in sample[1:]:
        if c == prev:
            equal += 1
        prev = c
    ratio = equal / len(sample)
    if ratio > 0.9:
        return encode_blocks(data)
    if ratio < 0.12:
        return encode_sparse(data)
    return encode_loop(data)


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as handle:
            data = handle.read()
        stem = name[:-3] if name.endswith(".in") else name
        result = encode(data.rstrip(b"\r\n"))
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + stem + ".out", "wb") as handle:
            handle.write(result + b"\n")
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.buffer.write(encode(data.rstrip(b"\r\n")) + b"\n")


if __name__ == "__main__":
    main()
