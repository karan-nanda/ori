"""Build .ab1 trace files for the verification checks.

A browser check needs traces of a *known* construct with *known* faults in
them — a clean read, a point mutation, a dropped base, a trace from another
tube — and no such set exists to download. So they are written here, in the
format real instruments write, with quality scores shaped the way a real
trace is: noise for the first few dozen bases, good across the middle, and
running out at the end.

Validated by Biopython reading them back (`--check`), so a failure in a
browser check is a failure in Ori and not in this script.

    python mkab1.py --check
"""
import random
import struct
import sys

ENTRY = 28


def _entry(tag, number, kind, elem_size, count, data, offset):
    e = tag + struct.pack(">i", number) + struct.pack(">HH", kind, elem_size)
    e += struct.pack(">i", count) + struct.pack(">i", len(data))
    e += struct.pack(">i", offset) if offset is not None else data.ljust(4, b"\0")[:4]
    return e + struct.pack(">i", 0)


def write(path, bases, quality, sample):
    """Write one ABIF file: base calls, quality, and a sample name.

    The calls and scores go in twice, under .1 and .2, which is what a real
    instrument writes: .1 is what the basecaller said and .2 is what it
    became after editing. Ori reads .1 on purpose (the instrument's own
    answer, not somebody's opinion) and Biopython reads .2, so a file with
    only one of them could be read by exactly one of the two — and the
    cross-check would prove nothing.
    """
    name = bytes([len(sample)]) + sample.encode()
    order, channels, peaks = _peaks(bases)
    shorts = lambda v: b"".join(struct.pack(">h", x) for x in v)  # noqa: E731
    items = [
        (b"PBAS", 1, 2, 1, len(bases), bases),
        (b"PBAS", 2, 2, 1, len(bases), bases),
        (b"PCON", 1, 2, 1, len(quality), bytes(quality)),
        (b"PCON", 2, 2, 1, len(quality), bytes(quality)),
        # A pString's element count is its length in bytes, the leading
        # length byte included — not 1. Biopython refuses the file outright
        # when that is wrong, which is how this was found.
        (b"SMPL", 1, 18, 1, len(name), name),
        (b"RUND", 1, 10, 4, 1, struct.pack(">hBB", 2026, 11, 19)),
        (b"RUNT", 1, 11, 4, 1, bytes([9, 30, 15, 0])),
        # The picture under the calls. Ori decides nothing from it, but a
        # browser check cannot show that the peaks are drawn under the right
        # letters unless the file has peaks in it.
        (b"FWO_", 1, 2, 1, 4, order),
        (b"DATA", 9, 4, 2, len(channels[0]), shorts(channels[0])),
        (b"DATA", 10, 4, 2, len(channels[1]), shorts(channels[1])),
        (b"DATA", 11, 4, 2, len(channels[2]), shorts(channels[2])),
        (b"DATA", 12, 4, 2, len(channels[3]), shorts(channels[3])),
        (b"PLOC", 2, 4, 2, len(peaks), shorts(peaks)),
    ]
    # Header, then the data blocks, then the directory.
    out = bytearray(128)
    out[0:4] = b"ABIF"
    out[4:6] = struct.pack(">h", 101)
    offsets = []
    for *_, data in items:
        if len(data) <= 4:
            offsets.append(None)
        else:
            offsets.append(len(out))
            out += data
    dir_at = len(out)
    for (tag, num, kind, esize, count, data), off in zip(items, offsets):
        out += _entry(tag, num, kind, esize, count, data, off)
    # The entry describing the directory sits at byte 6, right after the
    # magic and the version.
    out[6 : 6 + ENTRY] = _entry(b"tdir", 1, 1023, ENTRY, len(items), b"", dir_at)[:ENTRY]
    with open(path, "wb") as f:
        f.write(bytes(out))
    return path


# How many samples each called base occupies. A real run is around a dozen.
PER_BASE = 12
# The dye order a 3730 writes; deliberately not alphabetical, so a reader
# that assumes an order draws the right peaks under the wrong letters.
ORDER = b"GATC"


def _peaks(bases):
    """Four channels with one peak per called base, on that base's channel."""
    n = len(bases) * PER_BASE
    channels = [[0] * n for _ in range(4)]
    peaks = []
    for i, b in enumerate(bases):
        at = i * PER_BASE + PER_BASE // 2
        peaks.append(at)
        ch = ORDER.index(b) if b in ORDER else 0
        for d, v in ((-3, 180), (-2, 520), (-1, 860), (0, 1100), (1, 860), (2, 520), (3, 180)):
            x = at + d
            if 0 <= x < n:
                channels[ch][x] = v
    return ORDER, channels, peaks


def trace_quality(n, rng=None):
    """Scores shaped like a real trace: noisy start, good middle, fading end."""
    rng = rng or random.Random(7)
    q = []
    for i in range(n):
        if i < 25:
            q.append(rng.randint(4, 14))
        elif i + 60 > n:
            q.append(rng.randint(5, 16))
        else:
            q.append(rng.randint(38, 55))
    return q


COMPLEMENT = bytes.maketrans(b"ACGTacgt", b"TGCAtgca")


def revcomp(s):
    return s.translate(COMPLEMENT)[::-1]


def read_from(seq, start, length, reverse=False):
    """A read of a circular template, as the instrument would give it."""
    n = len(seq)
    bases = bytes(seq[(start + i) % n] for i in range(length))
    return revcomp(bases) if reverse else bases


if __name__ == "__main__":
    if "--check" in sys.argv:
        from Bio import SeqIO

        seq = bytes(b"ACGT"[i * 7 % 4] for i in range(1200))
        b = read_from(seq, 10, 600)
        q = trace_quality(len(b))
        path = sys.argv[sys.argv.index("--check") + 1] if len(sys.argv) > sys.argv.index("--check") + 1 else "check.ab1"
        write(path, b, q, "check_sample")
        rec = SeqIO.read(path, "abi")
        assert str(rec.seq).encode() == b, "Biopython read different bases"
        assert list(rec.letter_annotations["phred_quality"]) == q, "Biopython read different quality"
        raw = rec.annotations["abif_raw"]
        assert raw["FWO_1"] == ORDER, f"base order {raw['FWO_1']!r}"
        assert len(raw["PLOC2"]) == len(b), "a peak per called base"
        # Every base must peak on its own channel, or the drawing would put
        # the right peaks under the wrong letters.
        for i, base in enumerate(b):
            ch = raw["DATA%d" % (9 + ORDER.index(base))]
            assert ch[raw["PLOC2"][i]] == 1100, f"base {i} ({base!r}) does not peak on its own channel"
        print(
            f"ok   Biopython reads {path}: {len(rec.seq)} bases, quality matches, "
            f"{len(raw['DATA9'])} samples, peaks on the right channels"
        )
