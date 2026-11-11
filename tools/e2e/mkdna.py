"""Build a SnapGene .dna file, so tests that need one don't need the network.

The real-file check lives in tools/snapgene_check.py; this is only here to
give the browser tests something to open.
"""
import struct


def write(path, seq, circular=True, features="", notes="<Notes/>", primers=""):
    """Write the packets: a type byte, a big-endian length, then the body."""
    out = bytearray()

    def packet(kind, body):
        out.append(kind)
        out.extend(struct.pack(">I", len(body)))
        out.extend(body)

    packet(9, b"SnapGene" + struct.pack(">HHH", 1, 14, 16))
    # Bit 0 is circular, bit 1 double-stranded.
    packet(0, bytes([0x03 if circular else 0x02]) + seq.encode())
    if features:
        packet(10, features.encode())
    if primers:
        packet(5, primers.encode())
    packet(6, notes.encode())
    with open(path, "wb") as f:
        f.write(bytes(out))
    return path
