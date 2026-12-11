"""
Shared helpers for the polarization scripts.

Base codes used in every intermediate array: 0 = missing/N/gap, 1 = A,
2 = C, 3 = G, 4 = T. Lower-case (soft-masked) bases map to the same codes as
upper case, so repeat-masked sequence is never treated as missing.

Positions are 1-based everywhere (VCF convention); arrays indexed by
position use index pos - 1.
"""

import subprocess
import sys

import numpy as np

BASES = "NACGT"  # index = code
CODE_LUT = np.zeros(256, dtype=np.uint8)
for _code, _b in enumerate("ACGT", start=1):
    CODE_LUT[ord(_b)] = _code
    CODE_LUT[ord(_b.lower())] = _code
# complement in code space: A<->T, C<->G, 0 stays 0
COMPLEMENT = np.array([0, 4, 3, 2, 1], dtype=np.uint8)


def encode(seq_bytes):
    """bytes/str -> uint8 base codes (soft-masked bases kept)."""
    if isinstance(seq_bytes, str):
        seq_bytes = seq_bytes.encode()
    return CODE_LUT[np.frombuffer(seq_bytes, dtype=np.uint8)]


def base_code(b):
    """Single base letter (any case) -> code; anything else -> 0."""
    return int(CODE_LUT[ord(b[0])]) if len(b) == 1 else 0


def read_chrom(fasta, chrom, expected_length=None):
    """One chromosome of an indexed FASTA as uint8 base codes."""
    out = subprocess.run(
        ["samtools", "faidx", fasta, chrom], check=True, capture_output=True
    ).stdout
    nl = out.index(b"\n")
    seq = out[nl + 1 :].replace(b"\n", b"").replace(b"\r", b"")
    codes = encode(seq)
    if expected_length is not None and len(codes) != expected_length:
        sys.exit(f"ERROR: {chrom} has {len(codes)} bases, expected {expected_length}")
    return codes


def log(msg):
    print(msg, file=sys.stderr, flush=True)
