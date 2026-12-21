"""Pack the original Noderer et al. Table S2 in A,C,G,U order for offline lookup."""

import hashlib
import sys
from itertools import product
from pathlib import Path

SOURCE_SHA256 = "8454e92fab485327af1d53a7bbbe6d088ae00197f001987e58cfea58114e2d9a"


def pack_table(source: Path) -> bytes:
    """Validate the original supplement and encode its integer triples losslessly."""
    raw = source.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SOURCE_SHA256:
        raise ValueError("Expected the unmodified Noderer 2014 Supplementary Table S2")
    rows = {}
    for line in raw.decode("ascii").splitlines()[2:]:
        sequence, estimate, low, high = line.split()
        rows[sequence] = bytes([int(estimate), int(low), int(high)])
    if len(rows) != 4**8:
        raise ValueError("Expected one row per AUG context")
    ordered = ("".join(bases) for bases in product("ACGU", repeat=8))
    return b"".join(rows[s[:6] + "AUG" + s[6:]] for s in ordered)


if __name__ == "__main__":
    Path(sys.argv[2]).write_bytes(pack_table(Path(sys.argv[1])))
