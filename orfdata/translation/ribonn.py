"""Inference with the pinned RiboNN multitask weights from Zenodo 17258709.

The code uses PyTorch tensor operations on the published parameter arrays.
No external model code is imported. The separately licensed archive remains
local. See Zheng et al., doi:10.1038/s41587-025-02712-x.
"""

import csv
import hashlib
import io
import json
import zipfile
from importlib import import_module
from importlib.resources import files
from pathlib import Path

RIBONN_SHA256 = "2ce3bc1adb38ec6752c79147241a4fb2664e9804e806b3eab1287489a15d8b64"
RIBONN_URL = "https://zenodo.org/records/17258709/files/weights.zip"
RIBONN_SIZE = 207395960
MAX_LEADER = 1381
MAX_SUFFIX = 11937
MAX_TRANSCRIPT = 12288


def download_ribonn_weights(*, cache_root=None) -> Path:
    """Fetch the separately licensed archive through DataCache on explicit request.

    Parameters
    ----------
    cache_root : path-like, optional
        ORFdata cache root. Check Sanofi's model weights license before use.

    Returns
    -------
    pathlib.Path
        SHA-256 verified archive, kept separate from prediction releases.
    """
    from ..cache import fetch_pinned_file, get_data_dir

    return Path(fetch_pinned_file(
        RIBONN_URL, RIBONN_SHA256, RIBONN_SIZE, get_data_dir(cache_root) / "ribonn",
        download_options={"timeout": 120, "resume": True},
    ))


def ribonn_tissues(species: str) -> tuple[str, ...]:
    """Return native task names in checkpoint column order."""
    path = files("orfdata").joinpath("data", "translation", "ribonn_tissues.json")
    return tuple(json.loads(path.read_text())[species])


class RiboNN:
    """One native 50-member human or mouse ensemble, reusable across batches.

    Parameters
    ----------
    species : str
        Native checkpoint set, 'human' or 'mouse'.
    weights : path-like
        Unmodified weights.zip from Zenodo record 17258709.
    device : str
        PyTorch device on which to evaluate the ensemble.
    """

    def __init__(self, species: str, weights, *, device: str = "cpu"):
        if species not in ("human", "mouse"):
            raise ValueError("RiboNN has native checkpoints only for human and mouse")
        try:
            self.torch = import_module("torch")
        except ImportError as exc:
            raise ImportError("Live RiboNN inference requires pip install 'orfdata[ribonn]'") from exc
        self.species = species
        self.device = device
        self.depth = 10 if species == "human" else 8
        self.states = []
        with open(weights, "rb") as handle:
            if hashlib.file_digest(handle, "sha256").hexdigest() != RIBONN_SHA256:
                raise ValueError("RiboNN weights.zip SHA-256 mismatch")
            with zipfile.ZipFile(handle) as archive:
                runs = list(csv.DictReader(io.StringIO(archive.read(f"{species}/runs.csv").decode())))
                for fold in range(10):
                    group = [r for r in runs if int(r["params.test_fold"]) == fold]
                    best = sorted(group, key=lambda r: float(r["metrics.val_r2"]), reverse=True)[:5]
                    for run in best:
                        name = f"{species}/{run['run_id']}/state_dict.pth"
                        state = self.torch.load(io.BytesIO(archive.read(name)),
                                                map_location=device, weights_only=True)
                        self.states.append(state)

    def encode(self, transcripts):
        """Encode normalized (sequence, CDS start, exclusive end) tuples at the fixed CDS anchor."""
        import numpy as np

        lookup = np.full(256, -1, dtype=np.int8)
        lookup[list(b"ATCG")] = np.arange(4)
        x = np.zeros((len(transcripts), 5, MAX_LEADER + MAX_SUFFIX), dtype=np.float32)
        for row, (seq, start, end) in enumerate(transcripts):
            if (type(start) is not int or type(end) is not int
                    or not 0 < start < end <= len(seq) <= MAX_TRANSCRIPT
                    or start > MAX_LEADER or len(seq) - start > MAX_SUFFIX
                    or (end - start) % 3):
                raise ValueError("Invalid CDS boundaries or sequence outside RiboNN length limits")
            bases = lookup[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]
            if (bases < 0).any():
                raise ValueError("RiboNN requires unambiguous DNA")
            x[row, bases, MAX_LEADER - start + np.arange(len(seq))] = 1
            x[row, 4, MAX_LEADER:MAX_LEADER + end - start:3] = 1
        return self.torch.from_numpy(x).to(self.device)

    def forward(self, inputs, state):
        """Evaluate a single frozen checkpoint without training-time layers."""
        ops = self.torch.nn.functional
        x = ops.conv1d(inputs, state["initial_conv.conv.weight"])
        for i in range(self.depth):
            prefix = f"middle_convs.{i}."
            x = ops.layer_norm(x.transpose(1, 2), (64,), state[prefix + "layernorm.weight"],
                               state[prefix + "layernorm.bias"], eps=0.007)
            x = ops.conv1d(x.relu().transpose(1, 2), state[prefix + "conv.1.weight"],
                           state[prefix + "conv.1.bias"])
            x = ops.max_pool1d(x, 2)
        hidden = ops.linear(x.relu().flatten(1), state["head.3.weight"])
        hidden = ops.batch_norm(hidden.relu(), state["head.5.running_mean"],
                                state["head.5.running_var"], state["head.5.weight"],
                                state["head.5.bias"])
        return ops.linear(hidden, state["head.7.weight"], state["head.7.bias"])

    def predict(self, transcripts):
        """Return one ensemble mean per transcript and native cell type.

        Parameters
        ----------
        transcripts : sequence of tuples
            One bounded batch of (spliced DNA, CDS start, exclusive CDS end).

        Returns
        -------
        numpy.ndarray
            Rows in input order, columns in the order of `ribonn_tissues`.
        """
        with self.torch.inference_mode():
            inputs = self.encode(transcripts)
            scores = self.torch.stack([self.forward(inputs, state) for state in self.states])
            return scores.mean(dim=0).cpu().numpy()
