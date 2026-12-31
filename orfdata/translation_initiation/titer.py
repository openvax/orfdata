"""Optional local TITER translation initiation context scoring (#257).

Implements inference for TITER (Zhang et al., *Bioinformatics* 2017;
PMC5870772, upstream revision ``505e01a5b0cf27f7ebfafc16b4c510a63cfc0978``)
directly from the upstream Keras 2.1.4 HDF5 weight files using ``h5py`` and
NumPy, without TensorFlow, Keras, PyTorch, unpickling, or executing external
model code.

Design boundaries
-----------------
- **Optional and lazy**: importing this module loads neither ``h5py``, NumPy,
  nor any model weights. Normal Noderer usage never touches TITER assets.
- **No redistribution**: upstream ``zhangsaithu/titer@505e01a`` carries no
  explicit license. Weight files and Gao validation files are never bundled in
  ``orfdata``; callers supply a local directory (``weights_dir`` or
  ``ORFDATA_TITER_WEIGHTS_DIR``) or opt into checksum-verified downloads via
  :class:`~orfdata.SourceStore` (``download=True``).
- **Explicit units and missingness**: :func:`predict_titer_context` requires
  exactly 100 observed unambiguous bases on each side of the start triplet
  (203 nt total). Missing flanks, ambiguous bases, nonstandard translation
  tables, and unsupported codons remain explicitly unscored rather than
  returning zero. Sequence context scores (``titer_context_score``) are kept
  separate from codon priors and prior-weighted combined scores
  (``titer_prior_weighted_score``), and neither is converted into an in vivo
  translation probability.
"""

from __future__ import annotations

import io
import os
import pickletools
import struct
import zipfile
from collections import OrderedDict
from dataclasses import dataclass
from os import PathLike
from pathlib import Path
from typing import TYPE_CHECKING, Any, Mapping, Sequence

from ..cache import file_sha256
from ..source_store import SourceStore
from .scoring import SiteScore

if TYPE_CHECKING:
    import numpy as np

TITER_UPSTREAM_REPO = "https://github.com/zhangsaithu/titer"
TITER_UPSTREAM_REVISION = "505e01a5b0cf27f7ebfafc16b4c510a63cfc0978"
TITER_UPSTREAM_SHORT_REV = "505e01a"
TITER_RAW_BASE_URL = (
    f"https://raw.githubusercontent.com/zhangsaithu/titer/{TITER_UPSTREAM_REVISION}"
)
TITER_MODEL_COUNT = 32
TITER_FLANK_LENGTH = 100
TITER_WINDOW_LENGTH = 203
TITER_PROVENANCE = (
    f"Zhang et al. (2017) Bioinformatics 33(22):3548-3555 (PMC5870772); "
    f"zhangsaithu/titer@{TITER_UPSTREAM_SHORT_REV}"
)
TITER_UNLICENSED_NOTE = (
    "No explicit upstream license at zhangsaithu/titer@505e01a; "
    "user-supplied locally or fetched explicitly from upstream, never redistributed"
)
TITER_GAO_ACTIVE_CODONS: tuple[str, ...] = ("ATG", "CTG", "ACG", "GTG", "TTG")
TITER_WEIGHTS_ENV_VAR = "ORFDATA_TITER_WEIGHTS_DIR"


@dataclass(frozen=True, slots=True)
class TiterSourceAsset:
    """One checksum-pinned upstream TITER asset at revision ``505e01a``."""

    asset_id: str
    relpath: str
    url: str
    sha256: str
    size: int
    filename: str
    license: str = TITER_UNLICENSED_NOTE
    redistributable: bool = False


# Full verified (index, byte_size, sha256) table for all 32 upstream weights at 505e01a.
TITER_WEIGHT_DIGESTS: tuple[tuple[int, int, str], ...] = (
    (0, 5006904, "8f26cf78e89700a4df37cb8572cdeabad33941b970a2dc355b94b815de7ecadd"),
    (1, 5006936, "217ebc74ceca43f054d58917eaa0962bc0a5a32b3a75df2e60be6cc3a2511e49"),
    (2, 5006936, "f6f56de87dacf964d36fc82ca4bbd13322349fc685281d6113f72d146f28dfa9"),
    (3, 5006904, "0be624935a76c954adf6f92d99121c808612dd9b5aef374d1c9a98634ed4949e"),
    (4, 5006936, "a2cd390a6140e2151c62f4a5e491e0ec5d9fbe5a6b9152c06366a9d8917c9a0d"),
    (5, 5006936, "de26e755197755d2aca13d2281ba0731e23946659d3ad7383f98e0947719dc04"),
    (6, 5006936, "baedd25ff3aec2302cd91544b988c1f01f32131a1df49989314a2b4035980be8"),
    (7, 5006936, "0fd10e71d20a433e0bfc7cbc73158f44022374bcd9cad160f89f4be7eb4b30da"),
    (8, 5006936, "ee1b20d9344c2dbf593c53bab9fc45aad4b0e3df4ad22885c5e3d951b6170c76"),
    (9, 5006936, "0bda0620e283de998b8a024e86bdadcf7f5209fac9c32908b31371861f03b092"),
    (10, 5006936, "a9756ebae0f66667df49e34ca043902b5d9587687832c7f55134616f0bbf6388"),
    (11, 5006936, "4206aa350c4109b0ab8ecc03e84f70e8a8f72737caa07f5fb785ae71bdf7ed10"),
    (12, 5006952, "b25d5907eea24285f17f0fda4c53264c77ce10d30babe6a2f722c793a7a2d5a2"),
    (13, 5006968, "79de48a5ef490c25ea75800f9f0abace2e01621fb26f150697f52034ced11c50"),
    (14, 5006968, "ec283e1a5874d2d7a7c10b7ff51d5418cdfa50e48fb6649545e8b437d057f9a9"),
    (15, 5006968, "2fa293fedbc612f9369ae350c266dc8337cb78af91ba4ec9de465198b3b1ec3c"),
    (16, 5006968, "d88dbdf4f3f05d04afed37b85336c4185cec2fd6f53c1de13c789c6995b6db82"),
    (17, 5006968, "0f7c969955634899ed5691c56f1e1396d7841302a724bdefc694b192667cba7f"),
    (18, 5006968, "cef43e1969866d02b489c06eecda20e75553fca2b72861b00516d64051bc6785"),
    (19, 5006968, "1a9290fac22af52b2b92110a88b9f006d30bc510cab17de67817a15816254d4d"),
    (20, 5006968, "108dec09758cb8e72942e0ca67fe770898bde1e32f632747385d7641f7139275"),
    (21, 5006968, "25a06ef7577412e448abe24ca1f574728afa9414e9b9ea90d7c128d1520e72fe"),
    (22, 5006968, "97978e769ded37d3917c54e20ac5141a5b111490d6aadd9872d56fc4ebbd15b3"),
    (23, 5006968, "6036499dc8893e7e548a0e6f1afd0a38b1ddad5d42ae8898e93c4e0f5aeab88e"),
    (24, 5006968, "370a80862bafdbbe3d2f0823d97acc89e52db65a82b1a4bb4180658fc64ca55e"),
    (25, 5006968, "32cfa502c745603f3968d2f93d8e8960d5f25e3cfddbd211df953f125c2ec3c6"),
    (26, 5006968, "d034176676443cf6ff992c64483ae0b4b44477e7d295f0f555631b6ce1372590"),
    (27, 5006968, "e5a0eb28129a7e406696cc6be774764beb1f7ee11cbd7d7e16159452ae4630f8"),
    (28, 5006968, "ec7356e306ca83853e0dacbd051c4fdf091fdde191af46f05ff21fbb8390a999"),
    (29, 5006968, "97d8480ad1b4c2c54640bd2a00a1c132ac6c01f1c262dfeb23430cee717c8714"),
    (30, 5006968, "7621258fb95fd39e67d90a1b7d2d6dc8a88bb8560796a62bcd43c610a9780c6c"),
    (31, 5006968, "0df848640a53ebbcfd25212ef6e56b1d08d7dfab681c181ea574a70e680249fd"),
)

TITER_WEIGHT_ASSETS: tuple[TiterSourceAsset, ...] = tuple(
    TiterSourceAsset(
        asset_id=f"titer_bestmodel_{idx}",
        relpath=f"model/bestmodel_{idx}.hdf5",
        url=f"{TITER_RAW_BASE_URL}/model/bestmodel_{idx}.hdf5",
        sha256=sha256,
        size=size,
        filename=f"titer_505e01a_bestmodel_{idx}.hdf5",
    )
    for idx, size, sha256 in TITER_WEIGHT_DIGESTS
)

TITER_PRIOR_ASSET = TiterSourceAsset(
    asset_id="titer_gao_codon_prior",
    relpath="codes/dict_piror_front_Gaotrain.npy",
    url=f"{TITER_RAW_BASE_URL}/codes/dict_piror_front_Gaotrain.npy",
    sha256="9b3e174a32d78e5c665b557154eb0445e632a521ced9737ebb6c9818c668b8e6",
    size=1203,
    filename="titer_505e01a_dict_piror_front_Gaotrain.npy",
)

TITER_GAO_TEST_ASSET = TiterSourceAsset(
    asset_id="titer_gao_test_data",
    relpath="data.zip",
    url=f"{TITER_RAW_BASE_URL}/data.zip",
    sha256="784a1994faadefcd6fe57c6541f798e46a2352b690b401fab6d06dabcf43e9a3",
    size=7387831,
    filename="titer_505e01a_data.zip",
)


def verify_titer_file(path: Path, asset: TiterSourceAsset) -> None:
    """Verify byte size and SHA-256 digest of a TITER upstream file."""
    if not path.is_file():
        raise FileNotFoundError(f"Expected TITER asset file does not exist: {path}")
    actual_size = path.stat().st_size
    if actual_size != asset.size:
        raise ValueError(
            f"TITER asset {asset.asset_id} size mismatch at {path}: "
            f"expected {asset.size} bytes, got {actual_size}"
        )
    actual_sha = file_sha256(path)
    if actual_sha != asset.sha256:
        raise ValueError(
            f"TITER asset {asset.asset_id} SHA-256 mismatch at {path}: "
            f"expected {asset.sha256}, got {actual_sha}"
        )


def resolve_titer_asset(
    asset: TiterSourceAsset,
    *,
    local_path: str | PathLike[str] | None = None,
    weights_dir: str | PathLike[str] | None = None,
    cache_root: str | PathLike[str] | None = None,
    download: bool = False,
    verify_checksum: bool = True,
    download_options: Mapping[str, object] | None = None,
) -> Path:
    """Resolve one TITER asset from local path, local directory, verified cache, or explicit download.

    Never downloads unless ``download=True`` is explicitly passed.

    Parameters
    ----------
    asset : TiterSourceAsset
        Pinned upstream asset descriptor.
    local_path : str or os.PathLike, optional
        Direct local file override.
    weights_dir : str or os.PathLike, optional
        Local checkout or weights directory (checked at ``relpath`` and basename).
    cache_root : str or os.PathLike, optional
        Optional ORFdata cache root override.
    download : bool, optional
        If ``True``, fetch into :class:`~orfdata.SourceStore` when absent.
    verify_checksum : bool, optional
        If ``True`` (default), verify byte size and SHA-256 against ``asset``.
    download_options : mapping, optional
        Optional DataCache download options forwarded to :meth:`SourceStore.fetch`.

    Returns
    -------
    pathlib.Path
        Local path to the resolved file.
    """
    if local_path is not None:
        resolved = Path(local_path).expanduser().resolve()
        if not resolved.is_file():
            raise FileNotFoundError(f"Supplied TITER asset path not found: {resolved}")
        if verify_checksum:
            verify_titer_file(resolved, asset)
        return resolved

    search_dir: Path | None = None
    if weights_dir is not None:
        search_dir = Path(weights_dir).expanduser().resolve()
    else:
        env_dir = os.environ.get(TITER_WEIGHTS_ENV_VAR)
        if env_dir:
            search_dir = Path(env_dir).expanduser().resolve()

    if search_dir is not None:
        candidates = (
            search_dir / asset.relpath,
            search_dir / Path(asset.relpath).name,
            search_dir.parent / asset.relpath,
        )
        for cand in candidates:
            if cand.is_file():
                if verify_checksum:
                    verify_titer_file(cand, asset)
                return cand

    store = SourceStore(cache_root=cache_root, seed_from_pyensembl=False)
    hit = store.lookup(asset.sha256, size=asset.size, filename=asset.filename)
    if hit is not None:
        return hit
    if not download:
        raise FileNotFoundError(
            f"TITER asset {asset.asset_id!r} ({asset.relpath}) is not available locally. "
            f"Supply weights_dir=..., set {TITER_WEIGHTS_ENV_VAR}, or pass download=True "
            f"to fetch pinned revision {TITER_UPSTREAM_SHORT_REV} into ORFdata's SourceStore."
        )
    return store.acquire(
        asset.url,
        asset.sha256,
        asset.size,
        filename=asset.filename,
        download_options=download_options,
    )


def resolve_titer_weight_paths(
    *,
    weights_dir: str | PathLike[str] | None = None,
    weight_paths: Sequence[str | PathLike[str]] | None = None,
    cache_root: str | PathLike[str] | None = None,
    download: bool = False,
    verify_checksums: bool = True,
    download_options: Mapping[str, object] | None = None,
) -> tuple[Path, ...]:
    """Resolve all 32 TITER HDF5 weight files (or an explicit custom weight list).

    Parameters
    ----------
    weights_dir : str or os.PathLike, optional
        Local directory containing ``bestmodel_0.hdf5``..``bestmodel_31.hdf5``
        (either directly or under a ``model/`` subdirectory).
    weight_paths : sequence of path, optional
        Explicit ordered list of HDF5 weight paths. When ``verify_checksums=False``
        this may contain any non-empty subset (useful for compact offline tests).
    cache_root : str or os.PathLike, optional
        Optional ORFdata cache root override for :class:`~orfdata.SourceStore`.
    download : bool, optional
        If ``True``, acquire missing upstream weights via :class:`~orfdata.SourceStore`.
    verify_checksums : bool, optional
        If ``True`` (default), verify every weight file against the pinned
        ``zhangsaithu/titer@505e01a`` SHA-256 digests.
    download_options : mapping, optional
        Optional DataCache download options.

    Returns
    -------
    tuple of pathlib.Path
        Ordered paths to the HDF5 weight files.
    """
    if weight_paths is not None:
        resolved = tuple(Path(p).expanduser().resolve() for p in weight_paths)
        if not resolved:
            raise ValueError("weight_paths must contain at least one HDF5 weight file")
        for p in resolved:
            if not p.is_file():
                raise FileNotFoundError(f"TITER weight file not found: {p}")
        if verify_checksums:
            if len(resolved) != TITER_MODEL_COUNT:
                raise ValueError(
                    f"Checksum verification requires all {TITER_MODEL_COUNT} TITER weights, "
                    f"got {len(resolved)}"
                )
            for p, asset in zip(resolved, TITER_WEIGHT_ASSETS, strict=True):
                verify_titer_file(p, asset)
        return resolved

    return tuple(
        resolve_titer_asset(
            asset,
            weights_dir=weights_dir,
            cache_root=cache_root,
            download=download,
            verify_checksum=verify_checksums,
            download_options=download_options,
        )
        for asset in TITER_WEIGHT_ASSETS
    )


def read_titer_prior_dict(path: str | PathLike[str]) -> dict[str, float]:
    """Read Gao training codon priors from ``dict_piror_front_Gaotrain.npy`` without unpickling.

    Parses the ``.npy`` header and walks the protocol-2 pickle opcode stream
    statically via :func:`pickletools.genops`, extracting only literal codon
    string keys and numeric float values while rejecting unknown opcodes or
    code-execution constructs.

    Parameters
    ----------
    path : str or os.PathLike
        Path to ``dict_piror_front_Gaotrain.npy``.

    Returns
    -------
    dict of str to float
        Mapping from uppercase 3-base DNA codon (e.g. ``"ATG"``) to its
        numeric Gao training prior. Codons marked ``"never"`` are omitted.
    """
    raw = Path(path).read_bytes()
    if len(raw) < 10 or raw[:6] != b"\x93NUMPY":
        raise ValueError(f"Not a valid NumPy .npy file: {path}")
    major, minor = raw[6], raw[7]
    if major == 1:
        header_len = struct.unpack("<H", raw[8:10])[0]
        payload = raw[10 + header_len :]
    elif major in (2, 3):
        header_len = struct.unpack("<I", raw[8:12])[0]
        payload = raw[12 + header_len :]
    else:
        raise ValueError(f"Unsupported .npy format version ({major}, {minor}) in {path}")

    allowed_dict_ops = {
        "MARK",
        "SHORT_BINSTRING",
        "BINUNICODE",
        "SHORT_BINUNICODE",
        "BINFLOAT",
        "BINPUT",
        "LONG_BINPUT",
        "BINGET",
        "LONG_BINGET",
        "MEMOIZE",
        "SETITEMS",
    }
    memo: dict[int, object] = {}
    in_dict = False
    key: str | None = None
    last_val: object = None
    priors: dict[str, float] = {}

    for op, arg, _pos in pickletools.genops(payload):
        if not in_dict:
            if op.name == "EMPTY_DICT":
                in_dict = True
            continue
        if op.name not in allowed_dict_ops:
            raise ValueError(
                f"Disallowed pickle opcode {op.name!r} inside TITER prior dictionary {path}"
            )
        if op.name == "SETITEMS":
            break
        if op.name == "MARK":
            continue
        if op.name in ("SHORT_BINSTRING", "BINUNICODE", "SHORT_BINUNICODE"):
            if not isinstance(arg, str):
                raise ValueError(f"Expected string literal in prior dictionary, got {arg!r}")
            if key is None:
                key = arg.upper().replace("U", "T")
            else:
                # Upstream uses literal "never" for unobserved codons.
                if arg != "never":
                    raise ValueError(
                        f"Unexpected string value {arg!r} for codon {key!r} in {path}"
                    )
                last_val = arg
                key = None
        elif op.name == "BINFLOAT":
            if key is None:
                raise ValueError(f"Float value {arg!r} without preceding codon key in {path}")
            if len(key) != 3 or any(b not in "ACGT" for b in key):
                raise ValueError(f"Invalid codon key {key!r} in {path}")
            if not isinstance(arg, (int, float)):
                raise ValueError(f"Expected numeric float literal in {path}, got {arg!r}")
            val = float(arg)
            priors[key] = val
            last_val = val
            key = None
        elif op.name in ("BINPUT", "LONG_BINPUT"):
            if isinstance(arg, int):
                if key is not None:
                    memo[arg] = key
                elif last_val is not None:
                    memo[arg] = last_val
        elif op.name == "MEMOIZE":
            idx = len(memo)
            if key is not None:
                memo[idx] = key
            elif last_val is not None:
                memo[idx] = last_val
        elif op.name in ("BINGET", "LONG_BINGET"):
            if not isinstance(arg, int) or arg not in memo:
                raise ValueError(f"Unresolved memo reference {arg!r} in {path}")
            val = memo[arg]
            if key is None:
                if not isinstance(val, str):
                    raise ValueError(f"Non-string codon key from memo: {val!r}")
                key = val.upper().replace("U", "T")
            else:
                if isinstance(val, float):
                    priors[key] = val
                elif val != "never":
                    raise ValueError(f"Unexpected memo value {val!r} for codon {key!r}")
                last_val = val
                key = None

    if not in_dict or not priors:
        raise ValueError(f"No codon prior dictionary found in {path}")
    return priors


@dataclass(frozen=True, slots=True)
class TiterModelWeights:
    """Numeric float32 tensors for one TITER Conv1D + MaxPool1D + LSTM + Dense model."""

    conv_kernel: Any  # np.ndarray shape (3, 8, 128)
    conv_bias: Any  # np.ndarray shape (128,)
    lstm_kernel: Any  # np.ndarray shape (128, 1024)
    lstm_recurrent_kernel: Any  # np.ndarray shape (256, 1024)
    lstm_bias: Any  # np.ndarray shape (1024,)
    dense_kernel: Any  # np.ndarray shape (17152, 1)
    dense_bias: Any  # np.ndarray shape (1,)


def load_titer_model_weights(path: str | PathLike[str]) -> TiterModelWeights:
    """Read one TITER Keras HDF5 model's numeric weights directly via ``h5py``.

    Never executes model code, never imports TensorFlow/Keras, and never
    unpickles external objects.

    Parameters
    ----------
    path : str or os.PathLike
        Path to a TITER ``bestmodel_<i>.hdf5`` file.

    Returns
    -------
    TiterModelWeights
        Validated contiguous ``float32`` NumPy tensors for inference.
    """
    try:
        import h5py
    except ImportError as exc:
        raise ImportError(
            "Reading TITER HDF5 weights requires h5py. "
            "Install it with `pip install 'orfdata[titer]'` or `pip install h5py`."
        ) from exc
    import numpy as np

    tensors: dict[str, np.ndarray] = {}
    with h5py.File(path, "r") as handle:
        if "model_weights" not in handle:
            raise ValueError(f"HDF5 file {path} does not contain a 'model_weights' group")
        weights_group = handle["model_weights"]

        def collect(name: str, obj: object) -> None:
            if isinstance(obj, h5py.Dataset):
                tensors[name] = np.ascontiguousarray(obj[()], dtype=np.float32)

        weights_group.visititems(collect)

    def pick(layer_hint: str, suffix: str, expected_shape: tuple[int, ...]) -> np.ndarray:
        matches = [
            arr
            for name, arr in tensors.items()
            if layer_hint in name.lower() and name.endswith(suffix)
        ]
        if len(matches) != 1:
            raise ValueError(
                f"Expected exactly 1 dataset matching ({layer_hint!r}, {suffix!r}) in {path}, "
                f"found {len(matches)} (available: {sorted(tensors)})"
            )
        arr = matches[0]
        if tuple(arr.shape) != expected_shape:
            raise ValueError(
                f"Unexpected shape for ({layer_hint!r}, {suffix!r}) in {path}: "
                f"expected {expected_shape}, got {tuple(arr.shape)}"
            )
        return arr

    return TiterModelWeights(
        conv_kernel=pick("conv1d", "/kernel:0", (3, 8, 128)),
        conv_bias=pick("conv1d", "/bias:0", (128,)),
        lstm_kernel=pick("lstm", "/kernel:0", (128, 1024)),
        lstm_recurrent_kernel=pick("lstm", "/recurrent_kernel:0", (256, 1024)),
        lstm_bias=pick("lstm", "/bias:0", (1024,)),
        dense_kernel=pick("dense", "/kernel:0", (17152, 1)),
        dense_bias=pick("dense", "/bias:0", (1,)),
    )


def encode_titer_windows(
    windows: Sequence[str],
    *,
    allow_pad_char: bool = False,
) -> np.ndarray:
    """Encode 203-base transcript windows into TITER's ``(N, 203, 8)`` tensor.

    Flanking positions ``0..99`` and ``103..202`` use channels ``0..3`` for
    ``A, T, C, G``; the central candidate codon ``100..102`` uses channels
    ``4..7`` for ``A, T, C, G``. RNA ``U`` is normalized to ``T``.

    Parameters
    ----------
    windows : sequence of str
        Each window must have exact length 203.
    allow_pad_char : bool, optional
        If ``True``, allow upstream Gao ``"$"`` zero-padding characters (for
        reproducing Zhang et al.'s Gao test set). For normal biological
        inference, leave ``False`` so missing flanks are rejected.

    Returns
    -------
    numpy.ndarray
        Contiguous ``float32`` array of shape ``(len(windows), 203, 8)``.
    """
    import numpy as np

    n = len(windows)
    encoded = np.zeros((n, TITER_WINDOW_LENGTH, 8), dtype=np.float32)
    if n == 0:
        return encoded

    allowed = set("ACGT$") if allow_pad_char else set("ACGT")
    norm_windows: list[str] = []
    for idx, win in enumerate(windows):
        norm = win.upper().replace("U", "T")
        if len(norm) != TITER_WINDOW_LENGTH:
            raise ValueError(
                f"TITER window at index {idx} has length {len(norm)}, expected {TITER_WINDOW_LENGTH}"
            )
        if not set(norm).issubset(allowed):
            bad = sorted(set(norm) - allowed)
            raise ValueError(f"TITER window at index {idx} contains unsupported characters: {bad}")
        norm_windows.append(norm)

    arr = np.frombuffer("".join(norm_windows).encode("ascii"), dtype=np.uint8).reshape(
        n, TITER_WINDOW_LENGTH
    )
    for base_ord, col in ((ord("A"), 0), (ord("T"), 1), (ord("C"), 2), (ord("G"), 3)):
        mask = arr == base_ord
        encoded[:, :TITER_FLANK_LENGTH, col] = mask[:, :TITER_FLANK_LENGTH]
        encoded[:, TITER_FLANK_LENGTH + 3 :, col] = mask[:, TITER_FLANK_LENGTH + 3 :]
        encoded[:, TITER_FLANK_LENGTH : TITER_FLANK_LENGTH + 3, col + 4] = mask[
            :, TITER_FLANK_LENGTH : TITER_FLANK_LENGTH + 3
        ]
    return encoded


def forward_titer_model(
    encoded_windows: np.ndarray,
    weights: TiterModelWeights,
    *,
    batch_size: int = 512,
) -> np.ndarray:
    """Run one TITER Conv1D-MaxPool1D-LSTM-Dense model in pure NumPy.

    Matches Keras 2.1.4 (TensorFlow backend) inference numerically, including
    valid 1D convolution with ReLU, pool-3 max pooling, LSTM with ``tanh``
    activation and legacy Keras ``hard_sigmoid(x) = clip(0.2 * x + 0.5, 0, 1)``
    recurrent gate activation (gate order ``i, f, c, o``), flatten, and sigmoid
    dense output.

    Parameters
    ----------
    encoded_windows : numpy.ndarray
        ``float32`` tensor of shape ``(N, 203, 8)``.
    weights : TiterModelWeights
        Loaded model weights.
    batch_size : int, optional
        Number of windows processed per batch (default ``512``).

    Returns
    -------
    numpy.ndarray
        ``float64`` vector of shape ``(N,)`` containing sequence context scores.
    """
    import numpy as np

    n = int(encoded_windows.shape[0])
    out = np.empty(n, dtype=np.float64)
    if n == 0:
        return out
    if encoded_windows.shape[1:] != (TITER_WINDOW_LENGTH, 8):
        raise ValueError(
            f"Expected encoded shape (N, {TITER_WINDOW_LENGTH}, 8), got {encoded_windows.shape}"
        )

    conv_w0 = weights.conv_kernel[0]
    conv_w1 = weights.conv_kernel[1]
    conv_w2 = weights.conv_kernel[2]
    conv_b = weights.conv_bias
    lstm_w = weights.lstm_kernel
    lstm_u = weights.lstm_recurrent_kernel
    lstm_b = weights.lstm_bias
    dense_w = weights.dense_kernel
    dense_b = float(weights.dense_bias[0])

    for start in range(0, n, batch_size):
        xb = np.asarray(encoded_windows[start : start + batch_size], dtype=np.float32)
        bsz = int(xb.shape[0])
        conv = (
            np.matmul(xb[:, :-2, :], conv_w0)
            + np.matmul(xb[:, 1:-1, :], conv_w1)
            + np.matmul(xb[:, 2:, :], conv_w2)
            + conv_b
        )
        np.maximum(conv, 0.0, out=conv)
        pooled = conv.reshape(bsz, 67, 3, 128).max(axis=2)
        x_proj = np.matmul(pooled, lstm_w) + lstm_b

        h = np.zeros((bsz, 256), dtype=np.float32)
        c_state = np.zeros((bsz, 256), dtype=np.float32)
        out_seq = np.empty((bsz, 67, 256), dtype=np.float32)
        for t in range(67):
            z = x_proj[:, t, :] + np.matmul(h, lstm_u)
            i_gate = np.clip(0.2 * z[:, :256] + 0.5, 0.0, 1.0)
            f_gate = np.clip(0.2 * z[:, 256:512] + 0.5, 0.0, 1.0)
            c_cand = np.tanh(z[:, 512:768])
            o_gate = np.clip(0.2 * z[:, 768:] + 0.5, 0.0, 1.0)
            c_state = f_gate * c_state + i_gate * c_cand
            h = o_gate * np.tanh(c_state)
            out_seq[:, t, :] = h

        logits = (np.matmul(out_seq.reshape(bsz, 17152), dense_w)[:, 0] + dense_b).astype(
            np.float64
        )
        # Numerically stable sigmoid.
        clipped = np.clip(logits, -60.0, 60.0)
        out[start : start + batch_size] = 1.0 / (1.0 + np.exp(-clipped))
    return out


@dataclass(frozen=True, slots=True)
class TiterPrediction:
    """TITER prediction for one proposed translation initiation site.

    ``sequence_score`` is the unweighted mean sequence score across the
    ensemble models (32 models in the full upstream release). ``model_scores``
    retains individual ensemble outputs; these reflect ensemble variance rather
    than independent biological experiments. ``codon_prior`` and
    ``combined_score`` are populated only when prior-weighted scoring is
    explicitly requested and are never mixed into ``sequence_score``.
    """

    sequence_score: float
    model_scores: tuple[float, ...]
    model_count: int
    std: float
    min_score: float
    max_score: float
    codon: str
    window_start: int
    window_end: int
    codon_prior: float | None = None
    combined_score: float | None = None
    model: str = "titer_context"
    units: str = "titer_context_score"
    revision: str = TITER_UPSTREAM_REVISION
    provenance: str = TITER_PROVENANCE

    def to_site_score(
        self,
        *,
        use_combined: bool = False,
        affects_selection: bool = False,
    ) -> SiteScore:
        """Convert this prediction to a :class:`~orfdata.translation_initiation.SiteScore`.

        Parameters
        ----------
        use_combined : bool, optional
            If ``True``, emit the prior-weighted ``combined_score`` with units
            ``"titer_prior_weighted_score"`` (requires ``combined_score`` to be
            present). Default ``False`` emits ``sequence_score`` with units
            ``"titer_context_score"``.
        affects_selection : bool, optional
            Whether disagreements with this score can alter start-site
            selection. Default ``False`` keeps TITER as experimental
            reporting-only evidence while preserving raw scores and
            disagreement flags (#270).
        """
        if use_combined:
            if self.combined_score is None:
                return SiteScore(
                    model="titer_combined",
                    value=None,
                    units="titer_prior_weighted_score",
                    applicable=False,
                    unavailable_reason="missing_codon_prior",
                    window_start=self.window_start,
                    window_end=self.window_end,
                    provenance=self.provenance,
                    affects_selection=affects_selection,
                )
            return SiteScore(
                model="titer_combined",
                value=self.combined_score,
                units="titer_prior_weighted_score",
                applicable=True,
                unavailable_reason=None,
                window_start=self.window_start,
                window_end=self.window_end,
                provenance=f"{self.provenance}; codon_prior={self.codon_prior:.6f}",
                affects_selection=affects_selection,
            )
        return SiteScore(
            model=self.model,
            value=self.sequence_score,
            units=self.units,
            applicable=True,
            unavailable_reason=None,
            window_start=self.window_start,
            window_end=self.window_end,
            provenance=self.provenance,
            affects_selection=affects_selection,
        )

    def to_dict(self) -> dict[str, Any]:
        """Serialize this prediction to a JSON-compatible dictionary."""
        return {
            "model": self.model,
            "units": self.units,
            "sequence_score": self.sequence_score,
            "model_count": self.model_count,
            "std": self.std,
            "min_score": self.min_score,
            "max_score": self.max_score,
            "model_scores": list(self.model_scores),
            "codon": self.codon,
            "window_start": self.window_start,
            "window_end": self.window_end,
            "codon_prior": self.codon_prior,
            "combined_score": self.combined_score,
            "revision": self.revision,
            "provenance": self.provenance,
        }


def validate_titer_site(
    sequence: str,
    start_offset: int,
    *,
    allowed_codons: Sequence[str] = ("ATG",),
    translation_table: int = 1,
) -> tuple[str | None, str | None, str]:
    """Validate one proposed site for TITER scoring.

    Returns ``(window_203, unavailable_reason, normalized_codon)``. Raises
    ``ValueError`` when ``start_offset`` does not point to a complete triplet
    within ``sequence`` (matching :func:`~orfdata.translation_initiation.score_start_codon_context`).
    """
    if type(start_offset) is not int or not 0 <= start_offset <= len(sequence) - 3:
        raise ValueError("start_offset must identify a complete codon in the sequence")
    codon = sequence[start_offset : start_offset + 3].upper().replace("U", "T")
    if translation_table != 1:
        return None, "nonstandard_translation_table", codon
    if any(b not in "ACGT" for b in codon):
        return None, "ambiguous_start_codon", codon
    allowed_norm = {c.upper().replace("U", "T") for c in allowed_codons}
    if codon not in allowed_norm:
        reason = "non_aug_codon" if allowed_norm == {"ATG"} else "unsupported_codon"
        return None, reason, codon
    if start_offset < TITER_FLANK_LENGTH:
        return None, "insufficient_upstream_flank", codon
    if start_offset + TITER_FLANK_LENGTH + 3 > len(sequence):
        return None, "insufficient_downstream_flank", codon
    window = (
        sequence[start_offset - TITER_FLANK_LENGTH : start_offset + TITER_FLANK_LENGTH + 3]
        .upper()
        .replace("U", "T")
    )
    if any(b not in "ACGT" for b in window):
        return None, "ambiguous_base_in_window", codon
    return window, None, codon


class TiterEnsemble:
    """Loaded reusable TITER ensemble supporting batched local inference.

    Parameters
    ----------
    models : sequence of TiterModelWeights
        One or more loaded TITER neural network weight sets (32 in the full
        upstream ensemble).
    weight_paths : sequence of pathlib.Path, optional
        Source paths for provenance.
    codon_priors : mapping of str to float, optional
        Optional Gao training codon priors (used only when ``include_prior=True``
        or ``use_combined=True``).
    revision : str, optional
        Upstream model revision identifier.
    provenance : str, optional
        Human-readable citation and provenance string.
    """

    def __init__(
        self,
        models: Sequence[TiterModelWeights],
        *,
        weight_paths: Sequence[Path] = (),
        codon_priors: Mapping[str, float] | None = None,
        revision: str = TITER_UPSTREAM_REVISION,
        provenance: str = TITER_PROVENANCE,
        max_window_cache: int = 8192,
    ) -> None:
        if not models:
            raise ValueError("TiterEnsemble requires at least one loaded model")
        if max_window_cache < 0:
            raise ValueError("max_window_cache must be nonnegative")
        self.models: tuple[TiterModelWeights, ...] = tuple(models)
        self.weight_paths: tuple[Path, ...] = tuple(weight_paths)
        self.codon_priors: dict[str, float] | None = (
            {k.upper().replace("U", "T"): float(v) for k, v in codon_priors.items()}
            if codon_priors is not None
            else None
        )
        self.revision = revision
        self.provenance = provenance
        self.max_window_cache = int(max_window_cache)
        self._window_cache: OrderedDict[str, tuple[float, ...]] = OrderedDict()

    def clear_window_cache(self) -> None:
        """Clear cached per-window scores stored on this ensemble instance."""
        self._window_cache.clear()

    @property
    def model_count(self) -> int:
        """Number of loaded models in this ensemble (32 for full TITER)."""
        return len(self.models)

    @classmethod
    def load(
        cls,
        *,
        weights_dir: str | PathLike[str] | None = None,
        weight_paths: Sequence[str | PathLike[str]] | None = None,
        prior_path: str | PathLike[str] | None = None,
        cache_root: str | PathLike[str] | None = None,
        download: bool = False,
        verify_checksums: bool = True,
        load_priors: bool = False,
        download_options: Mapping[str, object] | None = None,
    ) -> TiterEnsemble:
        """Load a :class:`TiterEnsemble` from local HDF5 weights or verified cache."""
        resolved_weights = resolve_titer_weight_paths(
            weights_dir=weights_dir,
            weight_paths=weight_paths,
            cache_root=cache_root,
            download=download,
            verify_checksums=verify_checksums,
            download_options=download_options,
        )
        models = tuple(load_titer_model_weights(p) for p in resolved_weights)
        priors: dict[str, float] | None = None
        if load_priors or prior_path is not None:
            resolved_prior = resolve_titer_asset(
                TITER_PRIOR_ASSET,
                local_path=prior_path,
                weights_dir=weights_dir,
                cache_root=cache_root,
                download=download,
                verify_checksum=verify_checksums,
                download_options=download_options,
            )
            priors = read_titer_prior_dict(resolved_prior)
        return cls(
            models,
            weight_paths=resolved_weights,
            codon_priors=priors,
        )

    def predict_windows(
        self,
        windows: Sequence[str],
        *,
        batch_size: int = 512,
        allow_pad_char: bool = False,
    ) -> np.ndarray:
        """Predict per-model sequence context scores for a batch of 203-nt windows.

        Deduplicates identical 203-nt windows within the batch and reuses
        cached scores across calls (when ``allow_pad_char=False`` and
        ``max_window_cache > 0``) so identical windows always receive
        bit-identical scores regardless of batch size or ordering (#264).

        Returns a ``float64`` matrix of shape ``(model_count, len(windows))``.
        """
        import numpy as np

        n = len(windows)
        if n == 0:
            return np.empty((self.model_count, 0), dtype=np.float64)

        allowed = set("ACGT$") if allow_pad_char else set("ACGT")
        norm_windows: list[str] = []
        for idx, win in enumerate(windows):
            norm = win.upper().replace("U", "T")
            if len(norm) != TITER_WINDOW_LENGTH:
                raise ValueError(
                    f"TITER window at index {idx} has length {len(norm)}, expected {TITER_WINDOW_LENGTH}"
                )
            if not set(norm).issubset(allowed):
                bad = sorted(set(norm) - allowed)
                raise ValueError(
                    f"TITER window at index {idx} contains unsupported characters: {bad}"
                )
            norm_windows.append(norm)

        use_cache = (not allow_pad_char) and self.max_window_cache > 0
        uncached_unique: list[str] = []
        seen_uncached: set[str] = set()
        for norm in norm_windows:
            if use_cache and norm in self._window_cache:
                self._window_cache.move_to_end(norm)
            elif norm not in seen_uncached:
                seen_uncached.add(norm)
                uncached_unique.append(norm)

        computed_map: dict[str, tuple[float, ...]] = {}
        if uncached_unique:
            encoded = encode_titer_windows(uncached_unique, allow_pad_char=allow_pad_char)
            rows = [
                forward_titer_model(encoded, model_weights, batch_size=batch_size)
                for model_weights in self.models
            ]
            new_matrix = np.stack(rows, axis=0)
            for col, norm in enumerate(uncached_unique):
                vec = tuple(float(x) for x in new_matrix[:, col])
                computed_map[norm] = vec
                if use_cache:
                    self._window_cache[norm] = vec
                    self._window_cache.move_to_end(norm)
                    while len(self._window_cache) > self.max_window_cache:
                        self._window_cache.popitem(last=False)

        result = np.empty((self.model_count, n), dtype=np.float64)
        for col, norm in enumerate(norm_windows):
            vec = self._window_cache[norm] if (use_cache and norm in self._window_cache) else computed_map[norm]
            result[:, col] = vec
        return result

    def predict_contexts(
        self,
        sequence: str,
        start_offsets: Sequence[int],
        *,
        allowed_codons: Sequence[str] = ("ATG",),
        include_prior: bool = False,
        translation_table: int = 1,
        batch_size: int = 512,
    ) -> tuple[TiterPrediction | None, ...]:
        """Score multiple candidate starts on ``sequence`` in one vectorized batch.

        Parameters
        ----------
        sequence : str
            Transcript-oriented DNA or RNA sequence.
        start_offsets : sequence of int
            Zero-based offsets of the first nucleotide of each proposed start.
        allowed_codons : sequence of str, optional
            Codons to score (default ``("ATG",)``). Non-listed codons return ``None``.
        include_prior : bool, optional
            If ``True``, also attach ``codon_prior`` and ``combined_score`` using
            loaded Gao training priors (requires priors loaded on this ensemble).
        translation_table : int, optional
            NCBI genetic code table ID (default ``1``; nonstandard tables return ``None``).
        batch_size : int, optional
            Inference batch size (default ``512``).

        Returns
        -------
        tuple of (TiterPrediction or None)
            One entry per offset in ``start_offsets``.
        """
        import numpy as np

        if include_prior and self.codon_priors is None:
            raise ValueError(
                "include_prior=True requires codon priors loaded on TiterEnsemble "
                "(pass load_priors=True or prior_path=...)"
            )

        valid_indices: list[int] = []
        valid_windows: list[str] = []
        valid_meta: list[tuple[int, str]] = []
        for idx, offset in enumerate(start_offsets):
            win, reason, codon = validate_titer_site(
                sequence,
                offset,
                allowed_codons=allowed_codons,
                translation_table=translation_table,
            )
            if win is not None and reason is None:
                valid_indices.append(idx)
                valid_windows.append(win)
                valid_meta.append((offset, codon))

        results: list[TiterPrediction | None] = [None] * len(start_offsets)
        if not valid_windows:
            return tuple(results)

        matrix = self.predict_windows(valid_windows, batch_size=batch_size, allow_pad_char=False)
        for col, (orig_idx, (offset, codon)) in enumerate(
            zip(valid_indices, valid_meta, strict=True)
        ):
            per_model = matrix[:, col]
            mean_val = float(np.mean(per_model))
            std_val = float(np.std(per_model))
            min_val = float(np.min(per_model))
            max_val = float(np.max(per_model))
            prior_val: float | None = None
            combined_val: float | None = None
            if include_prior and self.codon_priors is not None:
                raw_prior = self.codon_priors.get(codon)
                if raw_prior is not None and raw_prior >= 1.0:
                    prior_val = float(raw_prior)
                    combined_val = mean_val * prior_val
            results[orig_idx] = TiterPrediction(
                sequence_score=mean_val,
                model_scores=tuple(float(x) for x in per_model),
                model_count=self.model_count,
                std=std_val,
                min_score=min_val,
                max_score=max_val,
                codon=codon,
                window_start=offset - TITER_FLANK_LENGTH,
                window_end=offset + TITER_FLANK_LENGTH + 3,
                codon_prior=prior_val,
                combined_score=combined_val,
                revision=self.revision,
                provenance=self.provenance,
            )
        return tuple(results)

    def predict_context(
        self,
        sequence: str,
        start_offset: int,
        *,
        allowed_codons: Sequence[str] = ("ATG",),
        include_prior: bool = False,
        translation_table: int = 1,
    ) -> TiterPrediction | None:
        """Score one proposed start site on ``sequence``, or return ``None`` if unscorable."""
        return self.predict_contexts(
            sequence,
            (start_offset,),
            allowed_codons=allowed_codons,
            include_prior=include_prior,
            translation_table=translation_table,
        )[0]

    def score_sites(
        self,
        sequence: str,
        start_offsets: Sequence[int],
        *,
        allowed_codons: Sequence[str] = ("ATG",),
        use_combined: bool = False,
        translation_table: int = 1,
        batch_size: int = 512,
        affects_selection: bool = False,
    ) -> tuple[SiteScore, ...]:
        """Return one :class:`~orfdata.translation_initiation.SiteScore` per offset in one vectorized batch.

        Preserves explicit ``unavailable_reason`` values for missing flanks,
        ambiguous bases, unsupported codons, or nonstandard genetic codes.
        Default ``affects_selection=False`` records TITER as experimental
        reporting-only evidence (#270).
        """
        model_name = "titer_combined" if use_combined else "titer_context"
        units = "titer_prior_weighted_score" if use_combined else "titer_context_score"

        reasons: list[str | None] = []
        valid_offsets: list[int] = []
        valid_positions: list[int] = []
        for idx, offset in enumerate(start_offsets):
            win, reason, _codon = validate_titer_site(
                sequence,
                offset,
                allowed_codons=allowed_codons,
                translation_table=translation_table,
            )
            reasons.append(reason)
            if win is not None and reason is None:
                valid_offsets.append(offset)
                valid_positions.append(idx)

        scored_preds = (
            self.predict_contexts(
                sequence,
                valid_offsets,
                allowed_codons=allowed_codons,
                include_prior=use_combined,
                translation_table=translation_table,
                batch_size=batch_size,
            )
            if valid_offsets
            else ()
        )
        pred_by_pos = {
            pos: pred for pos, pred in zip(valid_positions, scored_preds, strict=True)
        }

        output: list[SiteScore] = []
        seq_len = len(sequence)
        for idx, offset in enumerate(start_offsets):
            pred = pred_by_pos.get(idx)
            if pred is not None:
                output.append(
                    pred.to_site_score(
                        use_combined=use_combined,
                        affects_selection=affects_selection,
                    )
                )
                continue
            reason = reasons[idx] or "unscored"
            win_start = (
                max(0, offset - TITER_FLANK_LENGTH)
                if reason in ("insufficient_upstream_flank", "insufficient_downstream_flank", "ambiguous_base_in_window")
                else None
            )
            win_end = (
                min(seq_len, offset + TITER_FLANK_LENGTH + 3)
                if reason in ("insufficient_upstream_flank", "insufficient_downstream_flank", "ambiguous_base_in_window")
                else None
            )
            output.append(
                SiteScore(
                    model=model_name,
                    value=None,
                    units=units,
                    applicable=False,
                    unavailable_reason=reason,
                    window_start=win_start,
                    window_end=win_end,
                    provenance=self.provenance,
                    affects_selection=affects_selection,
                )
            )
        return tuple(output)

    def score_site(
        self,
        sequence: str,
        start_offset: int,
        *,
        allowed_codons: Sequence[str] = ("ATG",),
        use_combined: bool = False,
        translation_table: int = 1,
        affects_selection: bool = False,
    ) -> SiteScore:
        """Return a :class:`~orfdata.translation_initiation.SiteScore` for one proposed site."""
        return self.score_sites(
            sequence,
            (start_offset,),
            allowed_codons=allowed_codons,
            use_combined=use_combined,
            translation_table=translation_table,
            affects_selection=affects_selection,
        )[0]


_TITER_ENSEMBLE_CACHE: dict[tuple[tuple[Path, ...], Path | None], TiterEnsemble] = {}


def clear_titer_cache() -> None:
    """Clear the in-memory cache of loaded :class:`TiterEnsemble` instances."""
    _TITER_ENSEMBLE_CACHE.clear()


def load_titer_ensemble(
    *,
    weights_dir: str | PathLike[str] | None = None,
    weight_paths: Sequence[str | PathLike[str]] | None = None,
    prior_path: str | PathLike[str] | None = None,
    cache_root: str | PathLike[str] | None = None,
    download: bool = False,
    verify_checksums: bool = True,
    load_priors: bool = False,
    download_options: Mapping[str, object] | None = None,
) -> TiterEnsemble:
    """Load and cache a :class:`TiterEnsemble` in memory for repeated batch reuse."""
    resolved_weights = resolve_titer_weight_paths(
        weights_dir=weights_dir,
        weight_paths=weight_paths,
        cache_root=cache_root,
        download=download,
        verify_checksums=verify_checksums,
        download_options=download_options,
    )
    resolved_prior: Path | None = None
    if load_priors or prior_path is not None:
        resolved_prior = resolve_titer_asset(
            TITER_PRIOR_ASSET,
            local_path=prior_path,
            weights_dir=weights_dir,
            cache_root=cache_root,
            download=download,
            verify_checksum=verify_checksums,
            download_options=download_options,
        )
    cache_key = (resolved_weights, resolved_prior)
    cached = _TITER_ENSEMBLE_CACHE.get(cache_key)
    if cached is not None:
        return cached
    models = tuple(load_titer_model_weights(p) for p in resolved_weights)
    priors = read_titer_prior_dict(resolved_prior) if resolved_prior is not None else None
    ensemble = TiterEnsemble(models, weight_paths=resolved_weights, codon_priors=priors)
    _TITER_ENSEMBLE_CACHE[cache_key] = ensemble
    return ensemble


def predict_titer_context(
    sequence: str,
    start_offset: int,
    *,
    ensemble: TiterEnsemble | None = None,
    weights_dir: str | PathLike[str] | None = None,
    weight_paths: Sequence[str | PathLike[str]] | None = None,
    prior_path: str | PathLike[str] | None = None,
    cache_root: str | PathLike[str] | None = None,
    download: bool = False,
    verify_checksums: bool = True,
    allowed_codons: Sequence[str] = ("ATG",),
    include_prior: bool = False,
    translation_table: int = 1,
) -> TiterPrediction | None:
    """Predict TITER initiation context score for a proposed start site.

    Uses zero-based transcript coordinates (the ``A`` of ``AUG``/``ATG``) and
    requires exactly 100 observed unambiguous bases on each side of the triplet
    (203 nt total). Missing flanks, ambiguous bases, nonstandard translation
    tables, and unsupported codons return ``None`` rather than zero.

    Parameters
    ----------
    sequence : str
        Transcript-oriented DNA or RNA sequence.
    start_offset : int
        Zero-based offset of the first base of the proposed start codon.
    ensemble : TiterEnsemble, optional
        Preloaded :class:`TiterEnsemble` for repeated batch scoring. When
        omitted, weights are loaded via :func:`load_titer_ensemble` and cached
        in memory.
    weights_dir : str or os.PathLike, optional
        Local directory holding ``bestmodel_0.hdf5``..``bestmodel_31.hdf5``.
    weight_paths : sequence of path, optional
        Explicit HDF5 weight file paths.
    prior_path : str or os.PathLike, optional
        Optional local path to ``dict_piror_front_Gaotrain.npy``.
    cache_root : str or os.PathLike, optional
        Optional ORFdata cache root override.
    download : bool, optional
        If ``True``, fetch checksum-pinned weights via :class:`~orfdata.SourceStore`.
        Default ``False`` never touches the network.
    verify_checksums : bool, optional
        Verify SHA-256 digests of upstream weights (default ``True``).
    allowed_codons : sequence of str, optional
        Codons eligible for scoring (default ``("ATG",)``).
    include_prior : bool, optional
        Attach separate Gao training ``codon_prior`` and ``combined_score``
        fields (default ``False``).
    translation_table : int, optional
        NCBI genetic code table ID (default ``1``).

    Returns
    -------
    TiterPrediction or None
        Named TITER context prediction with revision and provenance, or ``None``
        when the site is unscorable.

    Raises
    ------
    ValueError
        If ``start_offset`` does not identify a complete codon in ``sequence``.
    """
    # Validate site geometry first so unscorable offsets return None without loading weights.
    window, reason, _codon = validate_titer_site(
        sequence,
        start_offset,
        allowed_codons=allowed_codons,
        translation_table=translation_table,
    )
    if window is None or reason is not None:
        return None
    loaded = (
        ensemble
        if ensemble is not None
        else load_titer_ensemble(
            weights_dir=weights_dir,
            weight_paths=weight_paths,
            prior_path=prior_path,
            cache_root=cache_root,
            download=download,
            verify_checksums=verify_checksums,
            load_priors=include_prior,
        )
    )
    return loaded.predict_context(
        sequence,
        start_offset,
        allowed_codons=allowed_codons,
        include_prior=include_prior,
        translation_table=translation_table,
    )


def predict_titer_contexts(
    sequence: str,
    start_offsets: Sequence[int],
    *,
    ensemble: TiterEnsemble | None = None,
    weights_dir: str | PathLike[str] | None = None,
    weight_paths: Sequence[str | PathLike[str]] | None = None,
    prior_path: str | PathLike[str] | None = None,
    cache_root: str | PathLike[str] | None = None,
    download: bool = False,
    verify_checksums: bool = True,
    allowed_codons: Sequence[str] = ("ATG",),
    include_prior: bool = False,
    translation_table: int = 1,
    batch_size: int = 512,
) -> tuple[TiterPrediction | None, ...]:
    """Batch-score multiple proposed start offsets on ``sequence`` with TITER."""
    if not start_offsets:
        return ()
    any_valid = False
    for offset in start_offsets:
        win, reason, _codon = validate_titer_site(
            sequence,
            offset,
            allowed_codons=allowed_codons,
            translation_table=translation_table,
        )
        if win is not None and reason is None:
            any_valid = True
    if not any_valid:
        return tuple(None for _ in start_offsets)
    loaded = (
        ensemble
        if ensemble is not None
        else load_titer_ensemble(
            weights_dir=weights_dir,
            weight_paths=weight_paths,
            prior_path=prior_path,
            cache_root=cache_root,
            download=download,
            verify_checksums=verify_checksums,
            load_priors=include_prior,
        )
    )
    return loaded.predict_contexts(
        sequence,
        start_offsets,
        allowed_codons=allowed_codons,
        include_prior=include_prior,
        translation_table=translation_table,
        batch_size=batch_size,
    )


class TiterSiteScorer:
    """Batch-capable ``SiteScorer`` adapter plugging TITER into :func:`~orfdata.translation_initiation.predict_start_sites`.

    Implements both single-site ``__call__(sequence, start_offset, codon,
    translation_table)`` and vectorized ``score_batch(sequence, start_offsets,
    translation_table)`` used automatically by :func:`~orfdata.translation_initiation.enumerate_candidates`.

    By default (``affects_selection=False``), TITER is treated as experimental
    reporting-only evidence: raw scores, missingness, and model disagreement
    flags remain visible on candidates and selections without changing the
    baseline ``leading_initiation`` or ``frame_preserving`` call. Pass
    ``affects_selection=True`` to let TITER disagreements turn a provisional
    lead into ``unresolved_alternatives`` (#270).
    """

    def __init__(
        self,
        ensemble: TiterEnsemble,
        *,
        allowed_codons: Sequence[str] = ("ATG",),
        use_combined: bool = False,
        batch_size: int = 512,
        affects_selection: bool = False,
    ) -> None:
        if use_combined and ensemble.codon_priors is None:
            raise ValueError(
                "use_combined=True requires codon priors loaded on TiterEnsemble"
            )
        self.ensemble = ensemble
        self.allowed_codons = tuple(c.upper().replace("U", "T") for c in allowed_codons)
        self.use_combined = bool(use_combined)
        self.batch_size = int(batch_size)
        self.affects_selection = bool(affects_selection)

    def __call__(
        self,
        sequence: str,
        start_offset: int,
        codon: str,
        translation_table: int,
    ) -> SiteScore:
        """Score one proposed start site and return a :class:`~orfdata.translation_initiation.SiteScore`."""
        return self.ensemble.score_site(
            sequence,
            start_offset,
            allowed_codons=self.allowed_codons,
            use_combined=self.use_combined,
            translation_table=translation_table,
            affects_selection=self.affects_selection,
        )

    def score_batch(
        self,
        sequence: str,
        start_offsets: Sequence[int],
        translation_table: int,
    ) -> tuple[SiteScore, ...]:
        """Score all candidate start offsets on ``sequence`` in one vectorized batch."""
        return self.ensemble.score_sites(
            sequence,
            start_offsets,
            allowed_codons=self.allowed_codons,
            use_combined=self.use_combined,
            translation_table=translation_table,
            batch_size=self.batch_size,
            affects_selection=self.affects_selection,
        )


def titer_site_scorer(
    ensemble: TiterEnsemble | None = None,
    *,
    weights_dir: str | PathLike[str] | None = None,
    weight_paths: Sequence[str | PathLike[str]] | None = None,
    prior_path: str | PathLike[str] | None = None,
    cache_root: str | PathLike[str] | None = None,
    download: bool = False,
    verify_checksums: bool = True,
    allowed_codons: Sequence[str] = ("ATG",),
    use_combined: bool = False,
    batch_size: int = 512,
    affects_selection: bool = False,
) -> TiterSiteScorer:
    """Create a batch-capable :class:`TiterSiteScorer` for ``extra_scorers`` in ``orfdata.translation_initiation``.

    By default (``affects_selection=False``), TITER runs as experimental
    reporting-only evidence so baseline start selection is preserved while
    raw TITER scores, missingness, and disagreements remain visible (#270).
    Pass ``affects_selection=True`` to allow TITER disagreements to abstain.
    """
    loaded = (
        ensemble
        if ensemble is not None
        else load_titer_ensemble(
            weights_dir=weights_dir,
            weight_paths=weight_paths,
            prior_path=prior_path,
            cache_root=cache_root,
            download=download,
            verify_checksums=verify_checksums,
            load_priors=use_combined,
        )
    )
    return TiterSiteScorer(
        loaded,
        allowed_codons=allowed_codons,
        use_combined=use_combined,
        batch_size=batch_size,
        affects_selection=affects_selection,
    )


def compute_binary_roc_pr(
    labels: Sequence[int],
    scores: Sequence[float],
) -> tuple[float, float]:
    """Compute exact tie-aware AUROC and step-function Average Precision in pure NumPy.

    Matches ``sklearn.metrics.roc_auc_score`` and
    ``sklearn.metrics.average_precision_score`` without requiring scikit-learn.

    Parameters
    ----------
    labels : sequence of int
        Binary ground-truth labels (``0`` or ``1``), containing at least one
        positive and one negative example.
    scores : sequence of float
        Continuous prediction scores (higher = more likely positive).

    Returns
    -------
    tuple of (float, float)
        ``(auroc, average_precision)``.
    """
    import numpy as np

    y = np.asarray(labels, dtype=np.int64)
    s = np.asarray(scores, dtype=np.float64)
    if y.shape != s.shape or y.ndim != 1 or y.size == 0:
        raise ValueError("labels and scores must be non-empty 1D sequences of equal length")
    n_pos = int(np.sum(y == 1))
    n_neg = int(np.sum(y == 0))
    if n_pos == 0 or n_neg == 0 or (n_pos + n_neg) != y.size:
        raise ValueError("labels must contain binary {0, 1} values with both classes present")

    order = np.argsort(-s, kind="mergesort")
    y_sorted = y[order]
    s_sorted = s[order]
    distinct = np.where(np.diff(s_sorted) != 0)[0]
    thr_idx = np.r_[distinct, y_sorted.size - 1]
    tps = np.cumsum(y_sorted)[thr_idx].astype(np.float64)
    fps = (1 + thr_idx - tps).astype(np.float64)

    tpr = np.r_[0.0, tps / tps[-1]]
    fpr = np.r_[0.0, fps / fps[-1]]
    auroc = float(np.trapezoid(tpr, fpr))

    prec = tps / (tps + fps)
    rec = tps / tps[-1]
    rec_prev = np.r_[0.0, rec[:-1]]
    average_precision = float(np.sum((rec - rec_prev) * prec))
    return auroc, average_precision


def evaluate_titer_gao_validation(
    *,
    ensemble: TiterEnsemble | None = None,
    weights_dir: str | PathLike[str] | None = None,
    weight_paths: Sequence[str | PathLike[str]] | None = None,
    data_zip_path: str | PathLike[str] | None = None,
    prior_path: str | PathLike[str] | None = None,
    cache_root: str | PathLike[str] | None = None,
    download: bool = False,
    verify_checksums: bool = True,
    batch_size: int = 512,
    max_examples: int | None = None,
) -> dict[str, Any]:
    """Validate TITER against Zhang et al.'s expanded Gao test set without unpickling.

    Reads ``data/pos_seq_test.npy`` and ``data/neg_seq_test_all_upstream.npy``
    from ``data.zip`` using ``np.load(..., allow_pickle=False)`` and codon
    priors via :func:`read_titer_prior_dict`, keeping the unweighted sequence
    score (``sequence_score``) strictly separate from the prior-weighted
    combined score (``combined_score``).

    On the full Gao test set filtered to active codons (``prior >= 1.0``:
    ``ATG``, ``CTG``, ``ACG``, ``GTG``, ``TTG``; 767 positives and 9,914
    negatives), the 32-model upstream ensemble yields:
    - sequence score only: AUROC ``0.8474``, Average Precision ``0.5220``
    - combined score (sequence score x codon prior): AUROC ``0.8918``,
      Average Precision ``0.6186``.

    Parameters
    ----------
    ensemble : TiterEnsemble, optional
        Preloaded :class:`TiterEnsemble`.
    weights_dir : str or os.PathLike, optional
        Local TITER repository or weights directory.
    weight_paths : sequence of path, optional
        Explicit HDF5 weight files.
    data_zip_path : str or os.PathLike, optional
        Local path to upstream ``data.zip``.
    prior_path : str or os.PathLike, optional
        Local path to ``dict_piror_front_Gaotrain.npy``.
    cache_root : str or os.PathLike, optional
        Optional ORFdata cache root override.
    download : bool, optional
        If ``True``, fetch missing checksum-pinned assets via :class:`~orfdata.SourceStore`.
    verify_checksums : bool, optional
        Verify SHA-256 digests of upstream assets (default ``True``).
    batch_size : int, optional
        Inference batch size (default ``512``).
    max_examples : int, optional
        Optional cap per class for smoke testing.

    Returns
    -------
    dict of str to Any
        Validation summary with counts, padded-window counts, sequence-only and
        combined AUROC/AP, and per-codon metrics.
    """
    import numpy as np

    resolved_zip = resolve_titer_asset(
        TITER_GAO_TEST_ASSET,
        local_path=data_zip_path,
        weights_dir=weights_dir,
        cache_root=cache_root,
        download=download,
        verify_checksum=verify_checksums,
    )
    resolved_prior = resolve_titer_asset(
        TITER_PRIOR_ASSET,
        local_path=prior_path,
        weights_dir=weights_dir,
        cache_root=cache_root,
        download=download,
        verify_checksum=verify_checksums,
    )
    priors = read_titer_prior_dict(resolved_prior)
    active_priors = {c: v for c, v in priors.items() if v >= 1.0}

    loaded = (
        ensemble
        if ensemble is not None
        else load_titer_ensemble(
            weights_dir=weights_dir,
            weight_paths=weight_paths,
            prior_path=resolved_prior,
            cache_root=cache_root,
            download=download,
            verify_checksums=verify_checksums,
            load_priors=True,
        )
    )

    with zipfile.ZipFile(resolved_zip, "r") as zf:
        pos_raw = np.load(io.BytesIO(zf.read("data/pos_seq_test.npy")), allow_pickle=False)
        neg_raw = np.load(
            io.BytesIO(zf.read("data/neg_seq_test_all_upstream.npy")), allow_pickle=False
        )

    pos_seqs = [
        raw.decode("ascii")
        for raw in pos_raw
        if raw[TITER_FLANK_LENGTH : TITER_FLANK_LENGTH + 3].decode("ascii") in active_priors
    ]
    neg_seqs = [
        raw.decode("ascii")
        for raw in neg_raw
        if raw[TITER_FLANK_LENGTH : TITER_FLANK_LENGTH + 3].decode("ascii") in active_priors
    ]
    if max_examples is not None:
        pos_seqs = pos_seqs[:max_examples]
        neg_seqs = neg_seqs[:max_examples]

    all_seqs = pos_seqs + neg_seqs
    labels = [1] * len(pos_seqs) + [0] * len(neg_seqs)
    codons = [s[TITER_FLANK_LENGTH : TITER_FLANK_LENGTH + 3] for s in all_seqs]
    codon_weights = np.array([active_priors[c] for c in codons], dtype=np.float64)

    matrix = loaded.predict_windows(all_seqs, batch_size=batch_size, allow_pad_char=True)
    seq_scores = np.mean(matrix, axis=0)
    combined_scores = seq_scores * codon_weights

    seq_auroc, seq_ap = compute_binary_roc_pr(labels, seq_scores.tolist())
    comb_auroc, comb_ap = compute_binary_roc_pr(labels, combined_scores.tolist())

    per_codon: dict[str, dict[str, Any]] = {}
    for codon in sorted(active_priors):
        idxs = [i for i, c in enumerate(codons) if c == codon]
        c_labels = [labels[i] for i in idxs]
        c_pos = sum(c_labels)
        c_neg = len(c_labels) - c_pos
        c_auroc: float | None = None
        c_ap: float | None = None
        if c_pos > 0 and c_neg > 0:
            c_auroc, c_ap = compute_binary_roc_pr(
                c_labels, [float(seq_scores[i]) for i in idxs]
            )
        per_codon[codon] = {
            "prior": active_priors[codon],
            "positives": c_pos,
            "negatives": c_neg,
            "sequence_auroc": c_auroc,
            "sequence_ap": c_ap,
        }

    return {
        "revision": loaded.revision,
        "provenance": loaded.provenance,
        "model_count": loaded.model_count,
        "positives": len(pos_seqs),
        "negatives": len(neg_seqs),
        "padded_positives": sum("$" in s for s in pos_seqs),
        "padded_negatives": sum("$" in s for s in neg_seqs),
        "active_codons": active_priors,
        "sequence_score_auroc": seq_auroc,
        "sequence_score_ap": seq_ap,
        "combined_score_auroc": comb_auroc,
        "combined_score_ap": comb_ap,
        "per_codon": per_codon,
    }
