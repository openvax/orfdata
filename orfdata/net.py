"""One retrying HTTP read, shared by the source-record downloads."""

import math
from datetime import datetime, timezone
from email.utils import parsedate_to_datetime
from urllib.parse import urlencode

# Defined in orfdata.cache with the rest of ORFdata's download settings; still importable from here.
from .cache import DOWNLOAD_TIMEOUT  # noqa: F401
from .version import __version__

USER_AGENT = f"orfdata/{__version__} (https://github.com/openvax/orfdata)"
MAX_ATTEMPTS = 5
# Record sources treat timeouts, rate limits, and server errors as transient.
_RETRYABLE_STATUS = frozenset((408, 429, *range(500, 600)))


class SourceUnavailable(RuntimeError):
    """The source answered, and its answer is that it does not publish this record.

    Telling this apart from every other failure is what lets a ledger record an
    entry as ``unavailable`` rather than guessing from an error message.
    """


def parse_retry_after(value, *, now=None):
    """Parse an HTTP ``Retry-After`` header value into a nonnegative delay in seconds.

    Supports both delta-seconds (e.g. ``"120"``) and HTTP-date values (e.g.
    ``"Wed, 21 Oct 2015 07:28:00 GMT"``) per RFC 9110.

    Parameters
    ----------
    value : str or None
        Raw ``Retry-After`` header value.
    now : datetime.datetime, optional
        Reference UTC timestamp used for HTTP-date parsing; defaults to the
        current UTC time.

    Returns
    -------
    float or None
        Delay in seconds (clamped to ``>= 0.0``), or ``None`` when ``value`` is
        absent or unparseable.
    """
    if value is None:
        return None
    text = str(value).strip()
    if not text:
        return None
    try:
        seconds = float(text)
    except ValueError:
        seconds = None
    if seconds is not None:
        return seconds if math.isfinite(seconds) and seconds >= 0 else None
    try:
        target = parsedate_to_datetime(text)
    except (TypeError, ValueError, IndexError):
        return None
    if target is None:
        return None
    if target.tzinfo is None:
        target = target.replace(tzinfo=timezone.utc)
    reference = datetime.now(timezone.utc) if now is None else now
    if reference.tzinfo is None:
        reference = reference.replace(tzinfo=timezone.utc)
    return max(0.0, (target - reference).total_seconds())


def fetch(url, *, timeout, params=None, attempts=MAX_ATTEMPTS, description=None):
    """Read one URL, retrying transport failures and rate limits with backoff.

    DataCache applies its bounded HTTP retry and Retry-After policy. A
    permanent client refusal raises SourceUnavailable. Transient HTTP and
    transport failures raise RuntimeError when the transfer cannot complete.

    Parameters
    ----------
    url : str
        Base HTTP(S) URL to request.
    timeout : float or None
        Per-request socket timeout in seconds, or ``None`` to wait indefinitely.
    params : dict, optional
        Query parameters appended to ``url``.
    attempts : int, optional
        Maximum total request attempts before raising ``RuntimeError``.
    description : str, optional
        Human-readable label used in error messages (defaults to ``url``).

    Returns
    -------
    bytes
        Response body bytes.
    """
    import datacache
    from requests import HTTPError

    # Check before adding query parameters, which can contain an API key.
    datacache.require_online(url)
    label = description or url
    if params:
        url = f"{url}?{urlencode(params)}"
    try:
        return datacache.fetch_bytes(
            url, headers={"User-Agent": USER_AGENT}, timeout=timeout,
            max_retries=attempts - 1, retry_statuses=_RETRYABLE_STATUS, allow_empty=True,
        )
    except datacache.OfflineError:
        raise
    except HTTPError as error:
        response = error.response
        if response is not None and response.status_code not in _RETRYABLE_STATUS:
            raise SourceUnavailable(
                f"{label} was refused: HTTP {response.status_code} {response.reason}"
            ) from error
        raise RuntimeError(f"Could not read {label}") from error
    except OSError as error:
        raise RuntimeError(f"Could not read {label}") from error
