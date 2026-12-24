"""HTTP helpers: per-host rate limiting, 429 backoff and friendly errors."""

from __future__ import annotations

import logging
import os
import random
import threading
import time
from typing import Any

import requests

from .config import USER_AGENT

log = logging.getLogger(__name__)


class UpstreamError(RuntimeError):
    """Raised when an upstream API cannot be reached or returns an error."""

    def __init__(self, message: str, status: int | None = None, source: str | None = None):
        super().__init__(message)
        self.status = status
        self.source = source


class RateLimiter:
    """Serialises calls to one host with a minimum interval between requests."""

    def __init__(self, min_interval: float):
        self.min_interval = min_interval
        self._next_allowed = 0.0
        self._lock = threading.Lock()

    def wait(self) -> None:
        with self._lock:
            now = time.monotonic()
            delay = self._next_allowed - now
            self._next_allowed = max(now, self._next_allowed) + self.min_interval
        if delay > 0:
            time.sleep(delay)


# Ensembl allows ~15 requests/second; stay comfortably below it.
ENSEMBL_LIMITER = RateLimiter(0.09)
# NCBI allows 3 requests/second without an API key, 10 with one.
NCBI_LIMITER = RateLimiter(0.11 if os.environ.get("NCBI_API_KEY") else 0.35)

_session = requests.Session()
_session.headers.update(
    {
        "User-Agent": USER_AGENT,
        "Accept": "application/json",
        "Connection": "keep-alive",
    }
)

_MAX_RETRY_AFTER = 30.0


def _retry_delay(attempt: int) -> float:
    return min(0.8 * (2**attempt) + random.uniform(0, 0.4), 12.0)


def _error_message(response: requests.Response) -> str:
    try:
        payload = response.json()
        if isinstance(payload, dict) and payload.get("error"):
            return str(payload["error"])
        if isinstance(payload, list) and payload and isinstance(payload[0], dict):
            if payload[0].get("error"):
                return str(payload[0]["error"])
    except ValueError:
        pass
    text = (response.text or "").strip().replace("\n", " ")
    return text[:240] or f"HTTP {response.status_code}"


def request_json(
    method: str,
    url: str,
    *,
    params: dict[str, Any] | None = None,
    json_body: Any | None = None,
    limiter: RateLimiter | None = None,
    timeout: float = 45.0,
    retries: int = 4,
    label: str = "upstream",
) -> Any:
    """Perform a JSON request with 429/5xx backoff.

    Retries honour ``Retry-After`` when provided, otherwise use exponential
    backoff with jitter. 4xx responses other than 429 fail immediately.
    """
    last_error: str | None = None
    for attempt in range(retries + 1):
        if limiter is not None:
            limiter.wait()
        try:
            response = _session.request(
                method, url, params=params, json=json_body, timeout=timeout
            )
        except requests.RequestException as exc:
            last_error = f"{type(exc).__name__}: {exc}"
            if attempt >= retries:
                break
            delay = _retry_delay(attempt)
            log.warning("%s network error (%s); retrying in %.1fs", label, last_error, delay)
            time.sleep(delay)
            continue

        if response.status_code == 429:
            retry_after = response.headers.get("Retry-After")
            try:
                delay = float(retry_after) if retry_after else _retry_delay(attempt)
            except ValueError:
                delay = _retry_delay(attempt)
            delay = min(max(delay, 0.5), _MAX_RETRY_AFTER)
            log.warning("%s rate limited (429); backing off %.1fs", label, delay)
            last_error = "rate limited (HTTP 429)"
            if attempt >= retries:
                break
            time.sleep(delay)
            continue

        if response.status_code in (500, 502, 503, 504):
            last_error = f"HTTP {response.status_code}: {_error_message(response)}"
            if attempt >= retries:
                break
            delay = _retry_delay(attempt)
            log.warning("%s server error (%s); retrying in %.1fs", label, last_error, delay)
            time.sleep(delay)
            continue

        if response.status_code >= 400:
            raise UpstreamError(
                f"{label} returned HTTP {response.status_code}: {_error_message(response)}",
                status=response.status_code,
                source=label,
            )

        try:
            return response.json()
        except ValueError as exc:
            raise UpstreamError(
                f"{label} returned a non-JSON response", source=label
            ) from exc

    raise UpstreamError(
        f"{label} is unavailable after {retries + 1} attempts ({last_error or 'unknown error'}). "
        "Ensembl or NCBI may be rate limiting or temporarily down; please retry in a moment.",
        source=label,
    )
