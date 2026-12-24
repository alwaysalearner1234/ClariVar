"""Small thread-safe TTL cache used to avoid re-querying public APIs."""

from __future__ import annotations

import hashlib
import json
import threading
import time
from collections import OrderedDict
from typing import Any, Callable, Hashable


class TTLCache:
    def __init__(self, ttl_seconds: int = 3600, max_entries: int = 2048):
        self.ttl = ttl_seconds
        self.max_entries = max_entries
        self._data: OrderedDict[Hashable, tuple[float, Any]] = OrderedDict()
        self._lock = threading.Lock()
        self.hits = 0
        self.misses = 0

    def get(self, key: Hashable) -> Any | None:
        now = time.time()
        with self._lock:
            entry = self._data.get(key)
            if entry is None:
                self.misses += 1
                return None
            expires_at, value = entry
            if expires_at < now:
                self._data.pop(key, None)
                self.misses += 1
                return None
            self._data.move_to_end(key)
            self.hits += 1
            return value

    def set(self, key: Hashable, value: Any) -> None:
        with self._lock:
            self._data[key] = (time.time() + self.ttl, value)
            self._data.move_to_end(key)
            while len(self._data) > self.max_entries:
                self._data.popitem(last=False)

    def get_or_set(self, key: Hashable, factory: Callable[[], Any]) -> Any:
        cached = self.get(key)
        if cached is not None:
            return cached
        value = factory()
        if value is not None:
            self.set(key, value)
        return value

    def stats(self) -> dict[str, int]:
        with self._lock:
            return {"entries": len(self._data), "hits": self.hits, "misses": self.misses}


def stable_key(*parts: Any) -> str:
    """Deterministic cache key for mixed scalar/list payloads."""
    raw = json.dumps(parts, sort_keys=True, default=str, separators=(",", ":"))
    return hashlib.sha1(raw.encode("utf-8")).hexdigest()


# Caches are process-local. Ensembl annotations change slowly; ClinVar is the
# most volatile source, so it gets the shortest TTL.
VEP_CACHE = TTLCache(ttl_seconds=6 * 3600, max_entries=4096)
RECODER_CACHE = TTLCache(ttl_seconds=12 * 3600, max_entries=2048)
LOOKUP_CACHE = TTLCache(ttl_seconds=24 * 3600, max_entries=2048)
VARIATION_CACHE = TTLCache(ttl_seconds=6 * 3600, max_entries=2048)
CLINVAR_CACHE = TTLCache(ttl_seconds=3 * 3600, max_entries=4096)


def cache_stats() -> dict[str, dict[str, int]]:
    return {
        "vep": VEP_CACHE.stats(),
        "recoder": RECODER_CACHE.stats(),
        "lookup": LOOKUP_CACHE.stats(),
        "variation": VARIATION_CACHE.stats(),
        "clinvar": CLINVAR_CACHE.stats(),
    }
