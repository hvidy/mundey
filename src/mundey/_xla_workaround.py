"""Avoid the JAX 0.10 XLA CPU deadlock on 2- and 3-thread pools.

jaxlib 0.10.x is the newest release that installs on Python 3.11 (0.11 needs 3.12).
It can deadlock in the XLA CPU runtime when the intra-op thread pool has 2 or 3
threads, which a 2- or 3-core machine gets: the host waits forever in
``jax.device_get`` while a compiled kernel runs (pool sizes 1, 4, 6 and 8 and
JAX 0.12 are fine). Turning off XLA's concurrency-optimized CPU scheduler avoids it.

The flag is read when JAX starts its CPU backend, so it only takes effect if it is in
``XLA_FLAGS`` before the first JAX computation in the process (importing jax is
fine); if JAX has already computed something before ``mundey`` is imported, set the
flag in the environment yourself. A per-kernel ``compiler_options`` setting does not
reach it.

This lives outside ``_precision.py`` because that file is a byte-for-byte shared
contract across ``mundey``, ``tessbkgd`` and ``halophot`` (its hash is pinned).
"""

from __future__ import annotations

import importlib.metadata
import os
import re

_CPU_SCHEDULER_FLAG = "xla_cpu_enable_concurrency_optimized_scheduler"


def _jax_release(version: str) -> tuple[int, ...]:
    parts: list[int] = []
    for piece in version.split(".")[:3]:
        match = re.match(r"\d+", piece)
        if match is None:
            break
        parts.append(int(match.group()))
    return tuple(parts)


def _xla_flags_with_cpu_scheduler_workaround(xla_flags: str | None, jax_version: str) -> str | None:
    """Return ``XLA_FLAGS`` with the small-pool deadlock workaround added, or ``None``.

    ``None`` means leave the environment alone: JAX is 0.11 or newer, or the caller
    already set the flag (to either value), which we never override.
    """
    if _jax_release(jax_version) >= (0, 11):
        return None
    current = xla_flags or ""
    if _CPU_SCHEDULER_FLAG in current:
        return None
    return f"{current} --{_CPU_SCHEDULER_FLAG}=false".strip()


def _apply_cpu_scheduler_workaround() -> None:
    try:
        jax_version = importlib.metadata.version("jax")
    except importlib.metadata.PackageNotFoundError:  # pragma: no cover
        return
    new = _xla_flags_with_cpu_scheduler_workaround(os.environ.get("XLA_FLAGS"), jax_version)
    if new is not None:
        os.environ["XLA_FLAGS"] = new


_apply_cpu_scheduler_workaround()
