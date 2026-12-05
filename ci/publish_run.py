#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""ci/publish_run.py — bundle the fingerprints measured on this runner.

Writes ``ci/last_ubuntu_run.json``: one small, human-readable record of what the
GitHub-hosted runner actually computed, so the numbers stay checkable without
authenticated access to the Actions log.  The workflow commits it to the
``ci-fingerprints`` branch.
"""
from __future__ import annotations

import datetime as _dt
import json
import os
import platform
import sys
from pathlib import Path

CI = Path(__file__).resolve().parent


def load(name: str) -> dict | None:
    p = CI / name
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception as exc:  # pragma: no cover - defensive
        return {"error": f"{type(exc).__name__}: {exc}"}


def main() -> int:
    rec = {
        "run": {
            "run_id": os.getenv("GITHUB_RUN_ID"),
            "sha": os.getenv("GITHUB_SHA"),
            "repository": os.getenv("GITHUB_REPOSITORY"),
            "workflow": os.getenv("GITHUB_WORKFLOW"),
            "recorded_utc": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
        },
        "runner": {
            "os": platform.platform(),
            "machine": platform.machine(),
            "python": platform.python_version(),
        },
        "pinned_kernel_1_thread": load("out_pinned.json"),
        "default_dispatch": load("out_default.json"),
    }
    out = CI / "last_ubuntu_run.json"
    out.write_text(json.dumps(rec, indent=2, sort_keys=True), encoding="utf-8")
    for key in ("pinned_kernel_1_thread", "default_dispatch"):
        node = rec[key] or {}
        print(f"{key}: floor={node.get('floor_mean_hex')} "
              f"split={node.get('split_pearson_hex')} cos={node.get('cos_sha256')}")
    print(f"[OK] wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
