#!/usr/bin/env python3
"""Public manuscript build entry point (repository-relative paths only)."""
from __future__ import annotations

import json
import sys
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CLEARANCE = ROOT / "release" / "BTLA_PUBLICATION_CLEARANCE.md"
STATUS = "WITHHELD_PENDING_BTLA_CLEARANCE"
MANIFEST = ROOT / "manuscript" / "output" / "build_status.json"


def clearance_obtained() -> bool:
    if not CLEARANCE.exists():
        return False
    text = CLEARANCE.read_text(encoding="utf-8")
    return "Written clearance obtained? | **Yes**" in text or (
        "Written clearance obtained?: Yes" in text
    )


def main() -> int:
    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    if not clearance_obtained():
        payload = {
            "status": STATUS,
            "timestamp_utc": datetime.now(timezone.utc).isoformat(),
            "message": (
                "Written BTLA publication clearance is not recorded. "
                "Manuscript source, figures, tables and PDF are withheld from this "
                "public release. See release/BTLA_PUBLICATION_CLEARANCE.md."
            ),
            "expected_outputs": [
                "manuscript/manuscript.md",
                "manuscript/output/BTLA_GREmLN_GENIE3_manuscript.pdf",
            ],
            "repository_relative": True,
        }
        MANIFEST.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        print(STATUS)
        print(payload["message"])
        return 0

    print(
        "Clearance recorded, but the cleared manuscript assets are not yet wired "
        "into this public-code release entry point.",
        file=sys.stderr,
    )
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
