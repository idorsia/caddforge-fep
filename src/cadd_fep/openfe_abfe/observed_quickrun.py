"""Private observational launcher; all CLI/scientific behavior stays in OpenFE."""

from __future__ import annotations

import logging
import math
import os
import sys
from contextlib import ExitStack
from pathlib import Path

from caddforge.core.engine_progress import EngineTelemetry

from .progress import (
    INTERVAL_ENV,
    INVOCATION_ENV,
    PATH_ENV,
    compatibility_reason,
    qualified_observation,
)


def main() -> None:
    from openfecli.cli import main as openfe_main

    path = os.environ.get(PATH_ENV)
    reason = compatibility_reason()
    try:
        interval = float(os.environ.get(INTERVAL_ENV, "5"))
        if not math.isfinite(interval) or interval <= 0:
            raise ValueError("Invalid telemetry interval")
    except ValueError:
        interval, reason = 5, "Invalid telemetry interval"
    writer = EngineTelemetry(
        Path(path) if path else None, os.environ.get(INVOCATION_ENV, ""), interval
    )
    with ExitStack() as stack:
        if reason is None and path:
            try:
                stack.enter_context(qualified_observation(writer))
            except Exception:
                logging.getLogger(__name__).exception(
                    "Observer unavailable; running unchanged OpenFE CLI"
                )
        else:
            logging.getLogger(__name__).warning(
                "OpenFE ETA unavailable: %s", reason or "Telemetry not requested"
            )
        openfe_main(args=sys.argv[1:], prog_name="openfe")


if __name__ == "__main__":
    main()
