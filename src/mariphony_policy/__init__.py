"""Conservation and regulatory engineering tools for the Mariphony ecosystem.

The package provides four modules:

* :mod:`mariphony_policy.thresholds` - versioned multi-taxa acoustic
  impact rulebook covering pressure, particle motion, and chronic
  communication-space masking.
* :mod:`mariphony_policy.maritime` - dynamic whale-safe routing and
  slow-down engine built on ``mariphony-spec`` annotations and
  ``mariphony-physics`` propagation.
* :mod:`mariphony_policy.eia` - automated EIA and marine protected area
  acoustic zoning reports rendered as Markdown and print-ready HTML.
* :mod:`mariphony_policy.restoration` - calibrated reef acoustic
  enrichment planning and BACI statistical tracking.
"""

from mariphony_policy.eia import generate_eia_report
from mariphony_policy.maritime import plan_slowdown_corridor
from mariphony_policy.restoration import plan_enrichment, track_baci
from mariphony_policy.thresholds import (
    RULEBOOK_VERSION,
    AcousticExposure,
    evaluate_exposure,
)

__version__ = "0.1.0"

__all__ = [
    "RULEBOOK_VERSION",
    "AcousticExposure",
    "__version__",
    "evaluate_exposure",
    "generate_eia_report",
    "plan_enrichment",
    "plan_slowdown_corridor",
    "track_baci",
]
