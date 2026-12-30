"""Multi-construct cloning campaign schema and deterministic parallel execution engine.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.pipeline.engine import run_campaign
from nuklain.pipeline.schema import (
    NKLPLAN_SCHEMA_VERSION,
    AssemblyConfig,
    BackbonePrepConfig,
    CampaignConstructSummary,
    CampaignInputs,
    CampaignPlan,
    CampaignPrimerRow,
    CampaignResult,
    InFrameCheckConfig,
    OutputsConfig,
    PrimerSettingsConfig,
    load_campaign_plan,
    loads_campaign_plan,
)

__all__ = [
    "NKLPLAN_SCHEMA_VERSION",
    "AssemblyConfig",
    "BackbonePrepConfig",
    "CampaignConstructSummary",
    "CampaignInputs",
    "CampaignPlan",
    "CampaignPrimerRow",
    "CampaignResult",
    "InFrameCheckConfig",
    "OutputsConfig",
    "PrimerSettingsConfig",
    "load_campaign_plan",
    "loads_campaign_plan",
    "run_campaign",
]
