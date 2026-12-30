"""Human AFTPH in a shared cytosol cohort.

Reviewed UniProtKB 2026_04, AFTPH (Q6ULP2), GGA1 (Q9UJY5).
Aftiphilin interacts with the GAE domain of the trafficking adaptor GGA1. Consider
GGA1 on the cytosolic face of the trans-Golgi after ARF recruitment. Preservation of
the ARF anchor and exclusion of other uses are assumptions. PMID 14665628, 15758025.
N-terminal evidence, AFTPH PMID 34639033 Table S1 A-431 control row 104. Detection
assigns no kinetic selectivity.

Hold one ARF-bound GGA1 while AFTPH is docked. Assume this state delays coating and
ARF turnover. Release restores the same loaded adaptor without releasing ARF.

Use both terminal forms equally. Preserve original supply, free turnover and the prior
amount of every shared pool. Occupancy and any nuclear residence protect against free
cytosolic loss. Rate and amount choices below are synthetic. See runs.joint_clients
for units and the individual balances.
"""
from cellmodel import T, U
from runs.joint_clients import connect
from runs.contributions.l11_gga1 import docked as target
from runs.contributions.bl_nta_aftph import client as aftph


parts, start = connect(
    "aftph", (
        ("AFTPH", aftph),
    ), target,
    association=0.25 / (U * T), release=2 / T,
)
