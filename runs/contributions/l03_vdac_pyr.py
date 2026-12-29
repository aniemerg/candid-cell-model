"""Reactome R-HSA-9012374, P21796. Use the open VDAC1 stock
for passive exchange with the same IMS convention as chloride.
At low pore load borrow OuterPore mixing (2/T exit at unit pore,
0.1 accessible volume fraction). Assume negligible competition
with chloride and omit cargo-specific gating. MPC kinetics retain
their illustrative amount scale now referenced to local substrate.
Other ketoacids still equilibrate rapidly across the outer membrane.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_vdac1 import OuterPore, channel
from runs.contributions.l03_pdk4 import ims_pyruvate, pyruvate
from runs.contributions.l09_turnover import Access


parts: tuple[Component, ...] = (
    OuterPore(channel=channel, bulk=pyruvate, local=ims_pyruvate).named("vdac1_pyruvate"),
    Access(pool=ims_pyruvate).named("ims_pyruvate_access"),
)
# At equal bulk pyruvate compare carrier uptake and PDC turnover.
# Net pore influx less net inner transport equals local accumulation.
start: dict[Stock, Quantity] = {ims_pyruvate: 0 * U}
