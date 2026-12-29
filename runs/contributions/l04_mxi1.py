"""Human MXI1:MAX competition at MYC recognition elements
(PII 009286749390662A), mouse strong repressor isoform and SIN3
contact (doi:10.1016/0092-8674(95)90356-9). Assume binding to
the existing ODC1 E-box and transfer the contact to a compatible
human SIN3B:HDAC1 set. Model exclusion of MYC by DNA occupancy
and stabilization until cofactor release. No target-specific K27
activity inferred. Follow free SIN3B for bulk chromatin docking.

Compare equal MYC and MAX with varying nuclear MXI1-SR for ODC1
chain supply and putrescine flux. Count one MAX and MXI1 in pair,
bound and retained, one E-box in both promoter states and one
corepressor set only in retained. Use MNT turnover for free MXI1.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l07_max_odc1 as odc, l07_sin3b as core
from runs.contributions.l07_ctbp import CtBPContact
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class MxiExchange(odc.mnt.MNTRepression):
    source = "Borrow MNT 1/(U T) contact and 2 T dwell as for MXD1."


free, pair, bound, retained = states = tuple(cell.stock(nucleus, k, U) for k in (
    "free_mxi1_sr", "mxi1_max", "odc1_mxi1_max", "odc1_mxi1_max_sin3b",
))
parts: tuple[Component, ...] = (
    MxiExchange(factor=free, partner=odc.mnt.max_free, dimer=pair, open_site=odc.vacant, blocked=bound),
    Access(pool=bound).named("mxi1_site_access"),
    # Borrow the same unit encounter and 2 T mean residence for SIN3B recruitment.
    CtBPContact(reader=core.free, free=bound, bound=retained).named("mxi1_sin3b"),
    synthesis(free, 0 * U / T, source="Optional nuclear MXI1-SR supply."),
    degradation(free, 0.1 / T, source="Borrow MNT free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
