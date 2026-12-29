"""Q05195 PMID 8425218, Mad interaction with MAX. Clin Cancer
Res 15:6208 (2009) Fig 5 uses human ODC1 promoter reporters with
MAD1 and MYC. Borrow competition at the existing accessible ODC1
E-box cohort. Assume a bound MXD1:MAX pair excludes MYC until
release. No allele-specific kinetics or change to basal ODC1 supply.

Compare matched MYC and MAX with increasing nuclear MXD1. Follow
MNT occupancy and ODC1 chain pairing for putrescine production.
Count one MAX and one MXD1 in each free and bound dimer. Include
the blocked site with vacant, MNT-bound and MYC-bound elements.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l07_max_odc1 as odc
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class MadExchange(odc.mnt.MNTRepression):
    source = "Match MNT 1 T unit association and 2 T residence for MAX binding and DNA loading."


free, pair, blocked = (
    cell.stock(nucleus, name, U) for name in ("free_mxd1", "mxd1_max", "odc1_mxd1_max")
)
parts: tuple[Component, ...] = (
    MadExchange(factor=free, partner=odc.mnt.max_free, dimer=pair, open_site=odc.vacant, blocked=blocked),
    synthesis(free, 0 * U / T, source="Optional nuclear MXD1 pulse."),
    degradation(free, 0.1 / T, source="Borrow MNT free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, pair, blocked)}
