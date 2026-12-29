"""Partition the existing calsarcin-2 cohort onto mobile filamin C.

Q9NP98, PMID 11171996 identifies gamma-filamin and alpha-actinin
as myozenin partners in skeletal muscle. Assume a peripheral Z-line
cohort has one accessible opportunity per FLNC dimer, spatially
separate from the sarcoglycan bridge and alternate MYOZ1 contacts.
The hepatocyte total of ~31200 copies/cell (PMID 35579278) does
not define a mobile skeletal muscle concentration.

At matched alpha-actinin vary FLNC and compare free calcineurin
and sarcoglycan reinforcement. Count one MYOZ1 and two FLNC chains
per contact. Use existing MYOZ1 supply and free turnover.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l12_actn3 import CalsarcinBinding, scaffold
from runs.contributions.l12_flnc import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FilaminCalsarcin(CalsarcinBinding):
    source = (
        "Match ACTN3 encounter 1/(U T) and residence 2 T without "
        "assuming a measured FLNC affinity."
    )


bound = cell.stock(cytosol, "myoz1_flnc_dimer", U)
parts: tuple[Component, ...] = (FilaminCalsarcin(scaffold=scaffold, partner=dimer, assembled=bound),)
start: dict[Stock, Quantity] = {bound: 0 * U}
