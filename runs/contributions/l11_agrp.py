"""Compare alpha-MSH occupancy and Gs loading with and without
producer ER pro-AGRP at fixed PCSK1. The receiver uses only the shared
external boundary. Track one C-terminal domain through all cargo
states including MC4R occupancy, one residual fragment per cleavage,
and one channel of COPII capacity per loaded precursor.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_mc4r import surface
from runs.contributions.l02_trh import pc1
from runs.contributions.l05_progip import ProGipProcessing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, free
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AgrpMaturation(ProGipProcessing):
    source = (
        "O00253 PMID 16384863 PC1/3 processing in hypothalamic "
        "extracts and cellular assays. Select the mature C-terminal "
        "product after signal removal and ER entry. Assume shared "
        "COPII export, PCSK1 saturation as for TRH and 2 T effective "
        "granule release as for proGIP. Buffer water and any trimming."
    )


class Mc4Block(InhibitorBinding):
    source = (
        "PMID 16384863 mature AGRP antagonism of MC4R. Assume one "
        "occupied receptor prevents alpha-MSH binding. Borrow 1 T "
        "unit encounter and 2 T inhibitory residence. Omit constitutive "
        "receptor activity, extracellular peptide loss and other targets."
    )


er, loaded, outbound, golgi, granule, residual, outside, held = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "proagrp_er", "proagrp_copii", "proagrp_outbound", "proagrp_golgi",
        "agrp_granule", "proagrp_residual", "extracellular_agrp", "mc4r_agrp",
    )
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("proagrp_export"),
    AgrpMaturation(precursor=golgi, enzyme=pc1, mature=granule, residual=residual, outside=outside),
    Access(pool=surface).named("surface_mc4r_access"),
    Mc4Block(inhibitor=outside, partner=surface, bound=held),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
