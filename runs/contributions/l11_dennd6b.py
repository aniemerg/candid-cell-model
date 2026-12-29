"""Vary DENND6B at fixed DENND6A and compare surface ADAM10
with RUFY1 recruitment. At low GTP count trapped Rab14 in both
Rab and DENND6B totals. Only GDP release frees nucleotide.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dennd5a import RabThirtyNineExchange
from runs.contributions.l11_rab14 import inactive, active, gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RecyclingExchange(RabThirtyNineExchange):
    source = (
        "Q8NEG7 PMID 22595670 FAM116B in vitro exchange on Rab14. "
        "Assume access to the same recycling domain as DENND6A. "
        "Resolve GDP release and GTP capture at DENND5A illustrative "
        "1/(U T) per step. Ignore weaker Rab35 activity. Retain the "
        "bound GEF while nucleotide-free and reuse existing Rab14 reset."
    )


gef = cell.stock(cytosol, "recycling_endosome_dennd6b", U)
empty = cell.stock(cytosol, "dennd6b_nucleotide_free_rab14", U)
parts: tuple[Component, ...] = (
    RecyclingExchange(gef=gef, resting=inactive, empty=empty, active=active, gdp=gdp, gtp=gtp).named("dennd6b_recyclingexchange"),
    Access(pool=inactive).named("rab14_gdp_access"),
    synthesis(gef, 0 * U / T, source="Optional endosome-localized DENND6B cohort."),
    degradation(gef, 0.1 / T, source="Borrow DENND6A 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {gef: 0 * U, empty: 0 * U}
