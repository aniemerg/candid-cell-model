"""In a neuronal pulse compare ER GluA2 selection by Rab39B and
DNM3-zone surface return with the same finite PICK1 supply. Count
retained in endosomal receptor and PICK1 totals, sorting in the latter.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_dnm3 import internal
from runs.contributions.l12_rab39b import adaptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpineRetention(SkaPairing):
    source = (
        "Q9NRD5 PMID 17555774 cultured neurons, retention of "
        "intracellular GluR2 by PICK1. Assume one accessible tail "
        "captures one effective PICK1 unit after entry. Allow only "
        "unbound receptor to recycle. Assume rapid PICK1 exchange "
        "between ER and spine with permissive endosomal curvature. "
        "Use DNM3 zone 1/(U T) pairing. The earlier 0.5/T escape "
        "averaged over NSF. Keep 0.1/T spontaneous escape here, "
        "assumed, and leave NSF-driven release to l11_nsf_glua2, "
        "which restores 0.5/T at 1 U NSF and 1 U ATP. No change to "
        "scission kinetics."
    )


retained = cell.stock(cytosol, "spine_pick1_endosomal_glua2", U)
parts: tuple[Component, ...] = (
    Access(pool=internal).named("glua2_spine_return_access"),
    Access(pool=adaptor).named("pick1_sorting_or_retention"),
    SpineRetention(first=adaptor, second=internal, pair=retained, off=0.1 / T),
    # The retained pair is drawn by spontaneous escape and by NSF in l11_nsf_glua2.
    Access(pool=retained).named("pick1_glua2_release_access"),
)
start: dict[Stock, Quantity] = {retained: 0 * U}
