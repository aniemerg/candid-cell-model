"""At fixed 3M ligase and KANK1 sites vary ELKS. Compare LL5beta
turnover and terminal dimer maturation. ELKS holds one LL5beta and
CLASP2 in both states. Only the terminal complex also retains two
tubulin dimers. Recycle the intact cortical set after maturation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_phldb2 import docked, Ll5Retention
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_kank1 import tethered
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_tuba1b import interface, tip, sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ElksContact(SkaPairing):
    source = (
        "Q8IUD2 PMID 16824950 HeLa and fibroblast ELKS:LL5beta "
        "complexes support CLASP accumulation. Assume one ERC1 "
        "contact holds docked CLASP2 until ELKS leaves. Retain "
        "basal LL5beta activity. Borrow 1/(U T) recruitment and "
        "0.5/T escape. Liver half-lives do not calibrate this pulse."
    )


free, cluster, protected = (cell.stock(cytosol, name, U) for name in
    ("available_erc1", "elks_phldb2_clasp2", "elks_phldb2_clasp2_terminal_pair"))
parts: tuple[Component, ...] = (
    ElksContact(first=free, second=docked, pair=cluster),
    Access(pool=cluster).named("elks_ll5_access"),
    Ll5Retention(cortex=tethered, free=cluster, exposed=interface, protected=protected,
                 terminal=tip, mature=sites, pi=phosphate_c).named("elks_ll5_retention"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, cluster, protected)}
