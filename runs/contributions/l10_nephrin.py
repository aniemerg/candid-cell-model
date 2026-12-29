"""R-HSA-373747. Conditional podocyte junction signaling.

Count available NCK motifs on clustered NPHS1 dimers associated with
KIRREL, up to three per nephrin tail (Y1176, Y1193, Y1217). One ATP
per tyrosine, no requirement to fill all sites before NCK1 can bind.
PMID 16543952 supports nephrin engagement, Src kinase activation,
Nck recruitment and local actin polymerization. Assume an accessible
N-WASP reserve as for CDC42. Follow Arp2/3 into existing ACTB growth.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l01_arp as arp
from runs.contributions.destinations import filament
from runs.contributions.l01_cdgap import Cdc42BranchRecruitment
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NephrinMotif(Component):
    source = (
        "PMID 15579503 assigns FYN. Assume one phosphorylation per T "
        "at unit inputs and reversible SH2 docking with 1 U dissociation "
        "scale and 1 T residence. Ignore site differences and phosphate "
        "removal during the brief recruitment pulse."
    )
    kinase: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    phospho: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    mark = cycle(
        rate=turnover * kinase * sites * atp,
        per_cycle=[move(1, sites, phospho), move(1, atp, adp)],
        publish_extent=True,
    )
    bind = cycle(
        rate=capture * phospho * adaptor,
        per_cycle=[move(1, phospho, occupied), spend(1, adaptor)],
    )
    unbind = cycle(
        rate=off * occupied,
        per_cycle=[move(1, occupied, phospho), form(1, adaptor)],
    )


class NephrinBranchRecruitment(Cdc42BranchRecruitment):
    source = (
        "Assume an NCK1-bound motif has the same effective N-WASP "
        "recruitment as one active CDC42 at permissive lipid availability. "
        "Ignore cooperative clustering beyond initial junction engagement."
    )


fyn = cell.stock(cytosol, "junction_active_fyn", U)
sites = cell.stock(cytosol, "nphs1_kirrel_nck_motifs", U)
phospho = cell.stock(cytosol, "nphs1_pY_motifs", U)
nck1 = cell.stock(cytosol, "free_nck1", U)
bound = cell.stock(cytosol, "nphs1_pY_nck1", U)
signal = NephrinMotif(
    kinase=fyn, sites=sites, phospho=phospho, adaptor=nck1, occupied=bound,
    atp=atp_c, adp=adp_c,
)
recruit = NephrinBranchRecruitment(signal=bound, sides=filament, mobile=arp.free, bound=arp.bound)
parts: tuple[Component, ...] = (
    signal, recruit,
    synthesis(fyn, 0 * U / T, source="Initial active FYN pulse only at engaged junctions."),
    degradation(fyn, 0.1 / T, source="Borrow ARHGAP31 illustrative lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (fyn, sites, phospho, nck1, bound)}
