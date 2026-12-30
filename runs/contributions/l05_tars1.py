"""P26639 RHEA:24624, human TARS1 (PMID 25824639).
Use one ATP per threonine activation, buffered zinc, Mg and H+.
Assume dilute charging at the EPRS1 scale of 1/T with unit inputs.
YRDC and hepatic SDS draw from the same amino acid supply.

Carry bound GTP through eEF1A delivery as for histidine (R-HSA-156908).
Supply only a cognate Thr-limited 80S cohort diverted from existing
capacity. Each advance returns a free tRNA and accounts for one
threonine in the chain before eEF2 translocation.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_yrdc import thr
from runs.contributions.l06_pat1 import ProlineCharging
from runs.contributions.l05_his_delivery import HistidineDelivery
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l02_eef1a1 import loaded
from runs.contributions.l06_eef1b import inactive
from runs.contributions.l06_queuine import ready
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class ThrCharging(ProlineCharging):
    source = __doc__


class ThrDelivery(HistidineDelivery):
    source = __doc__


active = cell.stock(cytosol, "active_tars1", U)
free = cell.stock(cytosol, "free_trna_thr", U)
charged = cell.stock(cytosol, "charged_trna_thr", U)
bound = cell.stock(cytosol, "eef1a1_gtp_thr_trna", U)
waiting = cell.stock(cytosol, "threonine_waiting_80s", U)
# TARS1 forms a 2-chain enzyme. Mature TARS1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
tars1_assembly = homomer(
    "TARS1", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P26639 (TARS1), RHEA:24624. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
# Final delivery supplies free TARS1 chains for the assembly route.
expression_birth = expression_sources.supply(
    "TARS1", tars1_assembly.chain, 0.025 * U / T,
    source='Assume 0.5 U steady active TARS1 sites.',
    route="folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    ThrCharging(ligase=active, free=thr, empty=free, charged=charged,
                atp=atp_c, released=amp, phosphate=ppi),
    ThrDelivery(bound=bound, waiting=waiting, free=free, charged=charged,
                loaded=loaded, inactive=inactive, ready=ready, phosphate=phosphate_c),
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow EPRS1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {
    active: 0.5 * U, free: 1 * U, charged: 0 * U, bound: 0 * U, waiting: 0 * U,
}
start.update(expression_birth.start)
parts = (*parts, *tars1_assembly.parts)
start.update(tars1_assembly.start)
