"""WNK4 Q96J92 RHEA:46608. PMID 26422504 kinase assays and
mammalian cells support chloride inhibition of WNK4 signaling. PMID
18270262 identifies three SPAK sites on human NCC, Thr46/55/60.
Assume these form a fully activated cohort. Each SPAK priming costs
one ATP and each NCC activation three, with Mg and H buffered.

Compare NCC uptake at fixed resting SPAK and NCC with a WNK4 pulse
and without it. Inward NCC flux raises chloride, suppressing further
priming, and provides pump substrate. Existing WNK3 shares both SPAK
states. Count retired active proteins in the phosphate balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_slc6a14 import chloride_in
from runs.contributions.l08_wnk3 import idle, kinase
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_ncc import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChlorideFeedback(Component):
    source = (
        "Assume rapid inhibitory occupancy at 1 U cytosolic chloride "
        "and negligible ligand depletion. Borrow WNK3 initial-rate "
        "scales and lump successive NCC marks at a third of the single "
        "transfer rate. Short pulse before phosphatase recovery."
    )
    wnk: Stock = reads_amount(U)
    chloride: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    spak: Stock = reads_amount(U)
    dormant: Stock = reads_amount(U)
    ncc: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    inhibition = parameter(1 * U, within=(0.001, 1000))
    priming = parameter(1 / (U * U * T), nonnegative=True)
    marking = parameter((1 / 3) / (U * U * T), nonnegative=True)
    _available = wnk * inhibition / (inhibition + chloride)
    prime = cycle(rate=priming * _available * resting * atp,
                  per_cycle=[move(1, resting, spak), move(1, atp, adp)], publish_extent=True)
    activate = cycle(rate=marking * spak * dormant * atp,
                     per_cycle=[move(1, dormant, ncc), move(3, atp, adp)], publish_extent=True)


wnk = cell.stock(cytosol, "competent_wnk4", U)
dormant = cell.stock(cytosol, "unmarked_apical_slc12a3", U)
route = ChlorideFeedback(wnk=wnk, chloride=chloride_in, resting=idle, spak=kinase,
                         dormant=dormant, ncc=active, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route,
    Access(pool=dormant).named("unmarked_ncc_access"),
    *(synthesis(p, 0 * U / T, source="Optional distal tubule pulse.") for p in (wnk, dormant)),
    *(degradation(p, 0.05 / T, source="Borrow NCC 20 T lifetime.") for p in (wnk, dormant)),
)
start: dict[Stock, Quantity] = {wnk: 0 * U, dormant: 0 * U}
