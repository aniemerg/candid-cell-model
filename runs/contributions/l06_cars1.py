"""Follow cysteine diverted from GCL and uncharged RNA available to NSUN6.
Count charged and ternary forms in sulfur and tRNA totals. Preserve methyl status.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l01_nsun6 import bare, marked
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l06_cth import cysteine
from runs.contributions.l06_iars1 import TernaryRecruitment
from runs.contributions.l02_eef1a1 import loaded
from cellmodel import cycle, move, spend, form
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class CysAccess(Component):
    source = "Assume 2/T access to cysteine and unmodified tRNA."
    amino: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    supply = share(amino, capacity=ceiling * amino, grant=proportional)
    acceptor = share(substrate, capacity=ceiling * substrate, grant=proportional)


active = cell.stock(cytosol, "active_cars1", U)
first = cell.stock(cytosol, "cys_trna_cys_c72", U)
second = cell.stock(cytosol, "cys_trna_cys_m5c72", U)
bound_first = cell.stock(cytosol, "eef1a1_gtp_cys_c72", U)
bound_second = cell.stock(cytosol, "eef1a1_gtp_cys_m5c72", U)


class CysCharging(Component):
    source = (
        "R-HSA-379887, P49589 PMID 11347887 recombinant human cytosolic "
        "CysRS. tRNA Km 1.4 micromolar, assume 1 U tRNA = 1 micromolar. "
        "18000 pmol/s/mg at assumed 85 kDa gives 1.53/s per chain. "
        "Use illustrative 1.53/T, no time calibration. Assume both C72 "
        "forms compete equally and ATP and Cys half responses of 1 U."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    methyl: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(1.53 / T, nonnegative=True)
    _rate = (turnover * enzyme * amino / (1 * U + amino) * atp / (1 * U + atp)
             / (1.4 * U + plain + methyl))
    charge = cycle(rate=_rate * plain, per_cycle=[move(1, plain, one), spend(1, amino),
                   move(1, atp, amp), form(1, ppi)], publish_extent=True)
    charge_marked = cycle(rate=_rate * methyl, per_cycle=[move(1, methyl, two), spend(1, amino),
                          move(1, atp, amp), form(1, ppi)], publish_extent=True)


# CARS1 forms a 2-chain enzyme. Mature CARS1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
cars1_assembly = homomer(
    "CARS1", cytosol, active, ((1, 1, 2),),
    particles=False, association=0.5 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P49589 (CARS1), RHEA:17773. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
# Final delivery supplies free CARS1 chains for the assembly route.
expression_birth = expression_sources.supply(
    "CARS1", cars1_assembly.chain, 0.025 * U / T,
    source='Assume 0.5 U CARS1 steady abundance.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    CysAccess(amino=cysteine, substrate=bare),
    CysCharging(enzyme=active, amino=cysteine, plain=bare, methyl=marked, one=first,
                two=second, atp=atp_c, amp=amp, ppi=ppi),
    TernaryRecruitment(charged=first, factor=loaded, bound=bound_first).named("present_cys_c72"),
    TernaryRecruitment(charged=second, factor=loaded, bound=bound_second).named("present_cys_m5c72"),
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow WARS1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {
    active: 0.5 * U, first: 0 * U, second: 0 * U, bound_first: 0 * U, bound_second: 0 * U,
}
start.update(expression_birth.start)
parts = (*parts, *cars1_assembly.parts)
start.update(cars1_assembly.start)
