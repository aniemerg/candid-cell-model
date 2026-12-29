"""Optional SUMO-dependent increment in productive ER-alpha dimers.

Supply a ligand-bound but low-activity cohort in addition to any already
active ESR1 input. Compare TFF1 induction and NAB1 licensing at equal
charged UBC9 with and without PIAS1. The cumulative transfer extent counts
retained SUMO1 tags across the added free, bound and p300-engaged dimers.
Use a short pulse before deconjugation. Existing basal activity is unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l04_esr1 import esr1
from runs.contributions.l09_arf import charged, free
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class ReceptorLicensing(Component):
    source = (
        "Reactome R-HSA-4090408. PMID 15961505 identifies PIAS1 and "
        "PIAS3 ligases and reduced estrogen-dependent reporter activity "
        "when hinge modification is impaired. Select PIAS1 alone. Assume "
        "one SUMO1 on either partner licenses the incremental dimer for "
        "the existing TFF1 cycle. This binary limit omits conjugation-"
        "independent coactivation. Use SUMO1-loaded UBC9 in l09_arf and "
        "borrow its effective unit-input transfer rate of 1 U/T."
    )
    ligase: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    tag = cycle(rate=transfer * ligase * precursor * loaded,
                per_cycle=[move(1, precursor, productive), move(1, loaded, spent)],
                publish_extent=True)


pias1 = cell.stock(nucleus, "active_pias1", U)
precursor = cell.stock(nucleus, "estradiol_esr1_dimers_pending_sumo1", U)
license_er = ReceptorLicensing(ligase=pias1, precursor=precursor, productive=esr1,
                               loaded=charged, spent=free)
parts: tuple[Component, ...] = (
    license_er,
    synthesis(pias1, 0.1 * U / T, source="Assume replacement at unit PIAS1 abundance."),
    degradation(pias1, 0.1 / T, source="Borrow illustrative 10 T nuclear lifetime of l09_arf."),
)
start: dict[Stock, Quantity] = {pias1: 1 * U, precursor: 0 * U}
