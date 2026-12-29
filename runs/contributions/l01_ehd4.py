"""Compare rapid TFRC return and Rab15 occupancy at fixed REP15.

Leave the generic diversion in l01_rab15 at zero. Each transfer
moves an intact post-iron apo-transferrin:TFRC unit. Surface release
stays with the existing rapid and slow returns. No second iron pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_rab15 import waiting
from runs.contributions.l01_tfr2 import returning1
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EhdFourSorting(Component):
    source = (
        "Q9H223 PMID 18331452 early endosomal cargo exit toward the "
        "recycling compartment. Assume early membrane EHD4 teams in a "
        "dilute ATP-dependent regime, 1/(U² T) to match rapid sorting "
        "at unit partners. Charge one effective ATP hydrolysis per "
        "carrier as for EHD1. Buffered water. Liver total abundance "
        "and hour half-lives do not calibrate active teams or T."
    )
    team: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    erc: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    rate = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=rate * team * early * atp,
                     per_cycle=[move(1, early, erc), move(1, atp, adp), form(1, pi)],
                     publish_extent=True)


team = cell.stock(cytosol, "early_endosomal_ehd4_teams", U)
parts: tuple[Component, ...] = (
    EhdFourSorting(team=team, early=returning1, erc=waiting, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(team, 0 * U / T, source="Optional assembled EHD4 cohort."),
    degradation(team, 0.05 / T, source="Assume 20 T active lifetime."),
)
start: dict[Stock, Quantity] = {team: 0 * U}
