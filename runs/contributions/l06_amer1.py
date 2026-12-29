"""Q5JTC6 PMID 21304492. AMER1 couples accessible PI(4,5)P2 to
surface recruitment of Axin and kinases. Resolve the branch that
retains Axin through both transfers, feeding the same retained state
as l06_cdk14. Compare free Axin for APC capture at fixed WNT3A and
varying lipid. Count one receptor, ligand, Axin and AMER1 in each
intermediate, with one phosphate after priming and two on completion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_lgr6 import engaged
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l06_cdk14 import axin, ck1, retained
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_fbxo17 import client
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AmerRecruitment(Component):
    source = (
        "Use available lipid without inferring Wnt-induced synthesis. "
        "Assume dilute AMER1 in rapid equilibrium, half localized at "
        "1 U lipid. Lump kinase recruitment into catalytic encounters "
        "and assume release after CK1. Match l06_cdk14 1 T unit "
        "encounters and 2 T escape. Closed AMER1 pulse."
    )
    lipid: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    axin: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    gsk: Stock = reads_amount(U)
    ck: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=capture * scaffold * axin * receptor * lipid / (1 * U + lipid),
                 per_cycle=[move(1, receptor, occupied), spend(1, scaffold), spend(1, axin)])
    escape = cycle(rate=release * occupied,
                   per_cycle=[move(1, occupied, receptor), form(1, scaffold), form(1, axin)])
    prime = cycle(rate=activity * gsk * occupied * atp,
                  per_cycle=[move(1, occupied, primed), move(1, atp, adp)])
    finish = cycle(rate=activity * ck * primed * atp,
                   per_cycle=[move(1, primed, retained), move(1, atp, adp), form(1, scaffold)],
                   publish_extent=True)


free, bound, primed = (
    cell.stock(cytosol, name, U) for name in (
        "mobile_amer1", "amer1_axin_wnt3a_lrp6", "amer1_axin_wnt3a_lrp6_primed",
    )
)
parts: tuple[Component, ...] = (
    AmerRecruitment(lipid=pip2, scaffold=free, axin=axin, receptor=engaged, occupied=bound,
                    primed=primed, retained=retained, gsk=client, ck=ck1, atp=atp_c, adp=adp_c),
    # Wnt recruitment here and KEAP1 occupancy in l10_keap1_etge both draw on mobile AMER1.
    Access(pool=free).named("mobile_amer1_access"),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U, primed: 0 * U}
