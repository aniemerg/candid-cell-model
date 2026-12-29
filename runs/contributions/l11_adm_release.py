"""Endothelial pulse. Compare receptor occupancy and Gs exchange
with the same granule load and different pre-opened PIEZO1 amounts.
Sum regulated and constitutive departures from one PAM product pool.
No second charge for channel calcium or peptide maturation.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_pam import mature, ligand
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_piezo1 import opened, bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RegulatedRelease(Component):
    source = (
        "R-HSA-9861331 PMID 31205027 PIEZO1-dependent endothelial "
        "adrenomedullin secretion. Use open channel times available "
        "extracellular calcium as a local entry proxy. Assume 1 U² "
        "midpoint and 1/T maximal commitment, matching constitutive "
        "PAM release at unit inputs. Pool terminal transit at 0.5/T "
        "after channel adaptation. No direct channel-granule binding."
    )
    channel: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    response = parameter(1 / T, nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    _input = channel * calcium
    commit = flow(source=stored, target=primed, rate=response * stored * _input / (1 * U * U + _input))
    release = flow(source=primed, target=outside, rate=transit * primed, publish_total=True)


primed = cell.stock(cytosol, "endothelial_committed_amidated_adm", U)
parts: tuple[Component, ...] = (
    RegulatedRelease(channel=opened, calcium=bath, stored=mature, primed=primed, outside=ligand),
    Access(pool=mature).named("mature_adm_access"),
)
start: dict[Stock, Quantity] = {primed: 0 * U}
