"""Coated p24 return needs a free ER Q set and NRZ before uncoating.

Compare UPF1 occupancy and ER delivery after an extra NBAS pulse. Count
one NBAS per NRZ. Both tethered and inbound hold NRZ and the STX18
trio. Only tethered retains coatomer and GTP-ARF1 after docking.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l04_nbas import nbas
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NRZAssembly(Component):
    source = (
        "R-HSA-6811423 PMC1474792 RINT1-ZW10 and STX18 recruitment, "
        "PMID 19758564 COPI tethering before uncoating in yeast. "
        "Assume one NBAS per stable RINT1-ZW10 pair, retained together "
        "through multiple ER fusion cycles. Match UPF1 unit binding "
        "and assume 2/T NBAS access. In l11_p24 use one tether and "
        "one Q set per carrier with unit-input 1/T docking. Hepatocyte "
        "coat totals cannot establish available ER tethers."
    )
    scaffold: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(scaffold, capacity=limit * scaffold, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=association * scaffold * pair,
                     per_cycle=[move(1, scaffold, complexed), spend(1, pair)], publish_extent=True)


pair = cell.stock(cytosol, "er_rint1_zw10", U)
nrz = cell.stock(cytosol, "er_available_nrz", U)
tethered = cell.stock(cytosol, "er_nrz_q_copi_p24", U)
parts: tuple[Component, ...] = (NRZAssembly(scaffold=nbas, pair=pair, complexed=nrz),)
# One resident complex per starting ready Q trio. Additional assembly optional.
start: dict[Stock, Quantity] = {pair: 0 * U, nrz: 1 * U, tethered: 0 * U}
