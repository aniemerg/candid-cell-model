"""A shared ASMTL pulse connects UTP supply to dTTP feedback.

Compare DCTD disinhibition and TUT1 use across supplied UTP. Recover
one monophosphate and one PPi per triphosphate. Keep the UTP reserve
separate and count dTMP with the l01_dctd pyrimidine cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_dctd import dttp
from runs.contributions.l01_mthfr import dtmp
from runs.contributions.l02_dolichol import ump
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l06_tpk1 import utp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MafHydrolysis(Component):
    source = (
        "O95671 RHEA:28534 PMID 24210219. Human Maf-domain dTTP and "
        "UTP Km 32.7 and 41.2 micromolar, both kcat 0.7/s. Borrow "
        "equal turnover at 1/T and use 100 micromolar/U as in l10_ctps2. "
        "Assume competing substrates, cytosolic access, buffered metal "
        "and water. Restrict to dilute other pyrimidines and exclude "
        "the putative methyltransferase function."
    )
    enzyme: Stock = reads_amount(U)
    dttp: Stock = reads_amount(U)
    dtmp: Stock = reads_amount(U)
    utp: Stock = reads_amount(U)
    ump: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _t = dttp / (0.327 * U)
    _u = utp / (0.412 * U)
    _rate = turnover * enzyme / (1 + _t + _u)
    deoxy = cycle(rate=_rate * _t, per_cycle=[move(1, dttp, dtmp), form(1, ppi)], publish_extent=True)
    ribo = cycle(rate=_rate * _u, per_cycle=[move(1, utp, ump), form(1, ppi)], publish_extent=True)


active = cell.stock(cytosol, "active_asmtl_maf", U)
reaction = MafHydrolysis(enzyme=active, dttp=dttp, dtmp=dtmp, utp=utp, ump=ump, ppi=ppi)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0 * U / T, source="Optional cytosolic cohort with unknown basal delivery."),
    degradation(active, 0.05 / T, source="Borrow CTPS2 illustrative lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
