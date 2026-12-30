"""P54750 308743 and 308748 (PMID 8557689), UniProt P54750
Function, higher efficiency for cGMP than cAMP. Isolate cGMP hydrolysis
with water and divalent metals buffered. Assume intact calmodulin is
abundant, with fast calcium-dependent activation. Exclude oxidatively
damaged calmodulin. Follow newly formed GMP through guanylate kinase
(UniProt Q16774, ATP + GMP to ADP + GDP) into shared free GDP.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_cyclase import cgmp, gdp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CyclicGMPRecovery(Component):
    source = (
        "Assume 10 percent basal activity and half activation at 1 U Ca. "
        "Low substrate regime with 1 T hydrolysis and 2 T phosphorylation "
        "times at unit enzyme, saturating calcium and unit ATP."
    )
    pde: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    cyclic: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    _active = pde * (0.1 + 0.9 * signal / (signal + 1 * U))
    hydrolyze = flow(source=cyclic, target=mono, rate=turnover * _active * cyclic, publish_total=True)
    phosphorylate = cycle(rate=transfer * kinase * mono * atp,
                          per_cycle=[spend(1, mono), spend(1, atp), form(1, di), form(1, adp)],
                          publish_extent=True)


pde1a = cell.stock(cytosol, "competent_pde1a", U)
guk1 = cell.stock(cytosol, "active_guk1", U)
gmp = cell.stock(cytosol, "gmp", U)
recovery = CyclicGMPRecovery(pde=pde1a, kinase=guk1, signal=calcium, cyclic=cgmp,
                             mono=gmp, di=gdp, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (recovery, *(
    part for enzyme in (pde1a, guk1) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume steady cytosolic enzyme delivery."),
        degradation(enzyme, 0.05 / T, source="Borrow illustrative 20 T HPGD lifetime."),
    )
))
# Match unit cyclase capacity. Count only GMP generated in this interval.
start: dict[Stock, Quantity] = {pde1a: 1 * U, guk1: 1 * U, gmp: 0 * U}


# GUK1 (UniProt Q16774, RHEA:20780) supplies the cytosol pool read by CyclicGMPRecovery.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "GUK1", guk1, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
