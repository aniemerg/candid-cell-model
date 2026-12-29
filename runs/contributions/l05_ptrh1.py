"""Alternative release of exposed, non-ubiquitinated nascent chains.

R03 Q86Y79 rows 522046 and 522051 (IDA). PMID 30244831, reconstituted
mammalian ribosome complexes, found that P-site accommodation with RQC
engagement protects the chain from PTRH1. Only l06_splitting.waiting is
eligible here, before l06_rqc.release binds. Earlier ribosome tagging is
distinct from ubiquitination of the nascent chain. The reserved 40S returns
with its 60S as a single initiation capacity unit. No completed protein
or ubiquitinated substrate is credited. Ignore water, protons and subsequent
fate of the released chain and uncharged tRNA.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount,
    share, spend,
)
from runs import protein_turnover as pt
from runs.contributions.l06_splitting import waiting
from runs.contributions.translation import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ExposedChainRelease(Component):
    source = (
        "Q86Y79 GO:0004045, RHEA:54448. Use a rapid equilibrium fraction of "
        "loose peptidyl-tRNAs and unsaturated encounter kinetics. Assume at "
        "full exposure 0.1 U enzyme competes with 0.1 U available RQC slots "
        "at the same initial 0.3/T rate. Both the rate and cap are synthetic."
    )
    enzyme: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    reusable: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    trna: Stock = reads_amount(U)
    # Reference stalls have no imposed exposure. Its actual frequency is unknown.
    exposed = parameter(0, within=(0, 1))
    activity = parameter(3 / (U * T), nonnegative=True)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(particle, capacity=ceiling * particle, grant=proportional)
    hydrolyze = cycle(
        rate=activity * enzyme * exposed * particle,
        per_cycle=[spend(1, particle), form(1, reusable), form(1, peptide), form(1, trna)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_ptrh1", U)
peptide = cell.stock(cytosol, "ptrh1_released_peptide", U)
trna = cell.stock(cytosol, "ptrh1_released_trna", U)
supply = pt.synthesis(active, 0.01 * U / T, source="Assume 0.01 U/T active cytosolic supply.")
loss = pt.degradation(active, 0.1 / T, source="Balance supply at the synthetic 0.1 U start.")
release = ExposedChainRelease(
    enzyme=active, particle=waiting, reusable=free, peptide=peptide, trna=trna,
)
parts: tuple[Component, ...] = (supply, loss, release)
start: dict[Stock, Quantity] = {active: 0.1 * U, peptide: 0 * U, trna: 0 * U}
