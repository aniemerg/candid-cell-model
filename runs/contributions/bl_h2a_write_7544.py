"""Allow the implicit CPX-7544 writer to bind E2 and exchange partners.

CPX-7544 is an inferred RNF2, BMI1, CBX2 and PHC3 roster. Assume a
single functional unit of each. One initial complex represents the
previous preassembled reference. RNF2 and BMI1 liberated on release
can now serve the other PRC1 variants. A free PHC3 comes only from
dissociation. The ordering and all rates are illustrative.

In the standard cell, the original activity scales with the amount of
assembled enzyme and the ubiquitin donor is implicit. The donor-limited
cell replaces this route with a reversible encounter with charged UBE2E1
and transfer of its one ubiquitin. PMID 28073915 supports PRC1 use of
UBE2E1. Transfer to this roster and any mark-dependent access are
hypotheses. A related complex with PHC2 and CBX7 in doi:10.1038/s41594-026-01885-6
does not establish increased catalytic activity of this roster. Reading
the signal neither recruits an additional molecule nor spends the mark.
"""

from cellmodel import (
    Component, Flow, Stock, T, U, control, cycle, form, move, parameter,
    reads_amount, reads_flow, spend,
)
from runs import methylation
from runs.contributions.l07_canonical import CanonicalAssembly, pcgf4
from runs.contributions.l07_ring2 import ring2
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2e1 import charged, idle
from runs.nuclear_inventory import cell, nucleus, marked, h2a, h2aub


class FourPartnerAssembly(CanonicalAssembly):
    source = __doc__


class AssembledFraction(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    demand: Flow = reads_flow(U / T)
    adjust = control(target=demand, replace=demand.baseline * active / (1 * U))


class CanonicalTransfer(Component):
    source = __doc__
    ligase: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    basal = parameter(0.15 / (U * T), nonnegative=True)
    access = parameter(0.025 / (U * U * T), nonnegative=True)
    engage = cycle(
        rate=bind * loaded * ligase,
        per_cycle=[spend(1, loaded), spend(1, ligase), form(1, held)],
    )
    escape = cycle(
        rate=release * held,
        per_cycle=[spend(1, held), form(1, loaded), form(1, ligase)],
    )
    transfer = cycle(
        rate=(basal + access * signal) * held * site,
        per_cycle=[move(1, site, product), spend(1, held),
                   form(1, ligase), form(1, discharged)],
        publish_extent=True,
    )


cbx2 = cell.stock(nucleus, "free_cbx2", U)
phc3 = cell.stock(nucleus, "free_phc3", U)
active = cell.stock(nucleus, "rnf2_bmi1_cbx2_phc3", U)
held = cell.stock(nucleus, "prc1_7544_ube2e1_ub", U)
start = {cbx2: 0 * U, phc3: 0 * U, active: 1 * U, held: 0 * U}
assembly = FourPartnerAssembly(
    ring=ring2, pcgf=pcgf4, cbx=cbx2, phc=phc3, active=active,
    association=0.25 / (U * U * U * T), release=0.25 / T,
).named("assemble_7544")
buffered = AssembledFraction(active=active, demand=methylation.prc1.monoubiquitinate).named("scale_7544")
explicit = CanonicalTransfer(
    ligase=active, loaded=charged, held=held, discharged=idle,
    signal=marked, site=h2a, product=h2aub,
).named("charge_7544")
parts = (
    assembly, buffered,
    Access(pool=active).named("prc1_7544_active_access"),
    Access(pool=held).named("prc1_7544_held_access"),
)
