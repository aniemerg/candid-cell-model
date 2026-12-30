"""Trace CMP exported by the Golgi antiporter through two cytosolic routes.

Compare CMPK1 CDP formation and UCK1 cytidine salvage with hydrolysis
off. Each recovered cytidine costs one ATP. Count cytidine, CMP and
CDP plus onward fluxes in the cytidine balance. Pi release equals
nucleotidase extent.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l04_dcps import m7gmp
from runs.contributions.l06_st6galnac2 import cytosolic_cmp
from runs.contributions.l09_uck1 import SalvageKinase, uck1, cmpk1
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_srd5a3 import cdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class CmpRemoval(Component):
    source = (
        "Q9H0P0 RHEA:29367. Select cytosolic form. Reported CMP Km "
        "66 micromolar (PMID 15968458) and 80 at 37 C (PMID 24603684). "
        "Assume 100 micromolar per U, use 0.8 U midpoint and 1/T "
        "turnover to match the other kinases. Assume buffered water "
        "and two unit demands. The same enzyme also hydrolyses m7GMP, "
        "at a measured Km of 15 micromolar (PMID 24603684), so that "
        "cap product competes for its one magnesium active site (PMID "
        "17405878) and raises the apparent CMP midpoint in proportion. "
        "That branch is in l05_nt5c3a_cap. PMID 11306702 supports UCK1 cytidine "
        "activity. Reuse UCK1 and CMPK1 dilute uridine rate scales "
        "for their cytidine counterparts without allosteric feedback."
    )
    enzyme: Stock = reads_amount(U)
    cmp: Stock = reads_amount(U)
    cytidine: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    cap_half = parameter(0.15 * U, within=(0.001, 1000))
    access = share(cmp, capacity=ceiling * cmp, grant=proportional)
    cleave = cycle(rate=turnover * enzyme * cmp
                   / (cmp + 0.8 * U * (1 + cap / cap_half)),
                   per_cycle=[move(1, cmp, cytidine), form(1, pi)], publish_extent=True)


enzyme = cell.stock(cytosol, "active_nt5c3a", U)
cytidine = cell.stock(cytosol, "cytidine", U)
route = CmpRemoval(enzyme=enzyme, cmp=cytosolic_cmp, cytidine=cytidine, cap=m7gmp, pi=phosphate_c)
salvage = SalvageKinase(enzyme=uck1, acceptor=cytidine, product=cytosolic_cmp,
                        donor=atp_c, spent=adp_c).named("uck1_cytidine")
charge = SalvageKinase(enzyme=cmpk1, acceptor=cytosolic_cmp, product=cdp,
                       donor=atp_c, spent=adp_c).named("cmpk1_cmp")
# NT5C3A (UniProt Q9H0P0, RHEA:29367) supplies the cytosol pool read by CmpRemoval.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "NT5C3A", enzyme, 0.05 * U / T,
    source='Assume balanced unit nucleotidase.',
    route="rapid", existing_message=False,
)
loss = degradation(enzyme, 0.05 / T, source="Borrow UCK1 illustrative 20 T lifetime.")
parts: tuple[Component, ...] = (route, salvage, charge, *expression_birth.parts, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U, cytidine: 0 * U}
start.update(expression_birth.start)
