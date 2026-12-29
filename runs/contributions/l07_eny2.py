"""Cytoplasmic ATXN7L3B competes with nuclear SAGA DUB assembly for ENY2.

Q96GX2 IPI 612328, PMID 27601583. PMC5086525 reports compartmental
partition and reduced nuclear H2B deubiquitination with cytoplasmic
capture. Model a closed ENY2 pulse, not total cellular expression.
Use one assembly unit per partner. Pool ATXN7L3 and other nuclear
partners with USP22. Assume intact catalytic sets require ENY2.

Supply 1 U cytoplasmic ENY2 and a free ubiquitin pulse as in l09_ube2a.
Compare 0 and 1 U cytoplasmic ATXN7L3B via nuclear ENY2, active complex
and net H2BK120ub. Released ubiquitin returns to the writer's reservoir.
Each completed removal restores a K120 site. H2AK119, H2BK34 and SAGA
acetyltransferase are distinct. No acetyl donor use by this reaction.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions import l09_ube2a as h2b
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_yaf2 import Yaf2Recruitment
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Eny2Exchange(Component):
    source = "PMC5086525. Assume bidirectional exchange of free ENY2 on a 1 T timescale."
    cyt: Stock = reads_amount(U)
    nuc: Stock = reads_amount(U)
    entry = parameter(1 / T, nonnegative=True)
    exit_rate = parameter(1 / T, nonnegative=True)
    enter = flow(source=cyt, target=nuc, rate=entry * cyt)
    leave = flow(source=nuc, target=cyt, rate=exit_rate * nuc)


class Eny2Binding(Yaf2Recruitment):
    source = "Q96GX2. Match both encounters at unit inputs with 1 T binding and 2 T residence."


class H2bRemoval(Component):
    source = (
        "PMC5086525. Borrow PR-DUB's 0.2/T scale at 1 U active enzyme. "
        "Buffer water and assume rapid nucleocytosolic ubiquitin exchange."
    )
    enzyme: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    activity = parameter(0.2 / (U * T), nonnegative=True)
    erase = cycle(
        rate=activity * enzyme * marked,
        per_cycle=[spend(1, marked), form(1, site), form(1, ub)],
        publish_extent=True,
    )


cyt = cell.stock(cytosol, "available_eny2", U)
nuc = cell.stock(nucleus, "available_eny2", U)
decoy = cell.stock(cytosol, "atxn7l3b", U)
held = cell.stock(cytosol, "atxn7l3b_eny2", U)
module = cell.stock(nucleus, "usp22_atxn7l3_sets", U)
active = cell.stock(nucleus, "eny2_saga_dub", U)
start: dict[Stock, Quantity] = {
    cyt: 0 * U, nuc: 0 * U, decoy: 0 * U, held: 0 * U, module: 1 * U, active: 0 * U,
}
exchange = Eny2Exchange(cyt=cyt, nuc=nuc)
capture = Eny2Binding(available=cyt, complex_site=decoy, recruited=held).named("hold_eny2")
assembly = Eny2Binding(available=nuc, complex_site=module, recruited=active).named("assemble_usp22")
hydrolysis = H2bRemoval(enzyme=active, marked=h2b.marked, site=h2b.site, ub=ubiquitin)
parts: tuple[Component, ...] = (
    exchange, capture, assembly, hydrolysis,
    pt.synthesis(module, 0.05 * U / T, source="Assume nuclear supply balances initial loss."),
    pt.degradation(module, 0.05 / T, source="Borrow UBE2A lifetime for available sets."),
    RemodelerAccess(pool=module).named("usp22_access"),
    RemodelerAccess(pool=cyt).named("cyt_eny2_access"),
    RemodelerAccess(pool=nuc).named("nuc_eny2_access"),
)
