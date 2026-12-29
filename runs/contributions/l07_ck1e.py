"""Choose the cytosolic CK1epsilon to PER2 degradation branch.

R-HSA-9909369 motivates CK1 family phosphorylation, but its transport
complex does not identify the degron. Use PMID 15767683 and 28545154
for the distinct CK1-dependent murine PER2 degron and beta-TrCP
recognition. Transfer the mechanism conditionally to a PER2-dominated
l07_clock pulse. No CRY phosphorylation, FASP priming, assigned human
residue number or inference that nuclear entry entails destruction.

Compare equal 0.01 U PER and CRY pulses with 0 and 0.5 U cytosolic
kinase. Follow free PER repression, SCF loading and l09_per2 products.
Each bound unit reserves one kinase and one PER. Resolve the decisive
phosphate only, assuming any further recognition requirements met.
One ATP becomes ADP per entry into the phosphorylated client pool.
The existing generic free PER loss represents competing routes here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions.l07_clock import per
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_per2 import client
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Per2Docking(NucleosomeContact):
    source = "PMID 15767683. Borrow l07_ck1clock 1 T unit encounter and 2 T residence."


class DegronTransfer(Component):
    source = "PMID 28545154. Borrow CK1delta 1/T per bound client at 1 U ATP."
    bound: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    release = cycle(
        rate=transfer * bound * atp,
        per_cycle=[move(1, bound, primed), form(1, enzyme), move(1, atp, adp)],
        publish_extent=True,
    )


kinase = cell.stock(cytosol, "active_csnk1e", U)
bound = cell.stock(cytosol, "csnk1e_per2_degron_accessible", U)
start: dict[Stock, Quantity] = {kinase: 0 * U, bound: 0 * U}
parts: tuple[Component, ...] = (
    Per2Docking(reader=kinase, free=per, bound=bound),
    DegronTransfer(bound=bound, enzyme=kinase, primed=client, atp=atp_c, adp=adp_c),
    RemodelerAccess(pool=kinase).named("csnk1e_access"),
    RemodelerAccess(pool=bound).named("csnk1e_degron_access"),
    pt.synthesis(kinase, 0 * U / T, source="Optional cytosolic CK1epsilon pulse."),
    pt.degradation(kinase, 0.1 / T, source="Borrow 10 T free CK1delta lifetime."),
)
