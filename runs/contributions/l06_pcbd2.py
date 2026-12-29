"""At fixed PCBD2 chain total vary tetramer assembly. Follow
QDPR access to quinonoid pterin and NADH remaining for LDH. Count
two chains per dimer and four per tetramer, one pterin in either
form. Omit HNF1-bound and nuclear material in this short pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l07_pcbd1 import carbinolamine, oxidized
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DcohAssembly(Component):
    source = (
        "Q9H0N5 RHEA:11920. PMID 15182178 DCoH2 tetramer, catalytic "
        "activity and redistribution to a 2:2 HNF1 complex. Assume "
        "reversible dimer pairing, 2 T residence and unit dimer loss/T "
        "at 1 U in the absence of dissociation. Count four competent "
        "sites per tetramer, only assembled activity, with PCBD1 "
        "1 U midpoint and 1/T site turnover. Buffer water."
    )
    dimer: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    assemble = cycle(rate=pairing * dimer * dimer, per_cycle=[spend(2, dimer), form(1, enzyme)])
    separate = cycle(rate=off * enzyme, per_cycle=[spend(1, enzyme), form(2, dimer)])
    dry = flow(source=substrate, target=product,
               rate=4 * activity * enzyme * substrate / (1 * U + substrate), publish_total=True)


dimer = cell.stock(cytosol, "pcbd2_dimer", U)
active = cell.stock(cytosol, "pcbd2_tetramer", U)
parts: tuple[Component, ...] = (
    DcohAssembly(dimer=dimer, enzyme=active, substrate=carbinolamine, product=oxidized),
    Access(pool=dimer).named("pcbd2_dimer_access"),
    Access(pool=carbinolamine).named("pterin_carbinolamine_access"),
    synthesis(dimer, 0 * U / T, source="Optional cytosolic dimer input."),
    degradation(dimer, 0.1 / T, source="Assume 10 T free lifetime and protected tetramer."),
)
start: dict[Stock, Quantity] = {dimer: 0 * U, active: 0 * U}
