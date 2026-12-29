"""Supply functional FKRP to the POMGNT1-recruited Golgi linker route.

Q9H9S5 RHEA:39867 transfers the second ribitol phosphate to the
mono-ribitol core M3 site. PMID 31949166 shows a tetramer in solution
and recognition of two acceptor phosphates across subunits. Count
the existing free FKRP partner equivalent as one functional pair,
with two pairs per tetramer and no kinetic distinction between them.
Leave both CDP-ribitol debits in l03_dystroglycan. The pair is
retained in its active set after recruitment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_pomgnt1 import fkrp
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.protein_turnover import degradation, synthesis


class FKRPAssembly(Component):
    source = (
        "Assume reversible association of folded Golgi subunits. At 1 U "
        "free subunits choose 1 U/T subunit consumption, lumping symmetry "
        "into the rate. Match the 2 T residence of FKTN on POMGNT1. "
        "Allow both unit assembly and dissociation demands before sharing."
    )
    monomer: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pair, capacity=limit * pair, grant=proportional)
    assemble = cycle(rate=association * monomer * monomer,
                     per_cycle=[spend(2, monomer), form(1, pair)], publish_extent=True)
    split = cycle(rate=dissociation * pair,
                  per_cycle=[spend(1, pair), form(2, monomer)])


monomer = golgi_stock("fkrp_subunit")
route = FKRPAssembly(monomer=monomer, pair=fkrp)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    route,
    synthesis(monomer, 0 * U / T, source="Optional supply beyond preassembled linker."),
    degradation(monomer, 0.05 / T, source="Assume free subunit lifetime of 20 T as for linker."),
    SharedDraw(pool=monomer).named("cytosol_golgi_fkrp_subunit_shared_draw"),
)
# Compare recruitment and CMP output with 2 U monomer vs 1 U pair
# at fixed FKTN, RXYLT1 and acceptor. Count two subunits per pair
# and per newly recruited set, allowing loss of unpaired subunits.
start: dict[Stock, Quantity] = {monomer: 0 * U}
