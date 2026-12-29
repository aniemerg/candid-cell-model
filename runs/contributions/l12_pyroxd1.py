"""Q8WU10 RHEA:13149. PMID 40069351, human RTCB-PYROXD1
structure and biochemistry. Reduced flavoprotein occupies the RTCB
catalytic center, excluding Archease until reoxidation. Follow the
unguanylylated fraction of the l07_rtcb cohort between ligations,
assuming rapid guanylylation during productive encounters. No repair
of previously oxidized RTCB. Use a finite generic acceptor A, without
assigning its physiological identity or a peroxide yield.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l07_rtcb import active
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class LigaseProtection(Component):
    source = (
        "Assume NADPH exchanges rapidly with cytosol. Lump reduction "
        "with capture and reoxidation with release at 1/T each at unit "
        "partners, comparable to RTCB ligation. One FAD-loaded PYROXD1 "
        "per protected RTCB. Only free proteins undergo effective loss. "
        "Buffer protons and cap free allocations at 2/T."
    )
    enzyme: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    enzymes = share(enzyme, capacity=limit * enzyme, grant=proportional)
    ligases = share(ligase, capacity=limit * ligase, grant=proportional)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    protect = cycle(rate=capture * enzyme * donor * ligase,
                    per_cycle=[move(1, donor, spent), move(1, enzyme, protected), spend(1, ligase)])
    recover = cycle(rate=release * protected * acceptor,
                    per_cycle=[move(1, acceptor, reduced), move(1, protected, enzyme), form(1, ligase)],
                    publish_extent=True)


enzyme, protected, acceptor, reduced = (
    cell.stock(nucleus, name, U) for name in (
        "fad_pyroxd1", "reduced_pyroxd1_rtcb", "pyroxd1_acceptor", "pyroxd1_reduced_acceptor",
    )
)
reaction = LigaseProtection(enzyme=enzyme, ligase=active, protected=protected, donor=nadph,
                            spent=nadp, acceptor=acceptor, reduced=reduced)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(enzyme, 0 * U / T, source="Optional nuclear enzyme and acceptor pulse."),
    degradation(enzyme, 0.1 / T, source="Borrow free RTCB lifetime."),
)
# Include protected in both enzyme balances. Net NADPH spent here
# equals the increase in protected plus reduced acceptor.
start: dict[Stock, Quantity] = {s: 0 * U for s in (enzyme, protected, acceptor, reduced)}
