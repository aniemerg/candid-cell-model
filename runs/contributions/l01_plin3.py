"""Optional nascent droplet pulse. Compare PNPLA2 release of palmitate
at matched Rab18 delivery and varying TIP47 released by RhoBTB3.
Count covered TAG with accessible TAG and hydrolysis events. Each
occupied patch retains one PLIN3 unit outside the free TIP47 pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_pnpla2 import tag
from runs.contributions.l11_rhobtb3 import tip47
from runs.contributions.l12_pigg import dag
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NascentCoating(Component):
    source = (
        "O60664. doi:10.1038/s41467-023-38725-w, membrane assays "
        "support preferential PLIN3 recruitment at DAG-rich interfaces. "
        "Use ER DAG as a reversible signal with assumed 1 U half-scale. "
        "Assume released TIP47 mixes with cytosolic PLIN3. Borrow "
        "l09_plin2 one TAG exposure equivalent per coat unit. Complete "
        "local masking is a sensitivity case, without direct inhibition "
        "of lipase. Match unit lipase hazard at saturating signal, "
        "assume 2 T residence and 2/T combined access."
    )
    protein: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    covered: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(lipid, capacity=limit * lipid, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    coat = cycle(rate=association * protein * lipid * signal / (1 * U + signal),
                 per_cycle=[move(1, lipid, covered), spend(1, protein)], publish_extent=True)
    leave = cycle(rate=release * covered, per_cycle=[move(1, covered, lipid), form(1, protein)])


covered = cell.stock(cytosol, "droplet_plin3_covered_tag", U)
parts: tuple[Component, ...] = (
    NascentCoating(protein=tip47, signal=dag, lipid=tag, covered=covered),
)
start: dict[Stock, Quantity] = {covered: 0 * U}
