"""ACTMAP processing of a pulse of folded, initiator-acetylated beta actin.

PMID 36173861 identifies ACTMAP upstream of NAA80. Q5BKX5 RHEA:74571
specifies release of N-acetylmethionine, with water buffered. Profilin
availability is implicit. For equal precursor pulses, lowering ACTMAP
delays both exposed ACTB available to NAA80 and ACY1 substrate supply.
Each lost precursor delivers one actin and one acetyl-Met before their
respective sinks. Keep the pulse off by default like l01_naa80, since
the shared translation route already supplies mature monomer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_naa80 import substrate
from runs.contributions.l05_acetylmet import acetylmet
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class ActinProcessing(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    immature: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    # Assume 1/T at 1 U active protease, matching downstream nominal scale.
    cleavage = parameter(1 / (U * T), nonnegative=True)
    excise = cycle(
        rate=cleavage * enzyme * immature,
        per_cycle=[move(1, immature, exposed), form(1, released)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_actmap", U)
precursor = cell.stock(cytosol, "folded_actb_n_acetyl_met", U)
# ACTMAP (UniProt Q5BKX5, RHEA:74571) supplies the cytosol pool read by ActinProcessing.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "ACTMAP", active, 0.05 * U / T,
    source='Assume supply maintaining 1 U ACTMAP.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    ActinProcessing(enzyme=active, immature=precursor, exposed=substrate, released=acetylmet),
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow NAA80 illustrative lifetime of 20 T."),
    # Direct cleavage here and profilin II capture (l01b_actmap_pfn2) both draw on the precursor.
    Access(pool=precursor).named("actb_acetylmet_precursor_access"),
)
start: dict[Stock, Quantity] = {active: 1 * U, precursor: 0 * U}
start.update(expression_birth.start)
