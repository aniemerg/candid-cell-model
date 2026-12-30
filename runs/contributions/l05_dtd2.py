"""Recover L-alanine and tRNA-Thr from a selected AARS1 error cohort.

Q96FN9 GO:0106105 IDA, PMID 29410408. Human ATD/DTD2 can hydrolyze
L-alanyl-tRNA-Thr. Keep this distinct from DTD1 and D-aminoacyl
substrates. Model only carriers susceptible to cross-charging. At fixed
initial total Thr carriers vary DTD2. Count one alanine in each error,
one AMP and one PPi per attempted loading, and no nucleotide recovery
on hydrolysis. Follow TARS1 recharging and delivery to waiting 80S.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l05_tars1 import free
from runs.contributions.l06_aars1 import active as aars
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l11_lat2 import alanine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class AlanineProofreading(Component):
    source = (
        "Set the optional cross-charge rate to 0.05/(U^3 T) for a "
        "sensitivity case at 5% of AARS1's cognate coefficient. No "
        "measured error fraction inferred. Assume buffered water and "
        "protons, 1 T removal at unit editor, and up to two free carrier "
        "pools per T shared with cognate loading. Omit error delivery."
    )
    ligase: Stock = reads_amount(U)
    editor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    error: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(carrier, capacity=ceiling * carrier, grant=proportional)
    cross_charge = parameter(0 / (U * U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    misload = cycle(rate=cross_charge * ligase * amino * carrier * atp,
                    per_cycle=[move(1, carrier, error), spend(1, amino), move(1, atp, amp), form(1, ppi)],
                    publish_extent=True)
    edit = cycle(rate=hydrolysis * editor * error,
                 per_cycle=[move(1, error, carrier), form(1, amino)], publish_extent=True)


active = cell.stock(cytosol, "active_dtd2", U)
error = cell.stock(cytosol, "l_ala_trna_thr", U)
reaction = AlanineProofreading(ligase=aars, editor=active, carrier=free, amino=alanine,
                               error=error, atp=atp_c, amp=amp, ppi=ppi)
# DTD2 (UniProt Q96FN9, RHEA:13953) supplies the cytosol pool read by AlanineProofreading.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "DTD2", active, 0.025 * U / T,
    source='Match 0.5 U TARS1 site supply.',
    route="rapid", existing_message=True,
)
loss = degradation(active, 0.05 / T, source="Borrow TARS1 lifetime of 20 T.")
parts: tuple[Component, ...] = (reaction, *expression_birth.parts, loss)
start: dict[Stock, Quantity] = {active: 0.5 * U, error: 0 * U}
start.update(expression_birth.start)
