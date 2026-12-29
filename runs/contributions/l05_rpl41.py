"""P62945. Human 80S structures PMID 25957688, Fig 5D place eL41
in central bridge eB14. Represent a selected cytoplasmic 60S
cohort lacking eL41 instead of equal initial spare capacity.
Assume late insertion for this cohort, then reserve a mature 40S
as in l05_processome. This selects bridge-complete equivalents
without asserting an absolute requirement for physical association.
Borrow 1/T capture at unit protein from RPL31 and the 2/(U T)
pairing scale. Count one large subunit from incomplete through
installed to waiting, one eL41 from insertion onward. Stable mRNA."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation
from cellmodel import share, proportional
from runs.contributions import translation as tr
from runs.contributions.l05_readiness import waiting
from runs.contributions.l05_processome import mature


class BridgeSupply(Component):
    source = __doc__
    message: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    incomplete: Stock = reads_amount(U)
    installed: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(protein, capacity=ceiling * protein, grant=proportional)
    insertion = parameter(1 / (U * T), nonnegative=True)
    pairing = parameter(2 / (U * T), nonnegative=True)
    insert = cycle(rate=insertion * protein * incomplete,
                   per_cycle=[spend(1, protein), spend(1, incomplete), form(1, installed)])
    reserve = cycle(rate=pairing * installed * mature,
                    per_cycle=[spend(1, installed), spend(1, mature), form(1, waiting)],
                    publish_extent=True)


message = cell.stock(cytosol, "rpl41_mrna", U)
engaged = cell.stock(cytosol, "rpl41_ribosomes", U)
protein = cell.stock(cytosol, "free_rpl41", U)
incomplete = cell.stock(cytosol, "60s_without_el41", U)
installed = cell.stock(cytosol, "60s_with_el41", U)
reaction = BridgeSupply(
    message=message,
    engaged=engaged,
    protein=protein,
    incomplete=incomplete,
    installed=installed,
    mature=mature,
    waiting=waiting,
)
parts: tuple[Component, ...] = (reaction, 
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_rpl41"),
    degradation(protein, 0.1 / T, source="Borrow RPL31 loss for free cytosolic protein."),
)
start: dict[Stock, Quantity] = {
    message: 0 * U,
    engaged: 0 * U,
    protein: 0 * U,
    incomplete: 0 * U,
    installed: 0 * U,
}
