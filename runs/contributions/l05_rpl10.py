"""P27635. Human NMD3 pre-60S states B and C (PMID 32669547)
support late cytoplasmic uL16 insertion with LSG1 present.
For explicit uL16 dependence set l08_lsg1.route.recruitment
to zero and enable diversion at 4/(U T), its original estimate.
Otherwise retain the original implicitly supplied route.
Count waiting in LSG1, NMD3 and large subunit totals. One translated
uL16 enters irreversibly per successful transition. Borrow the LSG1
association scale. Existing LSG1 hydrolysis alone releases the adapter.
Hold any supplied RPL10 template stable for the short comparison."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.protein_turnover import degradation
from runs.nuclear_inventory import cell
from cellmodel import share, proportional
from runs.contributions import translation as tr, l08_lsg1 as lsg


class LateInsertion(Component):
    source = __doc__
    protein: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(protein, capacity=ceiling * protein, grant=proportional)
    allocation = share(particle, capacity=ceiling * particle, grant=proportional)
    diversion = parameter(0 / (U * T), nonnegative=True)
    binding = parameter(4 / (U * T), nonnegative=True)
    capture = cycle(rate=diversion * particle * enzyme,
                    per_cycle=[spend(1, particle), spend(1, enzyme), form(1, waiting)])
    insert = cycle(rate=binding * waiting * protein,
                   per_cycle=[spend(1, waiting), spend(1, protein), form(1, assembled)],
                   publish_extent=True)


protein = cell.stock(cytosol, "free_rpl10", U)
waiting = cell.stock(cytosol, "lsg1_nmd3_waiting_ul16", U)
message = cell.stock(cytosol, "rpl10_mrna", U)
engaged = cell.stock(cytosol, "rpl10_ribosomes", U)
reaction = LateInsertion(
    protein=protein,
    waiting=waiting,
    message=message,
    engaged=engaged,
    particle=lsg.particle,
    enzyme=lsg.enzyme,
    assembled=lsg.engaged,
)
parts: tuple[Component, ...] = (reaction, 
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_rpl10"),
    degradation(protein, 0.1 / T, source="Borrow RPL31 loss for free cytosolic protein."),
)
start: dict[Stock, Quantity] = {
    protein: 0 * U,
    waiting: 0 * U,
    message: 0 * U,
    engaged: 0 * U,
}
