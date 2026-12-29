"""R-HSA-5578777 and PMID 12832055 support enhanced DMPK activity
with coiled-coil homodimerization. Resolve a finite SR-local monomer
pulse upstream of the existing active dimer and its single turnover
route. Treat residual monomer activity as negligible on this interval.

Compare two free chains against one preformed unit at fixed PLN
pentamers and ATP, with external active supply zero. Follow pentamer
marking, availability of inhibitory monomers and SERCA uptake.
Free chains plus twice active plus twice cumulative active loss
conserves supplied chains. Substrate transfers leave dimers intact.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_dmpk import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DmpkAssembly(Component):
    source = (
        "Assume stable dimers until the existing 0.05/T loss. "
        "Borrow unit encounter scale 1/(U T) and halve for unordered "
        "pairs. No fresh synthesis during the assembly pulse."
    )
    free: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    assemble = cycle(rate=pairing * free * free, publish_extent=True,
                     per_cycle=[spend(2, free), form(1, dimer)])


chain = cell.stock(cytosol, "sr_unpaired_dmpk", U)
parts: tuple[Component, ...] = (DmpkAssembly(free=chain, dimer=active),)
start: dict[Stock, Quantity] = {chain: 0 * U}
