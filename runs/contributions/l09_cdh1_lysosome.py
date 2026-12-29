"""R-HSA-9935547. PMID 15601859 epithelial-cell experiments support
Hrs-sensitive lysosomal targeting after uptake. Select l01_hakai_exit
cargo, already free of catenins. Keep the distinct MDM2-bound route
out of this comparison. Carry two phosphotyrosine equivalents and
six Ub equivalents in the unresolved residue ledger after digestion,
without assuming free Ub production. One tracked leucine per receptor
as in l09_ppt1, not the full amino acid yield.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_hakai_exit import arrived
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_ppt1 import protease, lumen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class JunctionalDisposal(Component):
    source = (
        "Assume committed Hrs-accessible endosomal cargo with "
        "rapid scaffold reuse. Lump late trafficking into 2 T "
        "at unit Hrs, matching upstream ligase release. Borrow "
        "1/(U T) low-load terminal digestion and buffer water."
    )
    hrs: Stock = reads_amount(U)
    endosome: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    leucine: Stock = reads_amount(U)
    remnants: Stock = reads_amount(U)
    sorting = parameter(0.5 / (U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    deliver = cycle(rate=sorting * hrs * endosome, per_cycle=[move(1, endosome, internal)])
    digest = cycle(rate=cleavage * enzyme * internal,
                   per_cycle=[move(1, internal, remnants), form(1, leucine)], publish_extent=True)


hrs = cell.stock(cytosol, "endosomal_active_hgs", U)
internal = cell.stock(lysosome, "internal_2py_cdh1_ub6", U)
remnants = cell.stock(lysosome, "cdh1_ub6_residual_equivalents", U)
parts: tuple[Component, ...] = (
    JunctionalDisposal(hrs=hrs, endosome=arrived, internal=internal, enzyme=protease,
                       leucine=lumen, remnants=remnants),
    synthesis(hrs, 0.1 * U / T, source="Assume steady unit endosomal sorting capacity."),
    degradation(hrs, 0.1 / T, source="Borrow lysosomal protease 10 T lifetime."),
)
start: dict[Stock, Quantity] = {hrs: 1 * U, internal: 0 * U, remnants: 0 * U}
