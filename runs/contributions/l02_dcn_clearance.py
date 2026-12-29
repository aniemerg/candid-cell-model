"""R-HSA-2065233 black box. PMID 16936287 myoblast uptake
and PMC3359141 human decorin support LRP1 delivery and one GAG
chain per core. Select a CS-bearing subset with a GlcA-GalNAc4S
reporter, excluding dermatan ends. NCBI Bookshelf NBK1934 supports
proteolysis and partial GAG cleavage. Count one eligible chain end
per processed molecule, pooling residual core and linker material
as one equivalent. Compare hemopexin delivery and GUSB/ARSB output.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dcn import dcn
from runs.contributions.l02_arsb import fragment
from runs.contributions.l11_a1m import receptor, lysosome
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class DecorinClearance(Component):
    source = (
        "Borrow A2M 0.5/(U T) capture and 1 T LRP1 return. "
        "Assume mixed acidic hydrolase capacity acting at 1/(U T) "
        "as for ARSB, without assigning an individual linker enzyme."
    )
    cargo: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    machinery: Stock = reads_amount(U)
    eligible: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    uptake = parameter(0.5 / (U * T), nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=uptake * cargo * receptor,
                    per_cycle=[move(1, cargo, held), spend(1, receptor)])
    enter = cycle(rate=delivery * held,
                  per_cycle=[move(1, held, internal), form(1, receptor)])
    expose = cycle(rate=cleavage * machinery * internal,
                   per_cycle=[move(1, internal, eligible), form(1, residual)], publish_extent=True)


held = cell.stock(cytosol, "lrp1_decorin", U)
internal = cell.stock(lysosome, "decorin_cs", U)
machinery = cell.stock(lysosome, "proteoglycan_processing_capacity", U)
residual = cell.stock(lysosome, "decorin_core_linker_fragments", U)
parts: tuple[Component, ...] = (
    DecorinClearance(cargo=dcn, receptor=receptor, held=held, internal=internal, machinery=machinery,
                     eligible=fragment, residual=residual),
    synthesis(machinery, 0.1 * U / T, source="Effective mature hydrolase delivery at unit capacity."),
    degradation(machinery, 0.1 / T, source="Borrow lysosomal ARSB lifetime."),
)
start: dict[Stock, Quantity] = {held: 0 * U, internal: 0 * U, machinery: 1 * U, residual: 0 * U}
