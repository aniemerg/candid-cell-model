"""R-HSA-2065233 and R-HSA-1793176 black boxes. PMID 16936287 myoblast uptake
and PMC3359141 human decorin support LRP1 delivery and one GAG
chain per core. Choose the fraction presenting IdoA-GalNAc4S
instead of GlcA-GalNAc4S. The same charged GalNAc end becomes
available to ARSB after either IDUA or GUSB action. NCBI Bookshelf NBK1934 supports
proteolysis and partial GAG cleavage. Count one eligible chain end
per processed molecule, pooling residual core and linker material
as one equivalent. Compare hemopexin delivery and GUSB/ARSB output.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dcn import dcn
from runs.contributions.l02_arsb import fragment, capped
from runs.contributions.l09_ids import TerminalHydrolysis, idua, iduronate
from runs.contributions.l09_turnover import Access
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
    dermatan: Stock = reads_amount(U)
    ds_fraction = parameter(0.5, within=(0, 1))
    residual: Stock = reads_amount(U)
    uptake = parameter(0.5 / (U * T), nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=uptake * cargo * receptor,
                    per_cycle=[move(1, cargo, held), spend(1, receptor)])
    enter = cycle(rate=delivery * held,
                  per_cycle=[move(1, held, internal), form(1, receptor)])
    # Matched illustrative cohorts. Fraction describes terminal
    # identity, not the average composition along a hybrid chain.
    _total = cleavage * machinery * internal
    expose_ds = cycle(rate=ds_fraction * _total,
                      per_cycle=[move(1, internal, dermatan), form(1, residual)], publish_extent=True)
    expose = cycle(rate=(1 - ds_fraction) * _total,
                   per_cycle=[move(1, internal, eligible), form(1, residual)], publish_extent=True)


held = cell.stock(cytosol, "lrp1_decorin", U)
internal = cell.stock(lysosome, "decorin_cs_ds", U)
dermatan = cell.stock(lysosome, "dermatan_idoa_galnac4s_ends", U)
machinery = cell.stock(lysosome, "proteoglycan_processing_capacity", U)
residual = cell.stock(lysosome, "decorin_core_linker_fragments", U)
parts: tuple[Component, ...] = (
    DecorinClearance(cargo=dcn, receptor=receptor, held=held, internal=internal, machinery=machinery,
                     eligible=fragment, dermatan=dermatan, residual=residual),
    Access(pool=internal).named("decorin_cs_ds_access"),
    TerminalHydrolysis(enzyme=idua, substrate=dermatan, chain=capped,
                       released=iduronate).named("idua_before_arsb"),
    synthesis(machinery, 0.1 * U / T, source="Effective mature hydrolase delivery at unit capacity."),
    degradation(machinery, 0.1 / T, source="Borrow lysosomal ARSB lifetime."),
)
start: dict[Stock, Quantity] = {dermatan: 0 * U, held: 0 * U, internal: 0 * U, machinery: 1 * U, residual: 0 * U}
