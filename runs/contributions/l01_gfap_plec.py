"""Conditional glial pulse. PMID 16507904 reports direct plectin-GFAP
interaction by overlay and co-immunoprecipitation. Consider normal GFAP
only. Start the shared mobile IF-plectin cohort empty and supply free
plectin instead. Keep keratin adhesion and mitotic release inactive.
Compare nesprin capture across ROCK2 inputs. Count GFAP in polymer,
mobile and anchored complexes alongside free and triphosphorylated
forms. Lysosome-associated GFAP is a separate cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_gfap import polymer
from runs.contributions.l12_linc import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlialLinkage(Component):
    source = (
        "Assume one GFAP subunit equivalent represents a contact and "
        "is retained during the LINC pulse. Borrow GFAP assembly time "
        "of 1 T at unit partners. Share polymer with departure at 2/T. "
        "Site density and mechanical effects remain unresolved."
    )
    filament: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(filament, capacity=limit * filament, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=capture * filament * linker,
                 per_cycle=[move(1, filament, linked), spend(1, linker)], publish_extent=True)


linker = cell.stock(cytosol, "free_plectin", U)
parts: tuple[Component, ...] = (GlialLinkage(filament=polymer, linker=linker, linked=mobile),)
start: dict[Stock, Quantity] = {linker: 0 * U}
