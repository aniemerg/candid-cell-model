"""An optional erythroid pulse of short-tailed alpha-globin mRNA.

Human PABPC4 Q13310. PMID 24469397, mouse erythroleukemia cells,
ePAT analysis: the short-tailed alpha-globin population depends on
PABPC4. Transfer the direction to human erythroid cells as a hypothesis.
Represent stabilization by excluding occupied RNA from terminal loss
until PABPC4 dissociates. Assume equal translation per surviving template
so only lifetime affects ribosome competition. No isoform distinction,
heme loading, differentiation program or tetramerization inferred.

At equal message pulses compare surviving free plus bound RNA and
shared free ribosomes with or without PABPC4. Each binding reserves
one PABPC4 until release. Default zero inputs omit this tissue context.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share,
)
from runs.contributions import translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


factor = cell.stock(cytosol, "free_pabpc4", U)
message = cell.stock(cytosol, "alpha_globin_short_tail", U)
protected = cell.stock(cytosol, "alpha_globin_short_tail_pabpc4", U)
inactive = cell.stock(cytosol, "alpha_globin_inactive", U)
product = cell.stock(cytosol, "alpha_globin_chain", U)
unbound_loading = cell.stock(cytosol, "alpha_globin_ribosomes", U)
bound_loading = cell.stock(cytosol, "alpha_globin_protected_ribosomes", U)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    synthesis(factor, 0 * U / T, source="Finite optional erythroid factor pulse."),
    degradation(factor, 0.05 / T, source="Assume free lifetime 20 T beyond the message window."),
    Access(pool=factor).named("pabpc4_access"),
    Access(pool=message).named("alpha_globin_short_access"),
    # Borrow reversible 2/(U T), 0.5/T occupancy and 2/T access ceilings.
    CapPartner(cap=message, partner=factor, occupied=protected).named("pabpc4_protection"),
    # Borrow generic 0.25/T terminal inactivation, 0.5/T clearance,
    # 1/(U T) loading and 1/T completion for both template forms.
    tr.MessageDecay(message=message, inactive=inactive).named("alpha_globin_decay"),
    tr.Translation(message=message, free=tr.free, engaged=unbound_loading,
                   product=product).named("translate_alpha_globin"),
    tr.Translation(message=protected, free=tr.free, engaged=bound_loading,
                   product=product).named("translate_alpha_globin_protected"),
    degradation(product, 0.05 / T, source="Assume 20 T free chain lifetime."),
    SharedDraw(pool=product).named("cytosol_alpha_globin_chain_shared_draw"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (
    factor, message, protected, inactive, product, unbound_loading, bound_loading,
)}
