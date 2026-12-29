"""Q8N8E3, PMID 39349455. Mouse germ-cell RNA association and
protein data motivate an optional human elongating spermatid cohort.
Approximate CEP112 condensate capacity as supplied accessible slots,
not a molecule count or a phase transition. Count only recruitment-
dependent initiation. Other translation factors are permissive and
background initiation outside these sites is unresolved. No inference
about subsequent protein assembly or developmental outcomes.

At fixed slots and CFAP61 pulse vary FSIP2 for CFAP61 translation
and shared ribosome availability. Free plus occupied sites conserved,
as is each free plus occupied RNA over this short pulse. Committed
ribosomes finish even after RNA release.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


slots = cell.stock(cytosol, "available_cep112_sites", U)
targets = {
    name: tuple(cell.stock(cytosol, name + suffix, U)
                for suffix in ("_template", "_on_cep112", "_ribosomes", "_new_chain"))
    for name in ("cfap61", "fsip2")
}
parts: tuple[Component, ...] = (
    Access(pool=slots).named("cep112_slot_access"),
    # Equal 2/(U T) association and 0.5/T release from CapPartner.
    # Generic 1/(U T) initiation and 1/T completion omit length effects.
    *(part for name, (message, occupied, busy, product) in targets.items() for part in (
        CapPartner(cap=message, partner=slots, occupied=occupied).named("cep112_bind_" + name),
        tr.Translation(message=occupied, free=tr.free, engaged=busy,
                       product=product).named("cep112_translate_" + name),
        degradation(product, 0.05 / T, source="Assume 20 T lifetime beyond this pulse."),
    )),
)
start: dict[Stock, Quantity] = {slots: 0 * U}
start.update({s: 0 * U for stocks in targets.values() for s in stocks})
