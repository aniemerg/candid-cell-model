"""Q9NQP4, PMID 9630229. Supply the canonical PFDN4 position
without assigning a preferred client. doi:10.1371/journal.pgen.1009183
discusses protection of individual prefoldin subunits in complexes.
Extrapolate to unassembled PFDN4 only. Compare shared ACTB and tubulin
handoff at matched translated PFDN4 and varying proteasome availability.
Completed chains enter free, captured, peptide or assembled pools.
One PFDN4 is retained per l02_pfdn1 closure event.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import translation as tr, l09_turnover as proteasome
from runs.contributions.l02_pfdn1 import four
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


message, engaged, captured, peptides = states = tuple(cell.stock(cytosol, name, U) for name in (
    "pfdn4_template", "pfdn4_ribosomes", "proteasome_pfdn4", "pfdn4_peptide_equivalents",
))
# At 0.5 U free slots, 0.4 eligibility times 0.5/(U T) gives
# the same initial 0.1/T loss scale as free PFDN2. Licensing implicit.
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=four).named("pfdn4_translation"),
    proteasome.Access(pool=four).named("pfdn4_access"),
    proteasome.Capture(protein=four, free=proteasome.free, bound=captured,
                       eligibility=0.4).named("pfdn4_capture"),
    proteasome.Process(bound=captured, free=proteasome.free, products=peptides).named("pfdn4_process"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
