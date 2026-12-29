"""Lysosome-facing ATXN3 competes with productive Ub-Rheb encounters.

P54252, PMID 33157014 reports enhanced mTORC1 association of
polyubiquitinated Rheb and ATXN3-mediated reversal. For a matched
pulse replace part of the 1 U Rheb cohort's loaded fraction with
preloaded poly-Ub-Rheb-GTP. Compare mTORC1 recruitment and message
access as active lysosomal ATXN3 varies. Include this form in Rheb
and bound GTP totals and one chain equivalent per modified client.
Keep RNF152 monoubiquitinated GDP-Rheb distinct.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions import l06_gator as rag
from runs.contributions.l09_rheb import loaded
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RhebEditing(Component):
    source = (
        "Assume rapid mTORC1 encounters as in l09_rheb with twofold "
        "productive weight for poly-Ub at low occupancy. Keep the "
        "l11_rragc common recruitment ceiling. Restrict to a short "
        "pulse with nucleotide turnover after editing. Assume one "
        "effective chain removal at USP4 unit activity without "
        "assigning chain length or recycling released fragments."
    )
    editor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    chains: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    rag_gtp: Stock = reads_amount(U)
    removal = parameter(1 / (U * T), nonnegative=True)
    encounter = parameter(4 / (U * U * T), nonnegative=True)
    edit = cycle(rate=removal * editor * modified,
                 per_cycle=[move(1, modified, plain), form(1, chains)], publish_extent=True)
    recruit = flow(source=soluble, target=surface,
                   rate=encounter * rag_gtp * modified * soluble, publish_total=True)


editor, modified, chains = (cell.stock(cytosol, name, U) for name in
                            ("lysosome_active_atxn3", "polyub_rheb_gtp", "released_rheb_chain_equivalents"))
parts: tuple[Component, ...] = (
    RhebEditing(editor=editor, modified=modified, plain=loaded, chains=chains,
                soluble=rag.soluble, surface=rag.active, rag_gtp=rag.gtp),
    # The cohort is now also spent by the VCP contact of l06b_atxn3_vcp,
    # R-HSA-5688834, so this pool and its retirement below have more than
    # one claimant and it needs one shared ceiling, declared with the
    # stock. No import of that module is added here.
    Access(pool=editor).named("lysosome_active_atxn3_access"),
    synthesis(editor, 0 * U / T, source="Optional accessible lysosomal pulse."),
    degradation(editor, 0.1 / T, source="Assume 10 T residence in active cohort."),
)
start: dict[Stock, Quantity] = {editor: 0 * U, modified: 0 * U, chains: 0 * U}
