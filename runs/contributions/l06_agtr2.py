"""Compare ENPEP and LNPEP release of Asp and Arg at fixed
angiotensin II and increasing AT2 sites. Include both occupied
states in peptide core totals. Bound III already lacks one Asp.
"""
from cellmodel import Component, Quantity, Stock, U, T
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_enpep import ii, iii
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AngiotensinCapture(SkaPairing):
    source = (
        "P50052 PMID 9570482. Human myometrium membrane AT2 affinity "
        "III >= II. Use equal binding at 1/(U T) and 2 T residence as "
        "the limiting case. Assume one peptide per receptor and no "
        "trimming until release. Omit weak IV binding and signaling."
    )


surface, bound_ii, bound_iii = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_agtr2", "agtr2_ang_ii", "agtr2_ang_iii",
))
parts: tuple[Component, ...] = (
    AngiotensinCapture(first=ii, second=surface, pair=bound_ii).named("agtr2_capture_ii"),
    AngiotensinCapture(first=iii, second=surface, pair=bound_iii).named("agtr2_capture_iii"),
    Access(pool=ii).named("ang_ii_access"),
    Access(pool=iii).named("ang_iii_access"),
    Access(pool=surface).named("agtr2_surface_access"),
    synthesis(surface, 0 * U / T, source="Optional receptor delivery."),
    degradation(surface, 0.1 / T, source="Match unoccupied surface ENPEP lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
