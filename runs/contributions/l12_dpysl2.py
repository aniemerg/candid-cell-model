"""Q16555. PMID 12942088, hippocampal neurons, supports CRMP2
association with NUMB and polarized L1 uptake. Assume the existing
p72 NUMB pool is competent in the neuronal scenario. Resolve only
additional selection into the existing AP2 route. No new scission.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_crmp2 import free
from runs.contributions.l01_l1cam import surface, neck, captured
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_lnx1 import numb
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NumbRecruitment(SkaPairing):
    source = (
        "Assume one NUMB per CRMP2 equivalent, withholding both from "
        "other clients. Borrow L1Anchor 1/(U T) association and 2 T "
        "residence. Assume unmodified CRMP2 only."
    )


class PolarizedSelection(Component):
    source = (
        "Assume rapid handoff, retaining the NUMB complex. At one "
        "pair U add an encounter rate equal to basal L1Entry. Charge "
        "one AP2 neck per selected L1CAM. Existing escape, dynamin "
        "and GTP use remain unchanged."
    )
    pair: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    pit: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    encounter = parameter(1 / (U * U * T), nonnegative=True)
    select = cycle(rate=encounter * pair * receptor * pit,
                   per_cycle=[move(1, receptor, bound), spend(1, pit)], publish_extent=True)


pair = cell.stock(cytosol, "growth_cone_crmp2_numb", U)
parts: tuple[Component, ...] = (
    NumbRecruitment(first=free, second=numb, pair=pair),
    PolarizedSelection(pair=pair, receptor=surface, pit=neck, bound=captured),
)
# Vary NUMB and compare tubulin delivery with L1CAM internalization.
# One pair retains one free-equivalent CRMP2 and NUMB throughout.
start: dict[Stock, Quantity] = {pair: 0 * U}
