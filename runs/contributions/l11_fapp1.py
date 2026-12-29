"""Compare OSBP sterol delivery and PI4KB demand at fixed SAC1
with an optional FAPP1 pulse. Count engaged in SAC1 and FAPP1 totals.
One phosphate is released per Golgi PI4P lost, PI remains in Golgi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l11_sacm1l import sac1, pip, product, phosphate_c, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RecruitSac(SkaPairing):
    source = (
        "Q9HB20 PMID 30659099 FAPP1 association with ER SAC1 at ER-TGN "
        "contacts. Assume an available FAPP1 per phosphatase and stable "
        "contact area. Borrow 1/(U T) capture and 0.5/T dissociation. "
        "Only unoccupied enzyme is available for ER cis activity or export."
    )


class AcrossContact(Component):
    source = (
        "PMID 30659099 in vitro trans activity and HepG2 cargo response. "
        "Limit trans catalysis to FAPP1 contacts given cis preference "
        "PMID 29461204. PMID 15107860 ARF1 and PI4P recognition. "
        "Assume rapid substrate presentation gated by ARF1 with 1 U "
        "midpoint, negligible ARF1 depletion and maximal l11_sacm1l "
        "cis coefficient 2/(U T). Buffer water."
    )
    complexed: Stock = reads_amount(U)
    arf: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(2 / (U * T), nonnegative=True)
    convert = cycle(rate=activity * complexed * substrate * arf / (1 * U + arf),
                    per_cycle=[move(1, substrate, lipid), form(1, pi)], publish_extent=True)


free = cell.stock(cytosol, "available_fapp1", U)
engaged = cell.stock(cytosol, "er_tgn_fapp1_sac1", U)
parts: tuple[Component, ...] = (
    RecruitSac(first=free, second=sac1, pair=engaged),
    AcrossContact(complexed=engaged, arf=active, substrate=pip, lipid=product, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {free: 0 * U, engaged: 0 * U}
