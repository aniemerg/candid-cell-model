"""P30793, RHEA:17473. Human liver enzyme (PMID 2500984)
GTP Km 116 micromolar, pH optimum 7.7 in sodium phosphate.
Interpret l10_pts 1 U GTP midpoint as 116 micromolar locally
for this sensitivity comparison. Leave its 1/T illustrative
turnover and single cyclase multiplier intact. Each GTP yields
one formate and one dihydroneopterin triphosphate for PTS.

Vary feedback regulator with matched GCH1 and initial BH4.
Compare formate and PAH turnover. Each inhibited unit holds one
GCH1 site equivalent, its GFRP allotment and one BH4. Neither
BH4 nor phenylalanine is chemically consumed by this exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_spr import bh4, phe
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pts import gch1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PterinFeedback(Component):
    source = (
        "PMC7750480. Coarse grain the human GCH1 decamer with GFRP "
        "pentamers by equivalent sites. Resolve reversible BH4 inhibition "
        "and relief by rapidly exchanging phenylalanine. Assume dilute "
        "effector binding, 1 T association at unit partners, 4 T basal "
        "residence, additional 1/T recovery at saturating phenylalanine "
        "and 1 U midpoint. Ignore direct stimulation above basal."
    )
    enzyme: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    pterin: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    relief = parameter(1 / T, nonnegative=True)
    inhibit = cycle(rate=binding * enzyme * regulator * pterin,
                    per_cycle=[move(1, enzyme, inhibited), spend(1, regulator), spend(1, pterin)])
    release = cycle(rate=(off + relief * amino / (1 * U + amino)) * inhibited,
                    per_cycle=[move(1, inhibited, enzyme), form(1, regulator), form(1, pterin)],
                    publish_extent=True)


free = cell.stock(cytosol, "free_gchfr", U)
bound = cell.stock(cytosol, "gch1_gchfr_bh4", U)
parts: tuple[Component, ...] = (
    PterinFeedback(enzyme=gch1, regulator=free, pterin=bh4, amino=phe, inhibited=bound),
    Access(pool=gch1).named("gch1_access"),
    Access(pool=free).named("gchfr_access"),
    synthesis(free, 0 * U / T, source="Optional hepatic regulator input."),
    degradation(free, 0.1 / T, source="Borrow 10 T GCH1 lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
