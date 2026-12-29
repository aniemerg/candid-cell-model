"""Human-GEM MAR00086 supplies the l03_hlcs bound intermediate.
PMC3265863 Fig 1 and single-turnover data show concentration-linear
transfer to human MCC, PC and PCC carrier domains. Choose matrix MCC
as an additional acceptor. No mitochondrial ACC is assumed. The
reported whole-hepatocyte 38900 HLCS copies (PMID 35579278 EV2 Tab3
row 4537) cannot set the matrix fraction. Keep l03_hlcs calibration.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_hlcs import active, bound, amp
from runs.contributions.l03_methylcrotonyl import sites
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MCCBiotinTransfer(Component):
    source = (
        "Assume accessible apo MCCC1 sites paired with MCCC2 and "
        "borrow the PCCA bimolecular scale. Transfer one biotin to "
        "one carrier domain, freeing HLCS and AMP. Product enters "
        "the existing turnover pool for assembled sites."
    )
    ligase: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    attach = cycle(rate=k * complexed * apo,
                   per_cycle=[move(1, complexed, ligase), move(1, apo, holo), form(1, amp)],
                   publish_extent=True)


apo = cell.stock(matrix, "apo_mccc1_mccc2_sites", U)
route = MCCBiotinTransfer(ligase=active, complexed=bound, apo=apo, holo=sites, amp=amp)
parts: tuple[Component, ...] = (route,)
# At fixed biotin move a subset of initial MCC sites to apo. Recovery
# competes with PCCA and PC and redirects C5 away from GLYAT.
# l08_mcc_assembly now also fills this pool from free MCCC1 and MCCC2
# chains, so the start stays empty and apo arrives as finished
# dodecamers, six carrier domains at a time. This transfer is the only
# producer of biotinylated sites for l03_methylcrotonyl.
# Count new bound biotin plus the three transfers against PPi release.
start: dict[Stock, Quantity] = {apo: 0 * U}
