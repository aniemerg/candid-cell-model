"""Q9Y697 RHEA:43892. PMID 18650437 reports 434.75 micromolar
L-cysteine Km for recombinant NFS1 in a sulfur-transfer study of
cytosolic MOCS3. Do not apply that value to assembled matrix ISC.
PMIDs 23593335 and 21890497 motivate cysteine-derived sulfur for
mitochondrial tRNA thiolation. Model a pooled relay from the existing
NFS1-containing machinery. No specific direct TRMU transfer inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_niaufx import active, cys, ala
from runs.contributions.l03_p5cs import nadph, nadp
from runs.contributions.l03_trmu import donor, spent


class SulfurRecharge(Component):
    source = (
        "One spent pair represents a carrier thiol and oxidized reductant. "
        "Assume one NADPH equivalent restores the latter through an implicit "
        "relay and one cysteine supplies persulfide plus alanine. Buffer "
        "protons. Assume 0.1/T per unit assembled machinery at saturation "
        "versus 1 cluster/T for the reference iron-sulfur route. Set each "
        "half saturation to 1 U for sensitivity, without mapping U to molarity. "
        "Use a 2/T competing cysteine cap, twice the unit iron-pair hazard."
    )
    machinery: Stock = reads_amount(U)
    cysteine: Stock = reads_amount(U)
    alanine: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    turnover = parameter(0.1 / T, nonnegative=True)
    half = parameter(1 * U, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(cysteine, capacity=limit * cysteine, grant=proportional)
    reload = cycle(
        rate=turnover * machinery * cysteine / (half + cysteine)
             * vacant / (1 * U + vacant) * reduced / (1 * U + reduced),
        per_cycle=[spend(1, cysteine), spend(1, vacant), spend(1, reduced),
                   form(1, alanine), form(1, loaded), form(1, oxidized)],
        publish_extent=True,
    )


recharge = SulfurRecharge(machinery=active, cysteine=cys, alanine=ala, vacant=spent,
                          loaded=donor, reduced=nadph, oxidized=nadp)
parts: tuple[Component, ...] = (recharge,)
# At excess Glu/Gln RNA compare with zero recharging. Donor + spent
# stays fixed. Each reload deprives cluster assembly of one cysteine.
start: dict[Stock, Quantity] = {}
