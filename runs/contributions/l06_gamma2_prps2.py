"""OPM-Q9UGJ0-P11908. Compare PRPP production at matched
PRPS2, ATP and equal initial active gamma2 or gamma3 trimers.
AMP can enhance transfer through gamma2 while ADP protection
remains upstream in l10_ampk. All three trimers share competent
PRPS2 and return the same S183 monomer to its existing loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_ampk import active, amp, atp_c, adp_c
from runs.contributions.l10_prps2_s183 import prps2, monomer


class GammaTwoDisassembly(Component):
    source = (
        "PMID 29074724 AMPK-dependent PRPS2 S183 disassembly. "
        "Assume activity extends to alpha1 in CPX-5786. PRKAG2 "
        "regulates AMP response only. Borrow l10_ampk allostery "
        "from PMID 26542978 cell-free complexes, illustrative 0.5 U "
        "offset and l10_prps2_s183 basal rate 1/(U² T). "
        "One site lost per phosphate, rapid residual site reassortment."
    )
    trimer: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    basal = parameter(1 / (U * U * T), nonnegative=True)
    enhancement = parameter(9, nonnegative=True)
    _response = 1 + enhancement * signal / (signal + atp + 0.5 * U)
    mark = cycle(rate=basal * trimer * enzyme * atp * _response,
                 per_cycle=[move(1, enzyme, marked), move(1, atp, adp)], publish_extent=True)


parts: tuple[Component, ...] = (
    GammaTwoDisassembly(trimer=active, signal=amp, enzyme=prps2, marked=monomer, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {}
