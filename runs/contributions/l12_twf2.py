"""PMID 17910947 suggests a neuronal role but lacks kinetic
calibration. Select the cardiac context of PMID 12807912 instead.
Mouse twinfilin-2 binds ADP and ATP G-actin with respective Kd
0.12 and 1.96 micromolar. Transfer only the affinity ratio to
human ACTC1, where nucleotide is explicit. No TWF1 uncapping
activity is assigned to TWF2.

At equal CFL2 compare ADP exchange and LMOD2 seed supply across
TWF2 pulses. Assume bound monomers cannot recharge or polymerize.
Each complex contains one TWF2, one ACTC1 and its original nucleotide.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cfl2 import released, monomer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TwinfilinBuffer(BAF45Binding):
    source = (
        "Assume common 0.5/T dissociation and ADP encounter 1/(U T) "
        "matching unit recharge. Assign the entire affinity difference "
        "to association. Closed factor pulse on this interval."
    )


factor, adp, atp = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_twf2", "twf2_actc1_adp", "twf2_actc1_atp",
))
parts: tuple[Component, ...] = (
    TwinfilinBuffer(scaffold=factor, partner=released, assembled=adp).named("twf2_adp_actin"),
    TwinfilinBuffer(scaffold=factor, partner=monomer, assembled=atp,
                    association=(0.12 / 1.96) / (U * T)).named("twf2_atp_actin"),
    Access(pool=factor).named("twf2_access"),
    Access(pool=released).named("adp_actc1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
