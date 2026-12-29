"""Human-GEM MAR01450 P09601. Macrophage localization PMC3487549
supports cytosolic ER orientation. Assume rapid tail anchoring and
nonlimiting POR after translation of the exported Star-PAP transcript.
Borrow the shared translation residence and HO-2 lifetime, with no
basal enzyme supply. Vary upstream precursor at fixed cytosolic heme
to follow BLVRA supply, release of two iron atoms per load, and
competition with globin. Include engaged ribosomes in the free balance.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l11_hmox2 as ho, translation as tr
from runs.contributions.l04_hmox1_tail import message
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class InducibleHemeRecovery(ho.HemeRecovery):
    source = (
        "MAR01450. Borrow HO-2 encounter coefficient 1/(U³ T) for HO-1. "
        "Each ferrous heme requires three O2 and three NADPH equivalents. "
        "Pair events only to match ferritin load units."
    )


inactive = cell.stock(cytosol, "hmox1_inactive_mrna", U)
engaged = cell.stock(cytosol, "hmox1_ribosomes", U)
active = cell.stock(cytosol, "er_por_supported_hmox1", U)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("hmox1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=active).named("translate_hmox1"),
    degradation(active, 0.05 / T, source="Borrow 20 T mean ER residence from HO-2."),
    InducibleHemeRecovery(enzyme=active, substrate=ho.heme, gas=ho.oxygen,
                          reduced=ho.nadph, oxidized=ho.nadp, pigment=ho.biliverdin,
                          load=ho.iron, co=ho.co),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (inactive, engaged, active)}
