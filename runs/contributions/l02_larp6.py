"""Q9BRS8. Does limited LARP6 skew translation of type I chain sets?

PMID 22190748 reported threefold reporter translation with the
collagen stem-loop versus without in the presence of RNA helicase A.
Borrow that ratio only for the conditional start rate at unit DHX9
and ATP on occupied templates. No fixed gain in chain yield. Use
the two mature TENT5A message pools with equal access. Hold the
message away from basal translation, TRAM2 initiation and shortening
until dissociation or productive remodeling. The hepatocyte total
does not set accessible cytoplasmic LARP6 in a collagen-producing cell.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_tent5a import first, second
from runs.contributions.l06_oct4 import AssistedInitiation, dhx9, tr, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CollagenInitiation(AssistedInitiation):
    source = (
        "Assume one LARP6 per message, borrow LIN28A encounter and "
        "release scales and one ATP per assisted initiation. Reuse "
        "ordinary chain completion and implicit ER transit."
    )


free = cell.stock(cytosol, "cytosolic_larp6", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("larp6_access"),
    synthesis(free, 0 * U / T, source="Conditional cytoplasmic LARP6 delivery."),
    degradation(free, 0.1 / T, source="Borrow DHX9 free residence of 10 T."),
)
start: dict[Stock, Quantity] = {free: 0 * U}
for label, cohort in (("col1a1", first), ("col1a2", second)):
    held = cell.stock(cytosol, "larp6_" + label, U)
    start[held] = 0 * U
    parts += (
        Access(pool=cohort[1]).named(label + "_message_access"),
        Access(pool=held).named(label + "_larp6_access"),
        CollagenInitiation(factor=free, message=cohort[1], occupied=held, helicase=dhx9,
                           ribosome=tr.free, engaged=cohort[3], atp=atp_c, adp=adp_c,
                           pi=phosphate_c, activity=3 / (U * U * U * T)).named("assist_" + label),
    )
# Vary DHX9 at fixed LARP6 and compare TRAM2 loading and P4HA sets.
# Held states each retain one message and LARP6. Committed starts
# share the existing ribosome balance. A set needs two alpha1 and one alpha2.
