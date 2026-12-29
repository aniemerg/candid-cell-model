"""Alternative EB1-mediated MCAK recruitment by TIP150.

Q5JR59, PMID 19543227 reports EB1 and MCAK binding and MCAK
targeting at growing tips. Use the existing unmodified KIF2C motor
cohort and one mobile MTUS2 scaffold equivalent. Assume TIP150 and
KIF18B occupy spatially distinct tip complexes with the same
substrate access. No second source of motor or microtubules.

At fixed EB1 and KIF2C vary TIP150. Compare KIF18B assembly and
combined lattice shortening. Both complexes hold one EB1 dimer and
one scaffold. Only the loaded state holds a KIF2C motor. One dimer
returns to solution per assumed ATP-dependent removal.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l01_kif18b as astral
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TipDelivery(astral.AstralMotor):
    source = (
        "Use the targeting port for a nonmotor TIP150 scaffold. Match "
        "KIF18B unit recruitment, 1 T residence and 1 U lattice midpoint. "
        "KIF2C alone supplies the effective 1/(U² T) removal activity."
    )


free, tip, loaded = (cell.stock(cytosol, label, U) for label in (
    "available_mtus2", "eb1_mtus2", "eb1_mtus2_kif2c",
))
parts: tuple[Component, ...] = (
    Access(pool=tip).named("mtus2_tip_access"),
    TipDelivery(eb=astral.eb1, motor=free, partner=astral.partner, tip=tip, active=loaded,
                lattice=astral.polymer, soluble=astral.soluble, atp=astral.atp_c,
                adp=astral.adp_c, pi=astral.phosphate_c),
)
start: dict[Stock, Quantity] = {free: 0 * U, tip: 0 * U, loaded: 0 * U}
