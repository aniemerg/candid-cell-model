"""Human-GEM 2.2.0 MAR20075 (CC BY 4.0), RHEA:45381.
At matched ER 20:4 dihydroceramide input vary DEGS2. Follow
phytosphingosine to SPHK2 and arachidonate to ACSL4. Preserve
the C18 base and C20 chain through both branches. Charge one
two-electron equivalent and one oxygen per modified base. Keep resolved chains
apart from l01_degs2 mixed input.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, reads_amount, spend
from runs.contributions import l01_degs2 as deg, l06_acer3 as er
from runs.contributions.l02_sc5d import reduced, oxidized
from runs.contributions.l06_phytosphingosine import base
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ArachidonoylPartition(Component):
    source = (
        "Q6QHC5 RHEA:46544,46364. Extrapolate l01_degs2 split "
        "to this conditional 20:4 cohort without resolving chain "
        "preference. Scale its dilute rate linearly with O2 and "
        "reduced cytochrome b5 at 1 U oxygen and 2 U b5. Use  "
        "two b5 electrons as in l02_sc5d. Buffer water and protons."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    conventional: Stock = reads_amount(U)
    phyto: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    _rate = deg.partition.rate_constant * enzyme * substrate * donor * gas / (2 * U * U)
    hydroxylate = cycle(rate=_rate * deg.partition.hydroxyl_fraction,
                         per_cycle=[move(1, substrate, phyto), move(2, donor, spent), spend(1, gas)],
                         publish_extent=True)
    desaturate = cycle(rate=_rate * (1 - deg.partition.hydroxyl_fraction),
                       per_cycle=[move(1, substrate, conventional), move(2, donor, spent), spend(1, gas)],
                       publish_extent=True)


class Phytoceramidase(er.UnsaturatedCeramidase):
    source = (
        "Q9NUN7 MAR20075, PMC2832947. Borrow 1/T at unit ACER3 in "
        "the combined dilute regime. Assume free phytosphingosine "
        "rapidly accesses the cytosolic face of the ER."
    )


phyto = cell.stock(cytosol, "er_phytoceramide_c20_4", U)
ceramide = cell.stock(cytosol, "er_ceramide_c20_4", U)
parts: tuple[Component, ...] = (
    ArachidonoylPartition(enzyme=deg.active, substrate=er.lipid, conventional=ceramide,
                          phyto=phyto, donor=reduced, spent=oxidized, gas=oxygen),
    Phytoceramidase(enzyme=er.active, substrate=phyto, sphingoid=base, acyl=er.acid),
)
start: dict[Stock, Quantity] = {phyto: 0 * U, ceramide: 0 * U}
