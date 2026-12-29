"""MAR00494. Share cytosolic cis-9 C16:1-CoA between PORCN and GPAT4.

SCD1 uses two reduced b5 and one oxygen per desaturation. Count both
redox forms of b5. Follow the C16 chain through LPA, or through PORCN
on WNT3A. The LPA path releases one CoA when it takes glycerol-3-P.
Keep this LPA pool separate from saturated LPA pending further acylation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_gpcpd1 import glycerol3p
from runs.contributions.l01_naa80 import coa
from runs.contributions.l02_sc5d import reduced, oxidized
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l03_porcn import donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l11_gpat4 import GlycerolAcylation, enzyme
# SCD is catalytic as the dimer (R-HSA-8854942, PMID 15610069); the pairing
# lives in l11b_scd_dimer and the state is declared with the chain in l11_scd1.
from runs.contributions.l11_scd1 import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PalmitoylDesaturation(Component):
    source = (
        "Human SCD O00767, cis-9 palmitoyl-CoA desaturation. Borrow "
        "the l11_scd1 C18 rate for C16 at low occupancy. Assume rapid "
        "second electron transfer, water and proton buffering."
    )
    sites: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ferrous: Stock = reads_amount(U)
    ferric: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    desaturate = cycle(
        rate=activity * sites * chain * ferrous * gas,
        per_cycle=[move(1, chain, product), move(2, ferrous, ferric), spend(1, gas)],
        publish_extent=True,
    )


class MonoeneEntry(GlycerolAcylation):
    source = "RHEA:44189. Assume GPAT4 C16:1 transfer at dilute C18:1 rate 1/(U² T)."


lpa = cell.stock(cytosol, "er_1_palmitoleoyl_lpa", U)
parts: tuple[Component, ...] = (
    PalmitoylDesaturation(sites=dimer, chain=acyl_c, product=donor, ferrous=reduced,
                          ferric=oxidized, gas=oxygen),
    MonoeneEntry(active=enzyme, donor=donor, acceptor=glycerol3p, product=lpa, released=coa),
    Access(pool=donor).named("palmitoleoyl_coa_access"),
)
start: dict[Stock, Quantity] = {lpa: 0 * U}
