"""O15085 with Q96PX9. PMID 32203420, A549 epithelial junction
formation: PLEKHG4B associates with LARG and PDZ-RhoGEF. Its
knockdown leaves myosin active late in junction formation and
blocks the change to closed junctions, and ROCK inhibition or loss
of LARG and PDZ-RhoGEF reverts this. PMIDs 10026210 and 10526156
establish PDZ-RhoGEF as a RhoA exchange factor.

The state that matters is PDZ-RhoGEF held by junctional PLEKHG4B.
It cannot be activated toward RhoA. The responding substrate is
membrane RhoA-GDP, with less RhoA-GTP and DIAPH1 growth downstream.
Draw PDZ-RhoGEF from the existing reserve that CELSR1 contacts and
plexin-B1 also use, so those routes see less of it. The generic
active RhoA GEF pool is not drawn directly. LARG is not resolved.

Only ANXA2-localized PLEKHG4B restrains, so the effect needs
calcium, PI(4,5)P2 and annexin sites as in l12_plekhg4b. Vary
PLEKHG4B at fixed reserve and CELSR1 contact. Compare RhoA-GTP,
DIAPH1 polymer and CDC42-GTP. The held state counts one junctional
PLEKHG4B unit with its lipid and annexin, and one PDZ-RhoGEF.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_fgd5 import gdp as resting, gtp as active
from runs.contributions.l12_celsr1 import reserve
from runs.contributions.l12_plekhg4b import junction
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GefRestraint(SkaPairing):
    source = (
        "PMID 32203420 gives association and the direction of the "
        "RhoA-ROCK effect. Catalytic inhibition is represented as "
        "1:1 sequestration, an assumption. Borrow 1/(U T) capture "
        "and 2 T residence from junctional docking in l12_plekhg4b."
    )


class HeldCdc42Exchange(Component):
    source = (
        "PMIDs 32203420 and 33310911 CDC42 exchange by PLEKHG4B. "
        "No change in this activity on PDZ-RhoGEF binding is "
        "reported. Assume the held unit keeps the junctional "
        "1/(U^2 T) exchange so that only the RhoA side is restrained."
    )
    enzyme: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    switched: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    exchange = cycle(rate=activity * enzyme * inactive * donor,
                     per_cycle=[move(1, inactive, switched), move(1, donor, released)],
                     publish_extent=True)


held = cell.stock(cytosol, "anxa2_pip2_plekhg4b_pdzrhogef", U)
parts: tuple[Component, ...] = (
    GefRestraint(first=junction, second=reserve, pair=held).named("l01_plekhg4b_pdzrhogef_restraint"),
    HeldCdc42Exchange(enzyme=held, inactive=resting, switched=active, donor=gtp,
                      released=gdp).named("l01_plekhg4b_held_cdc42_exchange"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
