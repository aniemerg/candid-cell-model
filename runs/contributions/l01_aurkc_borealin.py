"""Q53HL2 with Q9UQB9. PMID 17956729: Borealin, survivin and the
INCENP N terminus form a three-helix bundle that localizes the
passenger complex. The kinase binds the INCENP C terminus. Borealin
and Aurora C therefore share membership through INCENP and do not
bind each other here. PMID 15316025: Aurora C with INCENP
phosphorylates H3. Slattery 2008, Cell Cycle 7:787, reports Aurora C
with Borealin in mitotic cells.

l05_incenp_c stops at the active Aurora C:INCENP pair and l12_incenp
gives Borealin only to Aurora B pairs. Let the active Aurora C pair
take one free Borealin, then one free survivin, to form a complete
Aurora C passenger complex that keeps marking H3S10 on K9me3 tails.
Borealin and survivin are the existing mitotic free pools, so the
Aurora B and Aurora C branches now compete for both, and either
Borealin or Aurora C can limit this complex.

Aurora C is mainly germline. This is an optional paralog pulse and
is off without primed Aurora C. At fixed INCENP and survivin vary
Borealin or Aurora C. Compare Aurora B kit formation, KNL1 and MCAK
marking by the Aurora B complex, and HP1 occupancy. Kit holds one
INCENP, Aurora C and Borealin with two scaffold phosphates. The
complex adds one survivin. PMID 35579278 EV2 Table 3 row 6094, 3.4e4
CDCA8 copies in non-dividing hepatocytes, sets no mitotic pool or U.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_aurkc import AuroraHistoneSwitch, active, dual
from runs.contributions.l07_setdb2 import me3
from runs.contributions.l09_cul9 import client
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_incenp import borealin
from runs.nuclear_inventory import cell, nucleus


class AuroraCPassenger(Component):
    source = (
        "PMID 17956729 for stoichiometry, one each of INCENP, "
        "Borealin and survivin per kinase. Assumed: Borealin first "
        "as in l12_incenp, 1/(U T) encounters matching the Aurora B "
        "branch, no dissociation or loss of kit or complex during "
        "the mitotic pulse. Localization is pooled with assembly."
    )
    pair: Stock = reads_amount(U)
    borealin: Stock = reads_amount(U)
    kit: Stock = reads_amount(U)
    survivin: Stock = reads_amount(U)
    complex: Stock = reads_amount(U)
    rate = parameter(1 / (U * T), nonnegative=True)
    allocate = cycle(rate=rate * pair * borealin,
                     per_cycle=[move(1, pair, kit), spend(1, borealin)], publish_extent=True)
    complete = cycle(rate=rate * kit * survivin,
                     per_cycle=[move(1, kit, complex), spend(1, survivin)], publish_extent=True)


class LocalizedAuroraC(AuroraHistoneSwitch):
    source = (
        "PMID 15316025 H3 phosphorylation by Aurora C with INCENP. "
        "Assume the complete complex keeps the unit activity of the "
        "pair on the same exposed K9me3 tails. A localization gain "
        "from Borealin and survivin is not quantified."
    )


kit = cell.stock(nucleus, "incenp_cdca8_aurkc_kit", U)
complex_c = cell.stock(nucleus, "aurkc_incenp_cdca8_birc5_cpc", U)
parts: tuple[Component, ...] = (
    AuroraCPassenger(pair=active, borealin=borealin, kit=kit, survivin=client,
                     complex=complex_c).named("l01_aurkc_borealin_assembly"),
    LocalizedAuroraC(kinase=complex_c, tail=me3, dual=dual, donor=atp_c,
                     spent=adp_c).named("l01_aurkc_cpc_h3s10"),
)
start: dict[Stock, Quantity] = {kit: 0 * U, complex_c: 0 * U}
