"""MAR20053 RHEA:44021. Compare ACSL1 demand and PAH access
to BH4 with and without an octadecyl ether pulse. Preserve the C18
chain in aldehyde then acid and the C3 backbone in glycerol. Spend
one O2 and BH4 on cleavage and reduce one NAD on oxidation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_stearate import acid
from runs.contributions.l10_sgpl1 import (
    UnsaturatedAldehydeRecovery, dehydrogenase, saturated, odd, nad, nadh,
)
from runs.contributions.l11_agmo import enzyme, glycerol, bh4, oxidized, oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OctadecylCleavage(Component):
    source = (
        "PMID 20643956 coupled AGMO and ALDH3A2 activity. Extend the "
        "l11_agmo oxygen slope 1/(U T) and 1 U BH4 midpoint to trace "
        "C18 ether at assumed 1 U lipid midpoint. Keep existing BH4 "
        "allocation and immediate hemiacetal breakdown. Water buffered."
    )
    sites: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cleave = cycle(rate=activity * sites * gas * lipid / (1 * U + lipid) * donor / (1 * U + donor),
                   per_cycle=[move(1, lipid, chain), form(1, base), spend(1, gas), move(1, donor, spent)],
                   publish_extent=True)


ether = cell.stock(cytosol, "octadecyl_sn_glycerol", U)
aldehyde = cell.stock(cytosol, "octadecanal", U)
parts: tuple[Component, ...] = (
    OctadecylCleavage(sites=enzyme, lipid=ether, donor=bh4, spent=oxidized,
                      gas=oxygen, base=glycerol, chain=aldehyde),
    # Borrow trans-C16 oxidation kinetics at trace C18 on cytosolic ER face.
    UnsaturatedAldehydeRecovery(sites=dehydrogenase, substrate=aldehyde, product=acid,
                                c16=saturated, c17=odd, ox=nad, red=nadh).named("octadecanal_oxidation"),
)
start: dict[Stock, Quantity] = {ether: 0 * U, aldehyde: 0 * U}
