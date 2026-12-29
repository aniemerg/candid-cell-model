"""Recover glutathione and formate after endogenous one-carbon release.

Use SELENBP1-derived carbon, tracking the cytosolic aldehyde plus
adduct, thioester and formate. Both intermediates retain one GSH.
Compare GSTO1 access and NADH formation with varying ESD supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_selenbp1 import carbon
from runs.contributions.l05_lss import formate
from runs.contributions.l06_cth import gsh
from runs.contributions.l06_ldh4 import nad, nadh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class FormateRecovery(Component):
    source = (
        "P10768 RHEA:14961 PMID 4768551. PMID 28813411 mammalian "
        "ADH5-dependent endogenous formate production. Assume reversible "
        "GSH adduct formation, NAD-dependent oxidation and hydrolysis "
        "with buffered H+ and water. Match SELENBP1 unit turnover for "
        "each forward step. Assume 2 T spontaneous adduct lifetime and "
        "2/T access for competing oxidation and dissociation."
    )
    aldehyde: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    adduct: Stock = reads_amount(U)
    dehydrogenase: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    oxidation = parameter(1 / (U * U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(adduct, capacity=limit * adduct, grant=proportional)
    bind = cycle(rate=capture * aldehyde * thiol, per_cycle=[move(1, aldehyde, adduct), spend(1, thiol)])
    leave = cycle(rate=release * adduct, per_cycle=[move(1, adduct, aldehyde), form(1, thiol)])
    oxidize = cycle(rate=oxidation * dehydrogenase * adduct * cofactor,
                    per_cycle=[move(1, adduct, ester), move(1, cofactor, reduced)], publish_extent=True)
    hydrolyze = cycle(rate=cleavage * hydrolase * ester,
                      per_cycle=[move(1, ester, product), form(1, thiol)], publish_extent=True)


adh5, esd, adduct, ester = (
    cell.stock(cytosol, name, U) for name in
    ("active_adh5", "active_esd", "s_hydroxymethylglutathione", "s_formylglutathione")
)
parts: tuple[Component, ...] = (
    FormateRecovery(aldehyde=carbon, thiol=gsh, adduct=adduct, dehydrogenase=adh5,
                    cofactor=nad, reduced=nadh, ester=ester, hydrolase=esd, product=formate),
    *(part for protein in (adh5, esd) for part in (
        synthesis(protein, 0.1 * U / T, source="Assume steady unit supply as for SELENBP1."),
        degradation(protein, 0.1 / T, source="Borrow SELENBP1 mean lifetime of 10 T."),
    )),
)
start: dict[Stock, Quantity] = {adh5: 1 * U, esd: 1 * U, adduct: 0 * U, ester: 0 * U}
