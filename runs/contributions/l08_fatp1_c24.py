"""MAR09894 RHEA:51833. PMID 12937175 purified murine FATP1
supports C24:0 and C16:0 activation. Lump passage of available
extracellular lignocerate with cytosolic activation. No assertion
that FATP1 alone conducts free acid. Assume rapid access to the ER
pool supplied by ELOVL1. PMID 20937905 supports the link to CERS2
and PMID 18165233 motivates the C24 donor.

At matched KDSR supply compare C16 dihydroceramide and SPHK1 flux
as external C24 increases. Count C24 in bath, thioester and its
own dihydroceramide. Ligation costs one ATP to AMP and PPi.
Acylation uses one sphinganine and returns CoA.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_kdsr import base, coa
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l05_elovl1 import c24
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_fatp1 import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LignocerateCapture(Component):
    source = (
        "Borrow l10_fatp1 dilute C16 activation scale under low combined "
        "loading and equal accessible volumes. Borrow l01_kdsr C16 "
        "unit-input turnover for the C24-specific branch."
    )
    ligase: Stock = reads_amount(U)
    synthase: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    residue: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    ligation = parameter(1 / (U * U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    uptake = cycle(
        rate=ligation * ligase * bath * donor * free,
        per_cycle=[spend(1, bath), move(1, free, activated),
                   move(1, donor, residue), form(1, diphosphate)], publish_extent=True,
    )
    acylate = cycle(
        rate=transfer * synthase * activated * acceptor,
        per_cycle=[move(1, activated, free), move(1, acceptor, lipid)], publish_extent=True,
    )


outside = cell.stock(cytosol, "outside_lignocerate", U)
cers2 = cell.stock(cytosol, "er_active_cers2", U)
product = cell.stock(cytosol, "er_dihydroceramide_c24_0", U)
parts: tuple[Component, ...] = (
    LignocerateCapture(ligase=surface, synthase=cers2, bath=outside, donor=atp_c, residue=amp,
                       diphosphate=ppi, free=coa, activated=c24, acceptor=base, lipid=product),
    synthesis(cers2, 0 * U / T, source="Optional ER CERS2 delivery."),
    degradation(cers2, 0.1 / T, source="Borrow ELOVL1 10 T residence."),
)
start: dict[Stock, Quantity] = {outside: 0 * U, cers2: 0 * U, product: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_cers2 = measured_lifetime("CERS2", cers2)
parts = life_cers2.renew(parts)
start.update(life_cers2.start)
