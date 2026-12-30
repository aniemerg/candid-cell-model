"""MIOX oxygenation feeds AKR1A1 and the existing CRYL1 route.

Q9UGB7 rows 740218 and 740223, RHEA:23696. Prefer the specific
diiron oxygenase reaction over general alcohol dehydrogenase annotations.
Use shared cytosolic oxygen, one O2 per inositol. Water buffered.
No stoichiometric NADPH charge for maintaining the active iron state.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l05_impa1 import inositol
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l08_cryl1 import gulonate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InositolOxidation(Component):
    source = (
        "UniProt P14550, PMID 10510318 and Reactome R-HSA-5661256. "
        "AKR1A1 reduces free D-glucuronate with NADPH. Keep this free "
        "acid distinct from UDP-glucuronate. Assume cytosolic access "
        "and equal synthetic 1 T timescales at unit inputs to separate "
        "initial oxygenation from donor-limited reduction."
    )
    oxygenase: Stock = reads_amount(U)
    o2: Stock = reads_amount(U)
    reductase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    oxidation = parameter(1 / (U * U * T), nonnegative=True)
    reduction = parameter(1 / (U * U * T), nonnegative=True)
    oxidize = cycle(rate=oxidation * oxygenase * substrate * o2,
                    per_cycle=[move(1, substrate, acid), spend(1, o2)], publish_extent=True)
    reduce = cycle(rate=reduction * reductase * acid * donor,
                   per_cycle=[move(1, acid, product), move(1, donor, spent)], publish_extent=True)


miox = cell.stock(cytosol, "active_diiron_miox", U)
akr = cell.stock(cytosol, "active_akr1a1", U)
acid = cell.stock(cytosol, "free_d_glucuronate", U)
route = InositolOxidation(oxygenase=miox, o2=oxygen, reductase=akr, substrate=inositol, acid=acid,
                          product=gulonate, donor=nadph, spent=nadp)
parts: tuple[Component, ...] = (route, Access(pool=inositol).named("myo_inositol_access"), *(
    process for protein in (miox, akr) for process in (
        synthesis(protein, 0.1 * U / T, source="Assume active delivery balancing 1 U."),
        degradation(protein, 0.1 / T, source="Borrow illustrative 10 T CRYL1 lifetime."),
    )
))
# Add inositol and NADPH. Free acid plus reduction extent counts rings
# cleaved. Downstream gulonate oxidation uses the separate NAD pool.
start: dict[Stock, Quantity] = {miox: 1 * U, akr: 1 * U, acid: 0 * U}


# AKR1A1 (UniProt P14550, RHEA:15937) supplies the cytosol pool read by InositolOxidation.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "AKR1A1", akr, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
