"""Conditional FGF23 precursor pulse in a compatible secretory cell.

Compare furin cleavage and GALNT1 donor use with FAM20C disabled.
Supply lumenal ATP explicitly. Count precursor, phosphorylated, protected
and one of each fragment pair to recover the number of FGF23 molecules.
Count the C-terminal phosphopeptide and intact marked pool for ATP loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_galnt1 import donor
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l06_cdh1_cleavage import furin
from runs.protein_turnover import synthesis, degradation


class FgfProcessing(Component):
    source = (
        "Q8IXL6 RHEA:17989. PMID 23754375 reports Golgi casein kinase "
        "activity, UniProt Km 0.8 micromolar Mn-ATP. Treat lumenal ATP "
        "as Mn-accessible with a synthetic 1 U midpoint. PMID 24706917 "
        "FGF23 phosphorylation blocks protective GalNAc-T3 modification "
        "and favors furin cleavage. Assume exclusive first marks and "
        "negligible unmarked cleavage during this pulse. Match GALNT1 "
        "unit hazard at 1 U ATP and kinase, cap at two such hazards "
        "and assume 1 T processing at unit furin. Buffer water and pH."
    )
    kinase: Stock = reads_amount(U)
    transferase: Stock = reads_amount(U)
    furin: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    carboxyl: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    phosphorylation = parameter(2 / (U * T), nonnegative=True)
    glycosylation = parameter(1 / (U * U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(precursor, capacity=ceiling * precursor, grant=proportional)
    mark = cycle(rate=phosphorylation * kinase * precursor * atp / (atp + 1 * U),
                 per_cycle=[move(1, precursor, marked), move(1, atp, adp)], publish_extent=True)
    protect = cycle(rate=glycosylation * transferase * precursor * donor,
                    per_cycle=[move(1, precursor, protected), move(1, donor, udp)], publish_extent=True)
    cut = cycle(rate=cleavage * furin * marked,
                per_cycle=[move(1, marked, carboxyl), form(1, amino)], publish_extent=True)


kinase, transferase, precursor, marked, protected, amino, carboxyl, atp, adp = (
    golgi_stock(name) for name in (
        "active_fam20c", "active_galnt3", "fgf23", "phospho_fgf23", "galnac_fgf23",
        "fgf23_n_fragment", "fgf23_phospho_c_fragment", "atp", "adp",
    )
)
route = FgfProcessing(kinase=kinase, transferase=transferase, furin=furin,
                      precursor=precursor, marked=marked, protected=protected, amino=amino,
                      carboxyl=carboxyl, atp=atp, adp=adp, donor=donor, udp=udp)
parts: tuple[Component, ...] = (
    route,
    *(synthesis(s, 0.05 * U / T, source="Assume steady 1 U Golgi delivery.") for s in (kinase, transferase)),
    *(degradation(s, 0.05 / T, source="Borrow GALNT1 synthetic 20 T lifetime.") for s in (kinase, transferase)),
)
start: dict[Stock, Quantity] = {
    kinase: 1 * U, transferase: 1 * U, precursor: 0 * U, marked: 0 * U, protected: 0 * U,
    amino: 0 * U, carboxyl: 0 * U, atp: 0 * U, adp: 0 * U,
}
