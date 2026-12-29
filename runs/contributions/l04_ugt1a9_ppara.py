"""Add PPARA-induced UGT1A9 as a minor thyroxine glucuronidation route.

R-HSA-1989758. PMID 12582161: PPARalpha activators raised UGT1A9
expression and activity in human hepatocytes, and a response element
lies at -719 to -706 of the promoter. The abstract gives no fold
change, so only the induced increment is modeled. Select free NCOA1
as the one coactivator and pool the other listed cofactors as
permissive. PPARgamma input is not represented.

PMID 17908920: recombinant UGT1A9 showed definite thyroxine
glucuronidation and was present in all human liver microsomes tested,
but its level, unlike UGT1A1 and UGT1A3, did not track hepatic
activity. Give it one quarter of the UGT1A3 activity scale in
l08_thyroxine. That fraction is assumed, not measured. Catechol
estrogens, named as substrates in PMID 12582161, have no stock here
and are left out.

Each chain takes one ribosome and SEC61 site and stays in the ER.
Each conjugation spends one luminal UDP-glucuronate and one
intracellular T4 and returns one luminal UDP and one glucuronide, the
same product as the UGT1A3 route. Compare a PPARA pulse at fixed
donor transport and T4. Follow T4 left for deiodinases, luminal donor
left for UGT1A1 and UGT1A3, and UDP recycling. Implemented without a
run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l02_slc35d1 as transport, l06_secretory as entry
from runs.contributions.l01_dio3 import t4
from runs.contributions.l02_uggt2 import udp
from runs.contributions.l04_apoa5_ppara import SolubleEntry, ppara_message
from runs.contributions.l07_ncoa1 import free as ncoa1
from runs.contributions.l08_thyroxine import product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Ugt1a9Insertion(SolubleEntry):
    source = (
        "O60656 is an ER membrane enzyme with a luminal catalytic domain. "
        "Pool targeting with initiation as in l06_secretory. Assume 1 T "
        "unit capture and transit and a catalytic template."
    )


class MinorConjugation(Component):
    source = (
        "PMID 17908920. Assume 0.25/(U² T), one quarter of the UGT1A3 "
        "scale, in the dilute limit. Enzyme retained. Protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    hormone: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    conjugate = cycle(rate=activity * enzyme * donor * hormone,
                      per_cycle=[spend(1, donor), spend(1, hormone), form(1, udp), form(1, product)],
                      publish_extent=True)


ugt = cell.stock(cytosol, "er_active_ugt1a9", U)
busy = cell.stock(cytosol, "ugt1a9_sec61_80s", U)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start, message = ppara_message("ugt1a9", ncoa1)
parts += (
    Ugt1a9Insertion(template=message, channel=entry.site, ribosome=entry.free,
                    complex_=busy, lumen=ugt).named("l04_ugt1a9_insertion"),
    # Insertion is the only source. Borrow the UGT1A3 lifetime.
    degradation(ugt, 0.1 / T, source="Borrow the illustrative 10 T lifetime of ER UGT1A3."),
    MinorConjugation(enzyme=ugt, donor=transport.lumen, hormone=t4, udp=udp,
                     product=product).named("l04_ugt1a9_t4_conjugation"),
)
start.update({ugt: 0 * U, busy: 0 * U})
