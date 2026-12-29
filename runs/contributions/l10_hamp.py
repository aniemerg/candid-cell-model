"""Q99717. Conditional hepatic iron regulation. Compare surface
ferroportin and ferrous export across BMP9 pulses at fixed FURIN.
Use a small HAMP footprint (0.001 U from background Pol II weight)
with other liver factors permissive. Assume rapid RNA processing and
export, ER targeting and signal removal during translation. Include
one SMAD4, two phospho-SMAD5 and four phosphates per occupied site.
Each completed translation supplies one prohormone. Count uncleaved
secreted chains separately from the mature extracellular pool.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l08_hepcidin import hormone
from runs.contributions.l09_smad5 import trimer
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_bglap import ProOsteocalcin, furin, Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class HepaticSite(PromoterBinding):
    source = (
        "PMC5501149 mouse hepatocyte SMAD1/5 evidence. Represent the "
        "SMAD5 contribution only, without assuming exclusive control. "
        "Borrow ID1 accessibility gate and 1/(U T) binding, 0.5/T off."
    )


class HampMessage(MNTTemplate):
    source = (
        "PMID 17905609 BMP9-responsive primary human hepatocytes. "
        "Borrow MNT productive polymerase fraction for occupied sites."
    )


class HepcidinTransit(ProOsteocalcin):
    source = (
        "PMID 17905609 human hepatocyte FURIN processing and secretion "
        "of unprocessed precursor when cleavage is limited. Assume "
        "shared COPII slots and pro-BGLAP transit rates: 1/(U T) "
        "capture, 1/T cleavage, 0.5/T exit. Only mature hormone "
        "reaches l08_hepcidin via a well mixed extracellular boundary."
    )


site = cell.stock(nucleus, "hepatic_hamp_bre", U)
occupied = cell.stock(nucleus, "hamp_smad5_smad4", U)
message, inactive, busy, er, loaded, outbound, golgi, held, mature, fragment, intact = states = tuple(
    cell.stock(cytosol, "hamp_" + label, U) for label in (
        "mrna", "inactive_rna", "ribosomes", "er_pro", "copii", "outbound", "golgi_pro",
        "furin_bound", "mature", "propeptide", "outside_pro",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=trimer).named("nuclear_smad5_access"),
    HepaticSite(free=trimer, vacant=site, bound=occupied, opened=ac.opened, closed=ac.closed),
    HampMessage(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=occupied, message=message),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=er).named("hamp_translation"),
    tr.MessageDecay(message=message, inactive=inactive).named("hamp_decay"),
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("hamp_exit"),
    HepcidinTransit(pro=golgi, enzyme=furin, held=held, mature=mature, fragment=fragment,
                    intact=intact, secreted=hormone),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, occupied, *states)}
