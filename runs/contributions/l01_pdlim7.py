"""Optional adherent smooth muscle pulse. PMID 30404826 links
PDLIM5/7 to Src-family YAP phosphorylation and nuclear localization.
Test PDLIM7 alone at fixed adhesion tension. Assume YAP can supply
the unresolved cofactor of l04_tead1 (doi:10.1161/CIRCRESAHA.118.314187).
This particular cofactor requirement for SLC1A5 is hypothetical.
Vary positioned PDLIM7 with unpartnered TEAD1 replacing competent
input. Count one YAP per complex including promoter-bound TEAD1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l04_tead1 import factor
from runs.contributions.l12_met_pxn import enzyme, atp_c, adp_c, reaction
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class AdhesionYap(Component):
    source = (
        "Assume one accessible YAP per localized Enigma site and a "
        "permissive active adhesion Src fraction. Borrow paxillin unit "
        "transfer rate. Pool one effective tyrosine mark and nuclear "
        "entry, ignoring reversal in this pulse. Assume 1 T encounters "
        "at unit partners as for TEAD1 promoter loading."
    )
    site: Stock = reads_amount(U)
    yap: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    tead: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(bound, capacity=ceiling * bound, grant=proportional)
    dock = cycle(rate=capture * site * yap, per_cycle=[move(1, yap, bound), spend(1, site)])
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, yap), form(1, site)])
    import_yap = cycle(rate=reaction.activity * kinase * bound * atp,
                       per_cycle=[move(1, bound, inside), form(1, site), move(1, atp, adp)],
                       publish_extent=True)
    pair = cycle(rate=capture * inside * tead, per_cycle=[move(1, tead, competent), spend(1, inside)])


site = cell.stock(cytosol, "adhesion_pdlim7", U)
yap = cell.stock(cytosol, "mobile_yap1", U)
bound = cell.stock(cytosol, "pdlim7_yap1", U)
inside = cell.stock(nucleus, "imported_py_yap1", U)
tead = cell.stock(nucleus, "unpartnered_tead1", U)
parts: tuple[Component, ...] = (
    AdhesionYap(site=site, yap=yap, bound=bound, kinase=enzyme, atp=atp_c, adp=adp_c,
                inside=inside, tead=tead, competent=factor),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, yap, bound, inside, tead)}
