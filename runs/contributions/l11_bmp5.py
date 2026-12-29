"""Chondrocyte-like autocrine BMP5 pulse with compatible BMP receptors.

At matched BMP2 compare COPII competition and dual SMAD1 marking.
Follow mature-domain dimer equivalents from ER precursor through the
occupied receptor and count occupied once in surface site totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l06_sostdc1 as bmp, l11_copii as coat
from runs.contributions.l09_bmpr1b import GDF5Capture
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DimerRelease(coat.SurfaceDelivery):
    source = (
        "P22003 secreted BMP5. Assume one dimer per ER export slot, "
        "permissive precursor processing and prodomain separation "
        "during a lumped 2 T post-Golgi delivery to extracellular space."
    )


class BmpFiveCapture(GDF5Capture):
    source = (
        "PMID 7811286 BMP receptor binding. Select type I/II sets "
        "permissive for BMP5 as well as BMP2. Assume 1/(U T) capture "
        "and 1/T release as for BMP2 without inferring preference."
    )


class BmpFiveSignal(Component):
    source = (
        "PMID 17541940 primary chondrocyte cultures, BMP5-induced "
        "SMAD1/5/8 phosphorylation. Represent the SMAD1 branch using "
        "shared BMP2 substrate allocation and rate, two transfers per "
        "completion. Assume rapid receptor priming and reset."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    signal = cycle(rate=bmp.kinase.activity * active * substrate * atp,
                   per_cycle=[move(1, substrate, product), move(2, atp, adp)], publish_extent=True)


er, loaded, outbound, golgi, ligand, occupied = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_bmp5_prodimers", "copii_bmp5", "outbound_bmp5", "golgi_bmp5", "bmp5_outside", "bmp5_receptor_units"))
parts: tuple[Component, ...] = (
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound, arrived=golgi).named("bmp5_export"),
    DimerRelease(arrived=golgi, exposed=ligand),
    BmpFiveCapture(ligand=ligand, available=bmp.free, engaged=occupied),
    BmpFiveSignal(active=occupied, substrate=bmp.smad1, product=bmp.smad1_p, atp=bmp.atp_c, adp=bmp.adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
