"""SNX3-retromer holds endocytosed WLS until its carrier leaves.

At a matched endocytosed WLS pulse vary the VPS26B retromer trimer or
early endosomal PI3P. Compare WLS returned to the Golgi and ER for the
next WNT3A, WLS lost to the lysosomal branch, and the trimers left for
generic retromer cargo and the V2 receptor. Each complex holds one WLS
and one trimer. The trimer returns when the carrier departs. Count WLS
in the complex as well as the l11_dop1b states. Silent without the WLS
pulse or without early PI3P. Implemented without execution. No
behavior here has been exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_dop1b import mobile as carrier, wls
from runs.contributions.l11_inpp4a import product as early_pi3p
from runs.contributions.l11_vps26b import free as trimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RetromerWlsAssociation(Component):
    source = (
        "R-HSA-3247839 inputs VPS35:VPS29:VPS26, SNX3 and early "
        "endosomal WLS Q5T9L3, output WLS:retromer. PMID 18160348 "
        "(measured, fly and mammalian cells): Vps35 colocalizes with "
        "and binds Wls in endosomes, and Wls is unstable without "
        "retromer. PMID 18193032 (fly): without Vps35 or Vps26 Wls is "
        "degraded and Wg secretion falls. PMID 21725319: SNX3 binds "
        "the cargo-selective trimer directly and Wls recycling needs "
        "no SNX1-SNX2 or SNX5-SNX6. PMID 11433298: the SNX3 PX domain "
        "binds PtdIns(3)P, which places it on early endosomes. "
        "l11_dop1b reads the trimer as an unoccupied proxy for its "
        "DOP1B-sensitive fraction. Add the occupied complex here, "
        "independent of DOP1B. SNX3 is not a stock. Assume it is "
        "nonlimiting once early PI3P is present, with an assumed 0.1 U "
        "PI3P midpoint, PI3P read and not consumed. Borrow the "
        "l11_vps26b 1/(U T) capture and 1/T carrier exit, and assume "
        "0.5/T unproductive release. The carrier joins the l11_dop1b "
        "retrieval carriers and their Golgi fusion and ER return. "
        "The 0.25/T lysosomal miss of l11_dop1b competes for free "
        "endocytosed WLS only. Trimer sharing stays with "
        "l11_avpr2_endosome and WLS sharing with l11_dop1b. Hepatocyte "
        "WLS 8.14e3 copies/cell (PMID 35579278 EV2 Tab3 row 6264) is "
        "whole-cell and not mapped to U."
    )
    cargo: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    midpoint = parameter(0.1 * U, within=(0.001, 1000))
    off = parameter(0.5 / T, nonnegative=True)
    exit_rate = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * cargo * trimer * lipid / (midpoint + lipid),
                 per_cycle=[move(1, cargo, held), spend(1, trimer)])
    unbind = cycle(rate=off * held, per_cycle=[move(1, held, cargo), form(1, trimer)])
    depart = cycle(rate=exit_rate * held,
                   per_cycle=[move(1, held, carrier), form(1, trimer)], publish_extent=True)


held = cell.stock(cytosol, "snx3_retromer_wls", U)
parts: tuple[Component, ...] = (
    RetromerWlsAssociation(cargo=wls, trimer=trimer, lipid=early_pi3p, held=held,
                           carrier=carrier).named("l11_wls_retromer_association"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
