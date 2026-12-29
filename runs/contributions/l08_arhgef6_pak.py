"""Q15052 ARHGEF6. Finite alpha-PIX limits a G beta-gamma PAK1 scaffold.

PMID 9659915 (Manser 1998): the PIX SH3 domain binds a proline-rich
PAK sequence with a measured Kd of 24 nM. PMID 12887923 (Li 2003,
mouse myeloid cells and reconstitution): G beta-gamma binds PAK1 and,
through PAK-associated PIX alpha, activates Cdc42. PAK1 acts as the
scaffold. Reactome R-HSA-8964616 carries this route for human.

Mobile ARHGEF6 from l01_parvb_pix pairs with competent PAK1. Free
membrane G beta-gamma from l08_gnai2 docks the pair. Only the docked
ternary complex loads CDC42 here. Every paired PIX is withheld from
beta-IPP and PDLIM5 docking, and every docked G beta-gamma from Gi2
reassembly, so the scarcest of the three caps CDC42 loading.

PAK1 in the pair or ternary is counted there and not in the
competent cohort read by l01_bmp_pak. Its own kinase output at the
complex is not modeled. That is an omission, not a zero. CDC42
follows the owner's buffered nucleotide convention (l11_fgd5).

Niu et al. (PMID 35579278) estimate 6.46e3 ARHGEF6 copies per
primary human hepatocyte, a low total. The owner's 1 U mobile
reference is kept. No copies-to-U conversion or active fraction is
claimed. Without G beta-gamma or PAK1 input nothing here moves.

Compare CDC42-GTP, parvin-docked PIX and Gi2 heterotrimer at equal
G beta-gamma and PAK1 pulses as mobile ARHGEF6 varies. Total PIX is
mobile + docked (owners) + pair + ternary. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_bmp_pak import pak
from runs.contributions.l01_parvb_pix import pix
from runs.contributions.l08_gnai2 import anchor
from runs.contributions.l11_fgd5 import gdp as cdc42_off, gtp as cdc42_on
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PixPakScaffold(Component):
    source = (
        "PMID 9659915 and 12887923. Measured: tight SH3 binding (24 nM), "
        "not converted to U. Assumed: 1/(U T) pairing with a 10 T "
        "residence, five times the 2 T used for weaker contacts, one "
        "G beta-gamma per PAK1, 1/(U T) docking and 2 T membrane "
        "residence. Borrowed: the l11_fgd5 unit exchange 1/(U T) per "
        "active GEF in the dilute limit. Complexes are not retired "
        "here. Mobile PIX and competent PAK1 keep their owners' losses. "
        "PIP3 localization of the output (PMID 12887923) is not resolved."
    )
    gef: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    separation = parameter(0.1 / T, nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    undocking = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=pairing * gef * kinase,
                 per_cycle=[spend(1, gef), spend(1, kinase), form(1, pair)])
    part = cycle(rate=separation * pair,
                 per_cycle=[spend(1, pair), form(1, gef), form(1, kinase)])
    dock = cycle(rate=docking * pair * anchor,
                 per_cycle=[spend(1, pair), spend(1, anchor), form(1, ternary)],
                 publish_extent=True)
    undock = cycle(rate=undocking * ternary,
                   per_cycle=[spend(1, ternary), form(1, pair), form(1, anchor)])
    # The GEF is retained. One bound GDP is replaced on each CDC42.
    activate = flow(source=off, target=on, rate=activity * ternary * off, publish_total=True)


pair = cell.stock(cytosol, "pak1_arhgef6", U)
ternary = cell.stock(cytosol, "membrane_gbg_pak1_arhgef6", U)
scaffold = PixPakScaffold(
    gef=pix, kinase=pak, pair=pair, anchor=anchor, ternary=ternary,
    off=cdc42_off, on=cdc42_on,
).named("l08_arhgef6_pak1_scaffold")
parts: tuple[Component, ...] = (scaffold,)
start: dict[Stock, Quantity] = {pair: 0 * U, ternary: 0 * U}
