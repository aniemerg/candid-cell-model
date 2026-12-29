"""Separate PI3KC2alpha pit synthesis from INPP4A endosomal turnover.

Compare SNX9 capture and downstream PIKfyve supply across matched
PI(3,4)P2 pulses. Count both new endosomal lipid intermediates and
one phosphate liberated per PI3P formed. Bound pit lipid stays protected.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l08_mcc import early, gtp
from runs.contributions.l09_spg11 import patch
from runs.contributions.l10_inpp5k import pair
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EndosomalFourPhosphatase(Component):
    source = (
        "Q96PE3 RHEA:17193, PMC6983852 spatial segregation of lipid "
        "synthesis and INPP4A turnover in mammalian cells. Assume bulk "
        "entry from the free surface pool at the Sac2 0.5/T scale "
        "per Rab5 patch and 2/T lipid access. Water buffered. Use "
        "unit hydrolysis at 1 U enzyme, with surviving PI3P joining "
        "late sites at the MCC maturation hazard per active Rab7."
    )
    enzyme: Stock = reads_amount(U)
    rab5: Stock = reads_amount(U)
    rab7: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    entry = parameter(0.5 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    maturation = parameter(1 / (U * T), nonnegative=True)
    access = share(surface, capacity=ceiling * surface, grant=proportional)
    enter = flow(source=surface, target=substrate, rate=entry * rab5 * surface)
    convert = cycle(rate=activity * enzyme * substrate,
                    per_cycle=[move(1, substrate, product), form(1, pi)], publish_extent=True)
    mature = flow(source=product, target=late, rate=maturation * rab7 * product, publish_total=True)


enzyme, substrate, product = (
    cell.stock(cytosol, name, U) for name in
    ("early_endosomal_inpp4a", "early_endosomal_pi34p2", "early_endosomal_pi3p")
)
parts: tuple[Component, ...] = (
    EndosomalFourPhosphatase(enzyme=enzyme, rab5=early, rab7=gtp, surface=pair,
                             substrate=substrate, product=product, late=patch, pi=phosphate_c),
    synthesis(enzyme, 0.05 * U / T, source="Assume steady unit membrane supply."),
    degradation(enzyme, 0.05 / T, source="Borrow Sac2 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, substrate: 0 * U, product: 0 * U}
