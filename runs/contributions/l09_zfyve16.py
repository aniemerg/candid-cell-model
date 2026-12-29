"""Q7Z3T8. PMIDs 11546807 and 17356069 support endosomal
PI3P recruitment and SMAD1 anchoring. Model the positive arm
only. Use occupied BMP2 receptor units as a proxy for kinase
availability during rapid endosomal excursions. No measured
surface-to-endosome fraction or phosphatase feedback inferred.
Compare SMAD1 phosphorylation against SNX4 lipid availability.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_sostdc1 import bound, smad1, smad1_p, atp_c, adp_c
from runs.contributions.l09_plekhf2 import PhafinRecruitment, product
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndofinDocking(PhafinRecruitment):
    source = (
        "One PI3P and one SMAD1 per scaffold. Assume sequential "
        "1/(U T) encounters and 2 T residence for each partner. "
        "The lipid remains occupied during SMAD1 engagement."
    )


class AnchoredSmadTransfer(Component):
    source = (
        "Borrow l06_sostdc1 double phosphorylation with an assumed "
        "twofold encounter advantage from colocalization. Return "
        "PI3P-bound scaffold and receptor after two ATP transfers."
    )
    receptor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(2 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * held * receptor * atp,
                     per_cycle=[move(1, held, scaffold), form(1, marked), move(2, atp, adp)],
                     publish_extent=True)


free, docked, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_zfyve16", "pi3p_zfyve16", "pi3p_zfyve16_smad1",
))
parts: tuple[Component, ...] = (
    EndofinDocking(inhibitor=free, partner=product, bound=docked).named("endofin_dock"),
    EndofinDocking(inhibitor=docked, partner=smad1, bound=held).named("endofin_anchor"),
    AnchoredSmadTransfer(receptor=bound, held=held, scaffold=docked, marked=smad1_p, atp=atp_c, adp=adp_c),
    *(Access(pool=s).named(f"endofin_{label}_access")
      for s, label in zip(states, ("free", "docked", "held"))),
    synthesis(free, 0 * U / T, source="Optional soluble endofin pulse."),
    degradation(free, 0.05 / T, source="Borrow Phafin2 free lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
