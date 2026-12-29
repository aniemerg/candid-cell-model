"""PMID 25898167 and PMC9582633. Endogenous ARL8A and ARL8B
localization depends on myrlysin. Select one BORCS5 per matched
complement of the other seven BORC components. Reserve distinct
sets from intact BLOC-1. Assume recruitment of already GTP-loaded
ARL8A with one accessible site per central lysosome, without
assigning nucleotide exchange to BORC.

Use the l12_klc2_skip ARL8 cargo cohort for both paralogs assuming
equal adaptor competence. Compare peripheral delivery and mobile
kinesin at matched lysosome and ARL8A inputs as BORCS5 varies.
Count one GTP and ARL8 per recruited organelle through transport.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l12_klc2_skip import arrived
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LysosomeRecruitment(Component):
    source = (
        "Assume reusable BORC at the lysosomal surface, initial "
        "1/T recruitment at unit partners like PLEKHM2 capture. "
        "Ignore ARL8 dissociation over this transport window."
    )
    coat: Stock = reads_amount(U)
    arl: Stock = reads_amount(U)
    organelle: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    rate = parameter(1 / (U * U * T), nonnegative=True)
    recruit = cycle(rate=rate * coat * arl * organelle,
                    per_cycle=[move(1, organelle, ready), spend(1, arl)], publish_extent=True)


five, others, coat, arl, central = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_borcs5", "borc_remaining_seven_sets", "assembled_borc", "mobile_arl8a_gtp",
    "central_lysosome_before_arl8",
))
parts: tuple[Component, ...] = (
    SkaPairing(first=five, second=others, pair=coat).named("borcs5_assembly"),
    LysosomeRecruitment(coat=coat, arl=arl, organelle=central, ready=arrived),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
