"""Human-GEM MAR03881. CBS feeds CTH. Its C4 product now mixes
with that from SDS. Compare NADH available for lactate production at
fixed B4 and increasing cystathionine. This exchange conserves the
C4 pair and NAD(H). No contribution from matrix ketone bodies.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_ldhb import active
from runs.contributions.l06_cth import ketoacid
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l10_pyruvate import pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaHydroxybutyrateExchange(Component):
    source = (
        "Human serum LDH oxidation PMID 21765 and alpha-HBD assay "
        "DOI 10.1177/000456327200900102. Represent B4 contribution "
        "only. Assume trace C4 occupancy with negligible effect on "
        "pyruvate binding. Borrow 0.795 U pyruvate scale from l03_ldhb, "
        "one tenth of its 2/T turnover at unit dilute inputs and "
        "l06_ldh4 buffered pH 7 oxidation ratio as a C4 proxy."
    )
    tetramer: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    activity = parameter(0.2 / (U * U * T), nonnegative=True)
    ratio = parameter(0.000111, nonnegative=True)
    _scale = activity * tetramer / (1 + competitor / (0.795 * U))
    reduce = cycle(
        rate=_scale * keto * reduced,
        per_cycle=[move(1, keto, hydroxy), move(1, reduced, oxidized)], publish_extent=True,
    )
    oxidize = cycle(
        rate=_scale * ratio * hydroxy * oxidized,
        per_cycle=[move(1, hydroxy, keto), move(1, oxidized, reduced)], publish_extent=True,
    )


hydroxy = cell.stock(cytosol, "s_2_hydroxybutyrate", U)
exchange = AlphaHydroxybutyrateExchange(
    tetramer=active, keto=ketoacid, hydroxy=hydroxy, competitor=pyruvate, oxidized=nad, reduced=nadh,
)
parts: tuple[Component, ...] = (exchange,)
start: dict[Stock, Quantity] = {hydroxy: 0 * U}
