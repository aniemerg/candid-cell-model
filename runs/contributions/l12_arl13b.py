"""Q3SXY8. PMC5663873 mammalian cell labeling supports early
ARL13B palmitoylation, stability and localization. Assume two
palmitates on the mature cohort and delivery to the periciliary
membrane after both transfers. Use an effective active transferase
cohort with unresolved DHHC identity, no specific isoform claim.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_ift140 import surface
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EarlyAcylation(Component):
    source = (
        "Assume two equivalent sites then one, lump enzyme charging "
        "into each transfer and borrow l11_zdhhc7 unit-input rate "
        "of 1/T per site. Buffer protons. Assume stable lipidation "
        "over TULP3 loading and subsequent ciliary residence."
    )
    enzyme: Stock = reads_amount(U)
    nascent: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    first = cycle(rate=2 * transfer * enzyme * nascent * donor,
                  per_cycle=[move(1, nascent, mono), move(1, donor, released)])
    second = cycle(rate=transfer * enzyme * mono * donor,
                   per_cycle=[move(1, mono, mature), move(1, donor, released)], publish_extent=True)


enzyme, nascent, mono = (cell.stock(cytosol, key, U) for key in (
    "arl13b_accessible_acyltransferase", "unmodified_arl13b", "monopalmitoyl_arl13b",
))
parts: tuple[Component, ...] = (
    EarlyAcylation(enzyme=enzyme, nascent=nascent, mono=mono, mature=surface,
                   donor=acyl_c, released=coa),
    Access(pool=nascent).named("nascent_arl13b_access"),
    synthesis(enzyme, 0 * U / T, source="Optional active membrane transferase supply."),
    degradation(enzyme, 0.05 / T, source="Assume 20 T active lifetime."),
    synthesis(nascent, 0 * U / T, source="Optional newly made ARL13B pulse."),
    degradation(nascent, 0.1 / T, source="Assume 10 T unprotected lifetime before acylation."),
)
# Replace mature supply with nascent input. Compare INPP5E retention
# across donor inputs. Count one CoA per step and two lipids per
# completed ARL13B through surface, IFT and ciliary forms.
start: dict[Stock, Quantity] = {s: 0 * U for s in (enzyme, nascent, mono)}
