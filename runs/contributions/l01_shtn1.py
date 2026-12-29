"""Neuronal growth cone pulse. J Cell Biol 210:663 (2015),
shootin1-cortactin binding enhanced by PAK1 phosphorylation.
Test whether local partition into clutch contacts limits cortactin
available for FGD1 and thus CDC42 exchange. Assume spatial exclusion,
without inferring overlapping epitopes. Count bound in both totals
and two phosphates in each marked or engaged shootin1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_bmp_pak import pak, on, atp_c, adp_c
from runs.contributions.l01_fgd1 import scaffold
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ShootinClutch(Component):
    source = (
        "Pool S101 and S249 transfer in one effective event, assuming "
        "two ATP available together and weak basal binding negligible. "
        "Borrow 1 U CDC42-GTP half activation from BMP relay with lipid "
        "permissive. Assume 1 T dual marking at unit active enzyme and "
        "ATP. Match FGD1 1 T unit-stock recruitment and 2 T residence."
    )
    kinase: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    naive: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * signal / (1 * U + signal) * naive * atp * atp,
                 per_cycle=[move(1, naive, marked), move(2, atp, adp)])
    dock = cycle(rate=capture * marked * site,
                 per_cycle=[move(1, marked, engaged), spend(1, site)], publish_extent=True)
    detach = cycle(rate=release * engaged, per_cycle=[move(1, engaged, marked), form(1, site)])


naive, marked, engaged = (
    cell.stock(cytosol, name, U) for name in ("shootin1a", "dual_p_shootin1a", "cortactin_p_shootin1a")
)
parts: tuple[Component, ...] = (
    ShootinClutch(kinase=pak, signal=on, atp=atp_c, adp=adp_c, naive=naive,
                  marked=marked, site=scaffold, engaged=engaged),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (naive, marked, engaged)}
