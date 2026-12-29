"""Cell S0092867415008454. Extrapolate the embryonic stem cell
pro-miRNA mechanism to a supplied human MIR17HG precursor with
inhibitory structure. Keep this pulse distinct from MYCN-induced
templates. Separate the miR-92a region as an accounting step,
without inferring early excision. Require ISY1 and zinc-loaded
CPSF3 for access to the remaining five regions. Assume other
associated factors permissive and water buffered.

At matched primary input vary ISY1 for Dicer use and miR-17 versus
miR-92a delivery. Follow free CPSF73 for CPSF100 assembly and ISY1
for IBC formation. Count one of each partner per held precursor.
Each primary carries six regions, each released exactly once.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_cpsf2 as cleavage, l04_ibc as ibc, l07_mycn_mir17 as cluster
from runs.nuclear_inventory import cell, nucleus


class ProMirProcessing(Component):
    source = (
        "Borrow 1 T exposure from MIR17HG, then assume 1 T unit "
        "recruitment and 1 T cleavage as for cluster processing."
    )
    primary: Stock = reads_amount(U)
    masked: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    c: Stock = reads_amount(U)
    d: Stock = reads_amount(U)
    e: Stock = reads_amount(U)
    f: Stock = reads_amount(U)
    expose = parameter(1 / T, nonnegative=True)
    bind = parameter(1 / (U * U * T), nonnegative=True)
    process = parameter(1 / T, nonnegative=True)
    separate = cycle(rate=expose * primary, per_cycle=[move(1, primary, masked), form(1, f)])
    recruit = cycle(rate=bind * masked * factor * enzyme,
                    per_cycle=[move(1, masked, held), spend(1, factor), spend(1, enzyme)])
    cut = cycle(rate=process * held, per_cycle=[
        spend(1, held), form(1, factor), form(1, enzyme),
        form(1, a), form(1, b), form(1, c), form(1, d), form(1, e),
    ], publish_extent=True)


primary, masked, held = (
    cell.stock(nucleus, key, U) for key in
    ("structured_mir17hg", "masked_mir17hg_five", "isy1_cpsf3_mir17hg")
)
parts: tuple[Component, ...] = (
    ProMirProcessing(primary=primary, masked=masked, held=held, factor=ibc.isy1, enzyme=cleavage.cpsf73,
                     a=cluster.regions[0], b=cluster.regions[1], c=cluster.regions[2],
                     d=cluster.regions[3], e=cluster.regions[4], f=cluster.regions[5]),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (primary, masked, held)}
