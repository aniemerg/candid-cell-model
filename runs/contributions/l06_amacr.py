"""Compare conversion of a 1 U (2R)-pristanoyl-CoA pulse with AMACR on or off.

Both stereoisomers and oxidized product retain one acyl-CoA each.
Observe shared catalase turnover and oxygen use by the original ACOX1
cohort when both classes of substrate are supplied.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_catalase import oxygen, peroxide, peroxisome
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BranchedOxidation(Component):
    source = (
        "Q9UHK6 row 743990 (IDA). J Lipid Res review S0022-2275(20)40978-2, "
        "human peroxisomal branched-chain oxidation. Select (2S) for ACOX2 "
        "and assume symmetric AMACR kinetics, buffered FAD and 1 T "
        "racemization time per unit enzyme. Borrow l05_catalase ACOX1 "
        "oxidation coefficient as a scale only. Share oxygen and the "
        "eligible isomer proportionally above 3/T."
    )
    racemase: Stock = reads_amount(U)
    oxidase: Stock = reads_amount(U)
    r: Stock = reads_amount(U)
    s: Stock = reads_amount(U)
    enoyl: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(s, capacity=ceiling * s, grant=proportional)
    gas = share(oxygen, capacity=ceiling * oxygen, grant=proportional)
    conversion = parameter(1 / (U * T), nonnegative=True)
    oxidation = parameter(1 / (U * U * T), nonnegative=True)
    forward = flow(source=r, target=s, rate=conversion * racemase * r)
    reverse = flow(source=s, target=r, rate=conversion * racemase * s)
    oxidize = cycle(
        rate=oxidation * oxidase * s * oxygen,
        per_cycle=[spend(1, s), spend(1, oxygen), form(1, enoyl), form(1, peroxide)],
        publish_extent=True,
    )


amacr = cell.stock(peroxisome, "active_amacr", U)
acox2 = cell.stock(peroxisome, "active_acox2", U)
r = cell.stock(peroxisome, "pristanoyl_coa_2r", U)
s = cell.stock(peroxisome, "pristanoyl_coa_2s", U)
enoyl = cell.stock(peroxisome, "pristenoyl_coa", U)
route = BranchedOxidation(
    racemase=amacr, oxidase=acox2, r=r, s=s, enoyl=enoyl, oxygen=oxygen, peroxide=peroxide,
)
parts: tuple[Component, ...] = (
    route,
    *(synthesis(e, 0.05 * U / T, source="Balanced effective peroxisomal delivery.")
      for e in (amacr, acox2)),
    *(degradation(e, 0.05 / T, source="Synthetic turnover slow relative to a 4 T pulse.")
      for e in (amacr, acox2)),
)
start: dict[Stock, Quantity] = {amacr: 1 * U, acox2: 1 * U, r: 0 * U, s: 0 * U, enoyl: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_acox2 = measured_lifetime("ACOX2", acox2)
parts = life_acox2.renew(parts)
start.update(life_acox2.start)
