"""Sedoheptulose phosphorylation and reversible transaldolase exchange.

At matched sedoheptulose and triose input compare GAPDH consumption
and MPI entry with SHPK active or absent. Each ATP transfers one
phosphate to the C7 sugar. TALDO1 rearranges C7+C3 to C4+C6 while
preserving two sugar phosphates and all ten carbons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_fbp2 import gap, f6p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HeptoseEntry(Component):
    source = (
        "Q9UHJ6 RHEA:23844, PMID 18186520 annotated sedoheptulose Km "
        "0.06 mM at local 100 micromolar/U. Assume 1 U ATP midpoint, "
        "1/T turnover and buffered Mg. Human TALDO1 PMID 18687684. "
        "Borrow isolated E4P F6P / (S7P GAP) equilibrium ratio 0.37 "
        "from PMID 3079759 rat liver study. Assume reverse 1 U/T at "
        "unit inputs. Human-GEM 2.2 MAR09799 permits SHPK reversal. "
        "PMID 18775706 establishes mouse C7 phosphorylation, not ATP "
        "formation. Assume weaker reverse (1% relative Vmax) for sensitivity "
        "and 1 U product midpoints, protons buffered. Compare zero reverse "
        "at matched ADP and S7P to isolate competition with TALDO1."
    )
    kinase: Stock = reads_amount(U)
    transferase: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    ratio = parameter(0.37, nonnegative=True)
    reverse_fraction = parameter(0.01, nonnegative=True)
    _a = atp / (1 * U)
    _b = sugar / (0.6 * U)
    _p = adp / (1 * U)
    _q = seven / (1 * U)
    _capacity = turnover * kinase / (1 + _a + _b + _a * _b + _p + _q + _p * _q)
    phosphorylate = cycle(rate=_capacity * _a * _b,
                          per_cycle=[move(1, sugar, seven), move(1, atp, adp)], publish_extent=True)
    return_phosphate = cycle(rate=reverse_fraction * _capacity * _p * _q,
                             per_cycle=[move(1, seven, sugar), move(1, adp, atp)], publish_extent=True)
    forward = cycle(rate=ratio * exchange * transferase * seven * three,
                    per_cycle=[move(1, seven, four), move(1, three, six)], publish_extent=True)
    reverse = cycle(rate=exchange * transferase * four * six,
                    per_cycle=[move(1, four, seven), move(1, six, three)], publish_extent=True)


shpk = cell.stock(cytosol, "active_shpk", U)
taldo1 = cell.stock(cytosol, "active_taldo1", U)
sugar = cell.stock(cytosol, "sedoheptulose", U)
s7p = cell.stock(cytosol, "sedoheptulose_7_phosphate", U)
e4p = cell.stock(cytosol, "erythrose_4_phosphate", U)
route = HeptoseEntry(kinase=shpk, transferase=taldo1, sugar=sugar, seven=s7p,
                     three=gap, four=e4p, six=f6p, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route,
    *(part for enzyme in (shpk, taldo1) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume balanced unit active supply."),
        degradation(enzyme, 0.05 / T, source="Borrow ribokinase mean lifetime 20 T."),
    )),
)
start: dict[Stock, Quantity] = {shpk: 1 * U, taldo1: 1 * U, sugar: 0 * U, s7p: 0 * U, e4p: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_taldo1 = measured_lifetime("TALDO1", taldo1)
parts = life_taldo1.renew(parts)
start.update(life_taldo1.start)
