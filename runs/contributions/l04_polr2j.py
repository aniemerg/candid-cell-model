"""Build the RPB3-containing allotment accepted by l04_polr2b.

Human POLR2J (P52435, RefSeq Gene 5439) and POLR2C form the core
heterodimer. Human cytoplasmic Pol II, doi:10.1038/s41467-026-76334-5,
locates this pair in the larger assembly. Treat capture by a matched
set of remaining components as commitment, without assigning their
order of binding. One J and C remain represented in each captured set
and its downstream polymerase. Compare equal accessory and B/I pulses
with and without J for GPN client delivery. Preassembled sets are
independent inputs. All U and T scales are illustrative.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_polr2b import remainder
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoreCapture(Component):
    source = "Assume 1 T capture at 1 U partners, as in PolIICommitment."
    core: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    allotment: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=capture * core * partners,
        per_cycle=[spend(1, core), spend(1, partners), form(1, allotment)],
    )


third = cell.stock(cytosol, "free_polr2c", U)
eleventh = cell.stock(cytosol, "free_polr2j", U)
pair = cell.stock(cytosol, "rpb3_rpb11", U)
others = cell.stock(cytosol, "pol_ii_sets_missing_rpb2_3_9_11", U)
parts: tuple[Component, ...] = (
    # Borrow reversible occupancy rates 2/(U T), 0.5/T and access limit 2/T.
    CapPartner(cap=third, partner=eleventh, occupied=pair).named("pol_ii_cj_dimer"),
    CoreCapture(core=pair, partners=others, allotment=remainder),
    Access(pool=pair).named("pol_ii_cj_access"),
    *(part for name, stock in (("polr2c", third), ("polr2j", eleventh)) for part in (
        Access(pool=stock).named(name + "_free_access"),
        synthesis(stock, 0 * U / T, source="Pulse selection as for RPB2."),
        degradation(stock, 0.05 / T, source="Borrow RPB2 free lifetime of 20 T."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (third, eleventh, pair, others)}
