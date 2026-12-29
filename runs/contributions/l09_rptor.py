"""Q8N122. PMC4786734 shows mTOR-dependent phosphorylation of
mouse ATG13 S258. PMC8865292 maps this to human S259. Select a
conditional branch on the pre-existing RAPTOR-docked complex.
RAPTOR recruits and mTOR transfers. Keep the ULK1 inhibitory
mark and require both marks to reset before renewed engagement.
This delay is a sensitivity assumption. No independent sufficiency
of the ATG13 mark for autophagy inhibition is inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_mtor_ulk import pair, active, inhibited, atp_c, adp_c, phosphate_c as phosphate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RaptorDualTransfer(Component):
    source = (
        "Count one ATP per site. Assume ATG13 first, ULK1 S758 "
        "second, and reverse ATG13 before the existing S758 reset. "
        "Borrow 1 T ULK1 transfer and 2 T reset at unit inputs. "
        "Use generic phosphatase activity with water buffered."
    )
    docked: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    entry = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(0.5 / (U * T), nonnegative=True)
    mark_atg13 = cycle(rate=entry * docked * atp,
                       per_cycle=[move(1, docked, first), move(1, atp, adp)])
    release = cycle(rate=completion * first * atp,
                    per_cycle=[move(1, first, double), form(1, receptor), move(1, atp, adp)])
    erase = cycle(rate=hydrolysis * double * enzyme,
                  per_cycle=[move(1, double, single), form(1, pi)])


first = cell.stock(cytosol, "raptor_bound_ulk1_atg13_ps259", U)
double = cell.stock(cytosol, "ulk1_ps758_atg13_ps259", U)
enzyme = cell.stock(cytosol, "atg13_ps259_phosphatase_activity", U)
# Compare free mTORC1 and Beclin priming with entry off and on.
# Count first in both assemblies, double only in initiation complex.
route = RaptorDualTransfer(docked=pair, first=first, receptor=active, double=double,
                           single=inhibited, atp=atp_c, adp=adp_c, enzyme=enzyme, pi=phosphate)
parts: tuple[Component, ...] = (
    route,
    synthesis(enzyme, 0.1 * U / T, source="Assume balanced 1 U reset activity."),
    degradation(enzyme, 0.1 / T, source="Borrow ULK1 phosphatase lifetime."),
)
start: dict[Stock, Quantity] = {first: 0 * U, double: 0 * U, enzyme: 1 * U}
