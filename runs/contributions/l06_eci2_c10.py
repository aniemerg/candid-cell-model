"""MAR03323 RHEA:45755 O75521. Feed the resolved 2E C10 ester
already used by HSD17B4 and ACAA1. Compare octanoylcarnitine
delivery for 2E,4Z C10 versus saturated C10. One NADPH supplies
the diene route, which bypasses one oxygen and peroxide turnover.
Do not also supply these chains to the pooled l01_decr2 substrate.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l01_decr2 as red
from runs.contributions.l06_px_c12_to_c8 import c10_steps
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class DecenoylShift(Component):
    source = (
        "Use l01_decr2 isomerase cohort for ECI2 as in l05_eci2. "
        "Assume trans-3 to trans-2 coefficient 1/(U T) and one tenth "
        "for reverse as in C12 sensitivity runs. No stereochemical "
        "interchange with cis-3. Assume dilute combined load."
    )
    enzyme: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    forward = parameter(1/(U*T), nonnegative=True)
    reverse = parameter(0.1/(U*T), nonnegative=True)
    shift = flow(source=three, target=two, rate=forward * enzyme * three, publish_total=True)
    back = flow(source=two, target=three, rate=reverse * enzyme * two, publish_total=True)


diene = cell.stock(red.peroxisome, "trans2_cis4_deca_dienoyl_coa", U)
three = cell.stock(red.peroxisome, "trans3_decenoyl_coa", U)
two = c10_steps[0]
parts: tuple[Component, ...] = (
    red.DieneReduction(enzyme=red.decr2, diene=diene, donor=red.nadph, spent=red.nadp,
                       intermediate=three).named("px_decr2_c10"),
    DecenoylShift(enzyme=red.isomerase, three=three, two=two),
    Access(pool=two).named("px_2e_decenoyl_access"),
)
start: dict[Stock, Quantity] = {diene: 0 * U, three: 0 * U}
