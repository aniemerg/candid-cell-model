'Human Complex Portal CPX-8782, complex-9606.tsv line 1496. VCP-DERL2 AAA ATPase complex. VCP P55072 x6, DERL2 Q9GZP9 x4. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 16449189, 16186509, 28819009, 18208387, 21914798.'

# One unloaded VCP hexamer associates with four DERL2 chain equivalents on the cytosolic face
# of the ER. Interpret one free ER site as one available chain. Assume pairing of two dimers
# before VCP recruitment.
# Spend the same ER sites as OS9 and SEL1L delivery. The client-free complex also withholds VCP
# from other adaptor choices. No extraction or ATP demand is assigned to docking alone.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# One docked state holds six VCP protomers and four derlin equivalents. Dissociation restores
# the intact hexamer and membrane tetramer. Use symmetry factors for pairs of identical chains
# and dimers.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_derl2 import derl2 as right
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vcp import hexamer as left
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Assembly(Component):
    source = 'Human Complex Portal CPX-8782, complex-9606.tsv line 1496. VCP-DERL2 AAA ATPase complex. VCP P55072 x6, DERL2 Q9GZP9 x4. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 16449189, 16186509, 28819009, 18208387, 21914798. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    on = parameter(0.2 / (U * T), nonnegative=True)
    dock = parameter(0.1 / (U * T), nonnegative=True)
    off = parameter(0.05 / T, nonnegative=True)
    scale = parameter(1 * U, within=(0.05, 5))
    form_dimer = cycle(
        rate=on * right * right / 2,
        per_cycle=[spend(2, right), form(1, dimer)], publish_extent=True,
    )
    split_dimer = cycle(rate=off * dimer,
        per_cycle=[spend(1, dimer), form(2, right)])
    form_channel = cycle(
        rate=on * dimer * dimer / 2,
        per_cycle=[spend(2, dimer), form(1, channel)], publish_extent=True,
    )
    split_channel = cycle(rate=off * channel,
        per_cycle=[spend(1, channel), form(2, dimer)])
    associate = cycle(
        rate=dock * left * channel / (1 + (left + channel) / scale),
        per_cycle=[spend(1, left), spend(1, channel), form(1, docked)], publish_extent=True,
    )
    release = cycle(rate=off * docked,
                    per_cycle=[spend(1, docked), form(1, left), form(1, channel)])


dimer = cell.stock(cytosol, "cpx_8782_derlin_dimer", U)
channel = cell.stock(cytosol, "cpx_8782_derlin_tetramer", U)
docked = cell.stock(cytosol, "cpx_8782_client_free_vcp_derlin", U)
route = Assembly(
    left=left, right=right, dimer=dimer, channel=channel,
    docked=docked,
).named("cpx_8782_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=dimer).named("cpx_8782_dimer_access"),
    Access(pool=channel).named("cpx_8782_channel_access"),
)
start: dict[Stock, Quantity] = {
    dimer: 0 * U,
    channel: 0 * U,
    docked: 0 * U,
}
