"""R-HSA-1602398, PE hydrolyzed to 1-acyl LPE by a secreted PLA2. The
surface machinery is already in l10_spla2_pi: an external enzyme pool,
its capture by PLA2R1, and the released arachidonate joining the pool
FATP4 passes back in. That module took phosphatidylinositol as the
substrate and noted that the group XIIA enzyme Reactome lists as the
catalyst here has the lowest specific activity of the secreted set.
This adds the PE branch on the same enzyme, so the two surface
substrates now compete for it.

What limits the step: the external enzyme cohort of l10_spla2_pi, free
only while PLA2R1 is not holding it and now shared with surface PI, and
the outer-leaflet PE of l11_atp11a. What the product changes next:
hydrolysed PE is PE that ATP11A cannot flip inward, so the inner PE
pool and the ATP spent on flipping both fall; the released arachidonate
joins the outside pool taken up by FATP4 (l08_fatp4) and converted to
arachidonoyl-CoA; external 1-acyl LPE accumulates outside, since this
cell has no outer LPE acyltransferase, re-acylation (R-HSA-1482884 and
R-HSA-1482887) or LPE receptor yet. That is left open, not set to zero.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_fatp4 import aa_out
from runs.contributions.l10_spla2_pi import enzyme
from runs.contributions.l11_atp11a import outer_pe
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SurfacePeHydrolysis(Component):
    source = (
        "R-HSA-1602398 with PLA2G12A Q9BZM1 as catalyst group. PMID "
        "12359733 (Singer 2002) compares the human secreted set on "
        "vesicles and cells; PMID 11031251 reports the group XII "
        "enzyme and its low specific activity. Measured preference "
        "for the phosphatidylethanolamine head group over "
        "phosphatidylcholine is reported for group XII, as recalled "
        "and not re-read here, but no usable rate. Borrowed: the "
        "1/(U T) unit-enzyme law of l10_spla2_pi, taken on the "
        "selected group X enzyme of that module rather than on the "
        "listed group XIIA, which would give a negligible flux. "
        "Assumed: PE is already leaflet-resolved in this cell, so no "
        "exposed share is applied, unlike the 0.1 used for PI there; "
        "the same 0.5 sn-2 arachidonoyl eligibility; one backbone per "
        "PE and one C20 per release. Millimolar bath calcium "
        "saturates the enzyme and is buffered. Water and protons "
        "implicit. A measured group XII rate would replace the "
        "borrowed one and lower this flux."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    eligibility = parameter(0.5, within=(0, 1))
    cleave = cycle(rate=activity * eligibility * enzyme * substrate,
                   per_cycle=[move(1, substrate, product), form(1, acid)], publish_extent=True)


# Owned here: external 1-acyl LPE. The enzyme keeps its owner
# (l10_spla2_pi) with its one policy there, outer PE keeps l11_atp11a
# where its policy is added with this change, and outside arachidonate
# keeps l08_fatp4.
product = cell.stock(cytosol, "outside_1_acyl_lpe", U)
parts: tuple[Component, ...] = (
    SurfacePeHydrolysis(enzyme=enzyme, substrate=outer_pe, product=product,
                        acid=aa_out).named("l06_spla2_pe_hydrolysis"),
)
start: dict[Stock, Quantity] = {product: 0 * U}
