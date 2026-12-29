"""A cytosolic carotene pulse supplies competing retinal routes.

Compare retinoate formation by ALDH1A3 and retinol recovery by RDH11
at varying oxygen. Count remaining carotene twice for the C20 balance.
Each cleavage consumes one O2 and supplies two aldehyde oxygens.

R-HSA-975635 writes the catalyst as BCMO1 with Fe2+, and the source
below assumed iron-loaded sites rather than counting them. That
assumption is now a step. BCO1 is a non-heme iron dioxygenase, so new
sites arrive without the metal and take one Fe(II) from the labile
cytosolic iron of l09_ferritin, the pool transferrin uptake through
TFRC and TFR2 fills in l01_tfr2 and that ferritin and the other iron
enzymes draw. Loading is reversible, so a site can lose its metal again
and stop cleaving.

That changes how much eligible substrate reaches the next stage: with
no labile iron there is no loaded site and no retinal, however much
carotene is present, and the retinal that ALDH1A3 oxidises to retinoate
and RDH11 reduces to retinol is therefore set by iron supply as well as
by oxygen and carotene. Iron is the third limit on this step and the
only one the file previously hid.

Measured, borrowed, assumed. Measured: the dioxygenase stoichiometry
and the carotene affinity already cited, and the iron requirement of
this enzyme class. Borrowed: the loading form and both of its rates,
1/(U T) on and 1 T residence, taken unchanged from the magnesium
metalation of l03_nt5m, which states that no measured affinity for its
own human enzyme is used either. Assumed: one iron per site. No
affinity of BCO1 for Fe(II), and no competition with the other iron
enzymes beyond the shared labile pool, is claimed. Apo sites keep the
conditional zero supply the loaded cohort had, so this file is still
silent until a tissue cohort is supplied, and now also until iron is.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_nt5m import SiteMetalation
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l09_ferritin import iron
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CentralCleavage(Component):
    source = (
        "Q9HAY6 RHEA:32887, PMID 24668807 dioxygenase stoichiometry. "
        "PMID 17951468 recombinant human BCO1 carotene Km 6 micromolar. "
        "Use l10_aldh1a3 retinoid scale 10 micromolar/U. Assume available "
        "all-trans substrate, iron-loaded sites, 1 U oxygen midpoint and "
        "0.5 cleavages/T per site, giving one retinal/T at saturation "
        "without converting the reported mass-specific activity."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    turnover = parameter(0.5 / T, nonnegative=True)
    _capacity = turnover * enzyme * oxygen / (1 * U + oxygen)
    cleave = cycle(rate=_capacity * substrate / (0.6 * U + substrate),
                   per_cycle=[spend(1, substrate), spend(1, oxygen), form(2, aldehyde)],
                   publish_extent=True)


class IronMetalation(SiteMetalation):
    source = (
        "R-HSA-975635 writes the catalyst as BCMO1 with Fe2+. One "
        "non-heme iron per site, drawn from the labile cytosolic pool "
        "of l09_ferritin and returned on release. The 1/(U T) loading "
        "and 1 T residence are the l03_nt5m magnesium values, borrowed "
        "because no Fe(II) affinity for human BCO1 is used here."
    )


apo = cell.stock(cytosol, "apo_bco1", U)
active = cell.stock(cytosol, "active_bco1", U)
carotene = cell.stock(cytosol, "all_trans_beta_carotene", U)
reaction = CentralCleavage(enzyme=active, substrate=carotene, oxygen=oxygen, aldehyde=retinal)
parts: tuple[Component, ...] = (
    reaction,
    IronMetalation(apo=apo, metal=iron, holo=active).named("l10_bco1_iron_loading"),
    # Loading and loss both draw the apo sites, and release and loss both
    # draw the loaded ones, so each carries one policy here.
    Access(pool=apo).named("apo_bco1_access"),
    Access(pool=active).named("loaded_bco1_access"),
    synthesis(apo, 0 * U / T, source="Conditional carotene-processing tissue cohort."),
    degradation(apo, 0.05 / T, source="Borrow illustrative ALDH1A3 lifetime of 20 T."),
    degradation(active, 0.05 / T, source="Same lifetime; iron loading is not assumed to stabilise."),
)
start: dict[Stock, Quantity] = {apo: 0 * U, active: 0 * U, carotene: 0 * U}
