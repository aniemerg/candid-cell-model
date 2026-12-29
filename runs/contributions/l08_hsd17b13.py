"""One retinol pulse partitions between RBP1/LRAT and droplet oxidation.

Q7Z5P4 rows 509998–510000 (RHEA:21284, EXP) and 510129 (IDA).
doi:10.1002/hep.30350 supports retinol oxidation by droplet-associated
human HSD17B13 in cell assays. Use competent full-length protein on the
cytosolic face. Assume freely exchanging retinol at the interface and
no direct transfer from RBP1. Cytosolic NAD+ supplies the redox pair.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l05_pnpla2 import tag
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rbp1 import retinol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DropletAssociation(Component):
    """R-HSA-8862380. The droplet-associated pool is reached, not supplied.

    Added when that event was wired. Before it, this module supplied the
    droplet-associated enzyme directly at 1 U and the label "droplet_active"
    carried the association by assertion. Here the supply makes free
    cytosolic protein and the droplet amount gates how much of it is on a
    droplet, so the limiting free partner is the unbound enzyme and the
    reaction that sees the change is the retinol oxidation below: with no
    droplet there is no bound enzyme and no retinal, and anything that
    changes droplet amount, PNPLA2 lipolysis in l05_pnpla2, CIDEA transfer
    in l03_cidea or the PLIN2 coat in l09_plin2, now reaches retinol
    oxidation and so the RBP1 and LRAT partition in l11_rbp1.
    """

    source = (
        "Measured: Reactome R-HSA-8862380, 'HSD17B13 binds lipid droplets', "
        "whose references are Liu et al. 2007 Acta Biochim Pol 54:213 (PMID "
        "17311113), the cloning and expression of this short-chain "
        "dehydrogenase, and Su et al. 2014 Proc Natl Acad Sci USA 111:11437 "
        "(PMID 25028495), a comparative proteomic study that found "
        "17beta-HSD13 on hepatic lipid droplets in fatty liver disease; "
        "doi:10.1002/hep.30350, already cited "
        "above, reports the oxidation by droplet-associated human HSD17B13 "
        "in cell assays. No association constant is reported in any of them. "
        "Assumed: all three constants and the form. Association is written "
        "first order in free enzyme and saturable in droplet amount with a "
        "1 U midpoint, the nondepleting effector scale used elsewhere in "
        "this cell, and dissociation first order at 0.2/T, a 5 T residence; "
        "the pair leaves most of the enzyme on the droplet at unit droplet "
        "amount. What this absorbs: the droplet is read and not consumed, so "
        "no surface area is allocated and HSD17B13 does not compete with the "
        "perilipins or CIDEA for surface the way l09_plin2 covers TAG "
        "equivalents. That competition is the next refinement and would need "
        "the shared droplet pool to carry an allocation policy of its own. "
        "The droplet handle is the sn-2 palmitoyl cohort of l05_pnpla2, the "
        "only resolved droplet in this cell, which understates total droplet "
        "surface."
    )
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    droplet: Stock = reads_amount(U)
    association = parameter(1 / T, nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    dissociation = parameter(0.2 / T, nonnegative=True)
    attach = flow(
        source=free, target=bound,
        rate=association * free * droplet / (midpoint + droplet), publish_total=True,
    )
    detach = flow(source=bound, target=free, rate=dissociation * bound, publish_total=True)


class RetinolOxidation(Component):
    source = (
        "RHEA:21284 forward pulse, buffered H+. Assume low load and "
        "negligible product inhibition. Match the direct LRAT hazard "
        "of 0.25/T at 1 U enzyme and 1 U cosubstrate. Stop at retinal "
        "without inferring subsequent acid production."
    )
    enzyme: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    oxidize = cycle(
        rate=activity * enzyme * alcohol * oxidized,
        per_cycle=[move(1, alcohol, aldehyde), move(1, oxidized, reduced)],
        publish_extent=True,
    )


free = cell.stock(cytosol, "cytosolic_hsd17b13", U)
active = cell.stock(cytosol, "droplet_active_hsd17b13", U)
retinal = cell.stock(cytosol, "all_trans_retinal", U)
oxidation = RetinolOxidation(enzyme=active, alcohol=retinol, aldehyde=retinal,
                             oxidized=nad, reduced=nadh)
association = DropletAssociation(free=free, bound=active, droplet=tag)
# The supply now makes free cytosolic protein and the association above puts it
# on the droplet, so the enzyme has one birth and reaches its working form by a
# modelled step rather than by its label. Each form is drawn by that step and by
# its own loss, so each carries one allocation policy, declared here with its
# stock. The droplet is read, not drawn, so it needs none for this.
supply = synthesis(free, 0.1 * U / T, source=(
    "Assume balanced arrival of competent cytosolic protein at 0.5 U free, which "
    "with the association above holds about 1 U on the droplet at unit droplet "
    "amount, the value this module supplied directly before the binding was "
    "resolved. Lumps translation and maturation, which this cell does not model."
))
# The all-trans retinal declared here is reduced by RDH11 in l11_rdh11,
# oxidised by ALDH1A1, ALDH1A2 and ALDH1A3, made by BCO1 in l10_bco1 and
# now bound by CRBP(II) in l08b_rbp2_retinal. It had no allocation
# policy, so those simultaneous draws were unbounded; its one policy
# belongs here, with its declaration.
parts: tuple[Component, ...] = (
    oxidation, association, supply,
    Access(pool=retinal).named("all_trans_retinal_access"),
    Access(pool=free).named("l10_cytosolic_hsd17b13_access"),
    Access(pool=active).named("l10_droplet_hsd17b13_access"),
    degradation(free, 0.1 / T, source="Assume the same 10 T lifetime as the bound form."),
    degradation(active, 0.1 / T, source="Assume 10 T lifetime, longer than the retinol pulse."),
)
# Add retinal to the free + bound + ester balance for the l11_rbp1 pulse. The
# enzyme now starts unbound and has to reach a droplet before it oxidizes.
start: dict[Stock, Quantity] = {free: 0.5 * U, active: 0 * U, retinal: 0 * U}
