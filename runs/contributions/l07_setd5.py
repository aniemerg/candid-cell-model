"""Optional mitotic SETD5 clearance releases limiting NCOR1 over time.

Q9C0A6. Mouse preadipocytes (doi:10.1038/s41467-021-27321-5)
support SETD5 association with NCoR and CDC20-dependent clearance.
Borrow this scaffold function for an early adipogenic cohort. No
intrinsic H3K9 methylation is required. Assume exclusive binding of
one NCOR1 by SETD5 or SUMO-PPARalpha. Competition affecting PDK4
is a model consequence, unmeasured in the cited study.

Only free SETD5 is tagged after nuclear envelope breakdown, with
nuclear pools then accessible to the mitotic machinery. A bound
scaffold must dissociate first. Count NCOR1 across free, SETD5 and
PPARalpha complexes. Each committed SETD5 consumes one donor package
and follows the same proteasome bottleneck as securin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_securin as apc, l09_turnover as p
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_erad import Delivery
from runs.contributions.l10_ppara import ncor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis


class Setd5Capture(BAF45Binding):
    source = "Borrow PPARalpha NCOR1 binding and release scales, 1/(U T) and 0.5/T."


class Setd5Clearance(Component):
    source = "Borrow free securin tagging rate and paired-domain gate for the mitotic pulse."
    ligase: Stock = reads_amount(U)
    opposed: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    k = parameter(2 / (U * U * U * T), nonnegative=True)
    tag = cycle(rate=k * ligase * opposed * donor * free,
                per_cycle=[spend(1, free), spend(1, donor), form(1, tagged)], publish_extent=True)


factor = cell.stock(nucleus, "free_setd5", U)
bound = cell.stock(nucleus, "setd5_ncor1", U)
tagged = cell.stock(cytosol, "tagged_setd5", U)
occupied = cell.stock(cytosol, "proteasome_setd5", U)
products = cell.stock(cytosol, "setd5_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    Setd5Capture(scaffold=ncor, partner=factor, assembled=bound),
    RemodelerAccess(pool=ncor).named("ncor1_partition_access"),
    RemodelerAccess(pool=factor).named("setd5_access"),
    synthesis(factor, 0 * U / T, source="Optional early differentiation pulse only."),
    Setd5Clearance(ligase=apc.active, opposed=apc.paired, donor=apc.donor, free=factor, tagged=tagged),
    Delivery(extracted=tagged, available=p.free, occupied=occupied).named("deliver_setd5"),
    p.Process(bound=occupied, free=p.free, products=products).named("process_setd5"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, bound, tagged, occupied, products)}
