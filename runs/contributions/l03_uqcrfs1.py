"""P47985 RHEA:11484. Human complex III, PMC7042493.

One UQCRFS1 carries one [2Fe-2S] cluster. Resolve LYRM7-dependent
stabilization and loading upstream of the existing BCS1L ring. Retain
the cluster through positioning and assembly. In parallel, admit newly
translated MT-CYB to the existing COMB cohort. Only assembled complex
III transfers electrons from quinol to two cytochrome c molecules in
l10_respiration. No catalytic contribution from the isolated protein.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions import translation as tr
from runs.contributions.l01_niaufx import small
from runs.contributions.l02_bcs1l import rieske
from runs.contributions.l03_trmt61b import cyb_protein
from runs.contributions.l03_uqcc6 import cytb
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RieskeLoading(Component):
    source = (
        "Assume one LYRM7 binding unit per imported precursor, with "
        "rapid chaperone return after Fe-S transfer. Use 1 T residence "
        "at unit partners as for COMB capture, a 2/T free factor ceiling "
        "and rapid 1/T transfer of new cytochrome b to membrane sites."
    )
    factor: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    translated: Stock = reads_amount(U)
    nascent: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    maturation = parameter(1 / (U * T), nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(factor, capacity=limit * factor, grant=proportional)
    protect = cycle(rate=association * factor * apo,
                    per_cycle=[spend(1, factor), spend(1, apo), form(1, bound)])
    load = cycle(
        rate=maturation * bound * cluster,
        per_cycle=[spend(1, bound), spend(1, cluster), form(1, factor), form(1, folded)],
        publish_extent=True,
    )
    insert = flow(source=translated, target=nascent, rate=delivery * translated, publish_total=True)


message = cell.stock(cytosol, "uqcrfs1_mrna", U)
engaged = cell.stock(cytosol, "uqcrfs1_ribosomes", U)
apo = cell.stock(matrix, "imported_apo_uqcrfs1", U)
bound = cell.stock(matrix, "lyrm7_apo_uqcrfs1", U)
factor = cell.stock(matrix, "free_lyrm7", U)
# Pool import with chain completion. Assembly also requires l02_bcs1l.remaining.
production = tr.Translation(message=message, free=tr.free, engaged=engaged,
                            product=apo).named("translate_uqcrfs1")
route = RieskeLoading(factor=factor, apo=apo, bound=bound, cluster=small, folded=rieske,
                       translated=cyb_protein, nascent=cytb)
parts: tuple[Component, ...] = (
    production, route,
    # Lumped loading and the l02_hscb_rieske handoff share the bound intermediate.
    Access(pool=bound).named("lyrm7_apo_uqcrfs1_access"),
    synthesis(factor, 0.05 * U / T, source="Assume unit free chaperone balance."),
    degradation(factor, 0.05 / T, source="Borrow BCS1L 20 T lifetime."),
)
start: dict[Stock, Quantity] = {message: 0 * U, engaged: 0 * U, apo: 0 * U, bound: 0 * U, factor: 1 * U}


# LYRM7 (UniProt Q5U5X0, GO:0044183) supplies the matrix pool read by RieskeLoading.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_lyrm7 = measured_lifetime("LYRM7", factor)
parts = life_lyrm7.renew(parts)
start.update(life_lyrm7.start)
expression_birth = expression_sources.replace_supply(
    parts, "LYRM7", life_lyrm7.arrival, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
