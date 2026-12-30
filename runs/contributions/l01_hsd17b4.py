"""Two HSD17B4 activities downstream of the existing ACOX1 pulse.

Acyl, enoyl, hydroxy and keto retain one acyl-CoA equivalent each.
A separate peroxisomal NAD pool limits oxidation independently of
mitochondrial respiration. No thiolysis or redox shuttle in this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l05_catalase import enoyl, peroxisome
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PeroxisomalConversion(Component):
    source = (
        "R03 P51659 296785 and 296787, RHEA:26526 reversed then RHEA:32711. "
        "NCBI Protein P51659 and homologous MFE-2 structure PMID 16574148 "
        "support pairing the hydratase with a 3R-specific dehydrogenase. "
        "Count one active bifunctional equivalent, assuming both activities "
        "retained after any processing. Ignore chain-specific preferences, "
        "buffer water and protons and follow forward conversion only."
    )
    enzyme: Stock = reads_amount(U)
    enoyl: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    # Match both times at 1 T for unit inputs, leaving the two rates
    # independently variable at the same enzyme abundance.
    hydration = parameter(1 / (U * T), nonnegative=True)
    oxidation = parameter(1 / (U * U * T), nonnegative=True)
    hydrate = flow(source=enoyl, target=hydroxy, rate=hydration * enzyme * enoyl, publish_total=True)
    oxidize = cycle(
        rate=oxidation * enzyme * hydroxy * nad,
        per_cycle=[move(1, hydroxy, keto), move(1, nad, nadh)], publish_extent=True,
    )


active = cell.stock(peroxisome, "active_hsd17b4", U)
hydroxy = cell.stock(peroxisome, "3r_hydroxyacyl_coa", U)
keto = cell.stock(peroxisome, "3_oxoacyl_coa", U)
nad = cell.stock(peroxisome, "nad", U)
nadh = cell.stock(peroxisome, "nadh", U)
route = PeroxisomalConversion(
    enzyme=active, enoyl=enoyl, hydroxy=hydroxy, keto=keto, nad=nad, nadh=nadh,
)
supply = synthesis(active, 0.05 * U / T, source="Assume steady supply including peroxisomal import.")
loss = degradation(active, 0.05 / T, source="Assume 20 T mean lifetime, five pulse lengths.")
parts: tuple[Component, ...] = (route, supply, loss)
# One synthetic NAD equivalent per reference acyl pulse.
start: dict[Stock, Quantity] = {active: 1 * U, hydroxy: 0 * U, keto: 0 * U, nad: 1 * U, nadh: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_hsd17b4 = measured_lifetime("HSD17B4", active)
parts = life_hsd17b4.renew(parts)
start.update(life_hsd17b4.start)
