"""A supplied extracellular CEL pulse can feed the common fatty acid bath.

Add accessible dietary triacylglycerol and presecreted enzyme on the
outside of an absorptive cell. The cytosol index follows l08_fabp1.bath.
Neither CEL nor intact substrate crosses the membrane. Each cleavage
releases one palmitate, leaving a diacylglycerol outside. Count acyl
groups as three per input and two per residue before further digestion.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_fabp1 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ExternalLipolysis(Component):
    source = (
        "R03 P19835 row 196486 (EXP), RHEA:12044. PMID 3349096, human "
        "CEL in lipid dispersions, supports dependence on bile salts and "
        "substrate presentation. Restrict to an already accessible cohort "
        "with permissive bile salts. PMID 8280776 examined other acyl "
        "chains. Assume an exposed palmitoyl ester for this tracer, without "
        "inferring chain preference. Water and protons buffered. Choose "
        "1 T mean wait at unit active enzyme for comparison with uptake."
    )
    enzyme: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    residue: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=activity * enzyme * accessible,
        per_cycle=[spend(1, accessible), form(1, residue), form(1, acid)], publish_extent=True,
    )


enzyme = cell.stock(cytosol, "external_active_cel", U)
tag = cell.stock(cytosol, "external_accessible_palmitoyl_tag", U)
dag = cell.stock(cytosol, "external_dag", U)
reaction = ExternalLipolysis(enzyme=enzyme, accessible=tag, residue=dag, acid=bath)
supply = synthesis(enzyme, 0 * U / T, source="External pulse without further secretory inflow.")
loss = degradation(enzyme, 0.1 / T, source="Assume enzyme persists for ten cleavage times.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 0 * U, tag: 0 * U, dag: 0 * U}
