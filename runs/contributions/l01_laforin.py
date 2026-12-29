"""Release phosphate from an added cohort of phosphorylated glycogen.

Use pre-existing, singly phosphorylated extension residues distinct from
unmodified l10_glycogen.glycogen. Their sum is unchanged by repair. Each
liberated phosphate is available for l01_pnp phosphorolysis of guanosine.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_glycogen import glycogen
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GlucanRepair(Component):
    source = (
        "O95278 rows 86118 and 86133 (IDA). Human laforin structure "
        "PMC4335197 supports glucan recognition and dimeric activity. "
        "PMID 26216881 tracks glycogen phosphate in mouse muscle. "
        "Use accessible glucan monoesters, without assigning a protein "
        "substrate from generic Ser/Thr annotations. Assume buffered "
        "water, dilute sites and a 1 T mean repair time at unit enzyme."
    )
    enzyme: Stock = reads_amount(U)
    phosphorylated: Stock = reads_amount(U)
    unmodified: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    repair = cycle(
        rate=activity * enzyme * phosphorylated,
        per_cycle=[spend(1, phosphorylated), form(1, unmodified), form(1, released)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_laforin_dimers", U)
marked = cell.stock(cytosol, "phosphorylated_glycogen_residues", U)
route = GlucanRepair(enzyme=active, phosphorylated=marked, unmodified=glycogen, released=phosphate_c)
supply = synthesis(active, 0.05 * U / T, source="Assume assembly maintains a unit dimer pool.")
loss = degradation(active, 0.05 / T, source="Borrow illustrative PNP lifetime of 20 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, marked: 0 * U}
